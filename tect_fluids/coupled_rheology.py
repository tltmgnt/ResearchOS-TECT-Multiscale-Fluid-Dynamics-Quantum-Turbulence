"""Bounded 2D periodic momentum-coupled Oldroyd-B spectral reference."""
import argparse
import json
import math
from pathlib import Path
import sys
import numpy as np
from .cli import digest, json_bytes, load_config
from .rheology import number

def validate(c):
    if type(c) is not dict or set(c)!={"grid","dt","steps","sample_every","solvent_viscosity","polymer_viscosity","relaxation_time","initial_field"}:
        raise ValueError("invalid coupled rheology configuration")
    if type(c["grid"]) is not int or c["grid"] not in (16,32):
        raise ValueError("grid must be 16 or 32")
    if c["initial_field"] not in ("taylor_green","shear"):
        raise ValueError("unknown initial field")
    for key,lo,hi in (("dt",.001,.02),("solvent_viscosity",.02,.1),
                      ("polymer_viscosity",0,.3),("relaxation_time",.5,2)):
        number(c[key],key,lo,hi)
    for k in ("steps","sample_every"):
        if type(c[k]) is not int or not 1<=c[k]<=100:
            raise ValueError("invalid "+k)
    if c["steps"]%c["sample_every"] or c["steps"]//c["sample_every"]>25 or c["dt"]*c["steps"]>.5:
        raise ValueError("bounded duration and output intervals required")
    return dict(c)

class Model:
    def __init__(self,c):
        self.n=c["grid"];self.h=c["dt"];self.nu=c["solvent_viscosity"]
        self.L=c["relaxation_time"];self.G=c["polymer_viscosity"]/self.L
        k=np.fft.fftfreq(self.n,d=1/self.n)
        self.k=np.array(np.meshgrid(k,k,indexing="ij"))
        self.k2=np.sum(self.k**2,axis=0)
        self.keep=np.all(abs(self.k)<self.n/3,axis=0)
        self.inv=np.zeros_like(self.k2)
        np.divide(1,self.k2,out=self.inv,where=self.k2>0)
        self.I=np.eye(2)[:,:,None,None]
    def fft(self,v):return np.fft.fft2(v,axes=(-2,-1),norm="forward")
    def real(self,v):return np.fft.ifft2(v,axes=(-2,-1),norm="forward").real
    def project(self,u):return (u-self.k*(np.sum(self.k*u,axis=0)*self.inv))*self.keep
    def initial(self,name):
        x,y=np.meshgrid(*([2*np.pi*np.arange(self.n)/self.n]*2),indexing="ij")
        u=.25*np.array([np.sin(y),np.zeros_like(x)]) if name=="shear" else .25*np.array([np.sin(x)*np.cos(y),-np.cos(x)*np.sin(y)])
        return self.project(self.fft(u)),np.zeros((2,2,self.n,self.n),dtype=complex)
    def fields(self,u,b):
        v=self.real(u)
        B=self.real(b)
        C=B+self.I
        grad=np.array([self.real(1j*self.k[j]*u) for j in range(2)]).swapaxes(0,1)
        det=C[0,0]*C[1,1]-C[0,1]*C[1,0]
        tr=C[0,0]+C[1,1]
        if not np.isfinite(C).all() or np.min(det)<=0 or np.min(tr)<=0:
            raise ArithmeticError("conformation lost positive definiteness")
        eig=2*det/(tr+np.sqrt((C[0,0]-C[1,1])**2+4*C[0,1]**2))
        if np.min(eig)<.2 or np.max(tr)>5:
            raise ArithmeticError("conformation reference guard exceeded")
        courant=self.h*sum(float(abs(a).max()) for a in v)/(2*np.pi/self.n)
        diffusive=self.h*self.nu*float(self.k2[self.keep].max())
        if not math.isfinite(courant) or courant>.2 or diffusive>.8:
            raise ArithmeticError("timestep guard exceeded")
        kinetic=.5*float(np.mean(np.sum(v*v,axis=0)))
        free=self.G/2*float(np.mean(tr-np.log(det)-2))
        solvent=self.nu*float(np.mean(np.sum(grad*grad,axis=(0,1))))
        relax=self.G/(2*self.L)*float(np.mean(tr+tr/det-4))
        work=self.G*float(np.mean(np.sum(B*grad,axis=(0,1))))
        return v,B,C,grad,kinetic,free,solvent,relax,work,float(eig.min()),courant
    def rhs(self,u,b):
        v,B,C,g,E,F,visc,relax,work,eig,courant=self.fields(u,b)
        advection=np.einsum("jxy,ijxy->ixy",v,g)
        force=self.G*1j*np.sum(self.k[None,:,:,:]*b,axis=1)
        du=self.project(-self.fft(advection)+force)-self.nu*self.k2*u
        adv_b=sum(v[j]*self.real(1j*self.k[j]*b) for j in range(2))
        stretch=np.einsum("ijxy,jkxy->ikxy",g,C)
        db=self.fft(-adv_b+stretch+stretch.swapaxes(0,1))*self.keep-b/self.L
        db=(db+db.swapaxes(0,1))/2
        return du,db,np.array([visc,relax,work])
    def step(self,u,b):
        h=self.h
        a,p,r=self.rhs(u,b)
        c,q,s=self.rhs(u+h*a/2,b+h*p/2)
        d,w,t=self.rhs(u+h*c/2,b+h*q/2)
        e,z,j=self.rhs(u+h*d,b+h*w)
        un=self.project(u+h*(a+2*c+2*d+e)/6)
        bn=(b+h*(p+2*q+2*w+z)/6)*self.keep
        self.fields(un,bn)
        return un,bn,h*(r+2*s+2*t+j)/6
    def snapshot(self,u,b,time,integral,initial):
        v,B,C,g,E,F,visc,relax,work,eig,courant=self.fields(u,b)
        stress_force=self.project(self.G*1j*np.sum(self.k[None,:,:,:]*b,axis=1))
        return {"time":time,"kinetic_energy":E,"elastic_free_energy":F,"total_energy":E+F,
                "solvent_dissipation_rate":visc,"polymer_relaxation_rate":relax,"elastic_exchange_rate":work,
                "integrated_solvent_loss":float(integral[0]),"integrated_relaxation_loss":float(integral[1]),
                "integrated_elastic_exchange":float(integral[2]),
                "kinetic_balance_residual":E-initial[0]+float(integral[0]+integral[2]),
                "elastic_balance_residual":F-initial[1]+float(integral[1]-integral[2]),
                "total_balance_residual":E+F-sum(initial)+float(integral[0]+integral[1]),
                "minimum_conformation_eigenvalue":eig,"courant_proxy":courant,
                "divergence_max":float(abs(g[0,0]+g[1,1]).max()),
                "stress_feedback_rms":float(np.sqrt(np.mean(np.sum(self.real(stress_force)**2,axis=0)))),
                "velocity_mean":v.mean(axis=(1,2)).tolist(),
                "discarded_mode_max":float(max(abs(u[:,~self.keep]).max(),abs(b[:,:,~self.keep]).max()))}

def solve(config):
    c=validate(config);m=Model(c)
    u,b=m.initial(c["initial_field"])
    initial=m.fields(u,b)[4:6];integral=np.zeros(3)
    with np.errstate(over="raise",invalid="raise",divide="raise"):
        rows=[m.snapshot(u,b,0.,integral,initial)]
        for i in range(1,c["steps"]+1):
            u,b,loss=m.step(u,b);integral+=loss
            if i%c["sample_every"]==0:rows.append(m.snapshot(u,b,i*c["dt"],integral,initial))
    checks={"positive_conformation":all(r["minimum_conformation_eigenvalue"]>0 for r in rows),
            "nonnegative_dissipation":all(r["solvent_dissipation_rate"]>=0 and r["polymer_relaxation_rate"]>=-1e-12 for r in rows),
            "nonnegative_free_energy":all(r["elastic_free_energy"]>=-1e-12 for r in rows),
            "kinetic_balance":all(abs(r["kinetic_balance_residual"])<1e-7 for r in rows),
            "elastic_balance":all(abs(r["elastic_balance_residual"])<1e-6 for r in rows),
            "total_balance":all(abs(r["total_balance_residual"])<1e-6 for r in rows),
            "nonincreasing_total_energy":all(b["total_energy"]<=a["total_energy"]+1e-9 for a,b in zip(rows,rows[1:])),
            "incompressibility":all(r["divergence_max"]<1e-10 for r in rows),
            "mean_momentum":all(max(abs(v) for v in r["velocity_mean"])<1e-10 for r in rows),
            "dealiasing_mask":all(r["discarded_mode_max"]==0 for r in rows)}
    if m.G>0:
        checks["nonzero_stress_feedback"]=any(r["stress_feedback_rms"]>1e-9 for r in rows[1:])
    else:
        k2=1 if c["initial_field"]=="shear" else 2
        checks["newtonian_limit"]=all(abs(r["kinetic_energy"]-initial[0]*math.exp(-2*m.nu*k2*r["time"]))<1e-9 for r in rows)
    report={"schema_version":1,"config":c,"units":"dimensionless","snapshots":rows,"checks":checks,
            "software_checks_passed":all(checks.values()),"claim_state":"UNVERIFIED",
            "empirical_validation":False,"independent_reproduction":False,
            "limitations":["Unforced periodic two-dimensional Oldroyd-B, density one, bounded initial fields and short duration",
                           "Full conformation transport and stress feedback, but no log-conformation method or high-Weissenberg guarantee",
                           "Galerkin truncation need not exactly preserve nonlinear elastic free-energy identity; residuals are numerical diagnostics",
                           "Positive definiteness checked at sampled grid points and RK stages, not guaranteed in the continuum",
                           "No stress diffusion, wall geometry, material calibration, 3D elastic turbulence or empirical validation"]}
    json_bytes(report)
    return report,u,b

def evolve(c):return solve(c)[0]

def bundle(c):
    r=evolve(c)
    files={"config.json":json_bytes(c),"report.json":json_bytes(r)}
    files["manifest.json"]=json_bytes({"sha256":{k:digest(v) for k,v in files.items()},"scope":"local replay consistency, not authenticity"})
    return files,r

def write(c,path):
    files,r=bundle(c)
    path=Path(path);path.mkdir(exist_ok=False)
    for k,v in files.items():(path/k).write_bytes(v)
    return r

def verify(path):
    path=Path(path);names={"config.json","report.json","manifest.json"}
    if {p.name for p in path.iterdir()}!=names or any((path/k).is_symlink() or not (path/k).is_file() for k in names):
        return False
    files,_=bundle(load_config(path/"config.json"))
    return all((path/k).stat().st_size==len(v) and (path/k).read_bytes()==v for k,v in files.items())

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    run=sub.add_parser("run");run.add_argument("config");run.add_argument("--output",required=True)
    check=sub.add_parser("verify");check.add_argument("bundle")
    a=p.parse_args(argv)
    try:
        if a.command=="verify":
            ok=verify(a.bundle);print(json.dumps({"replay_matches":ok,"empirical_validation":False}))
            return 0 if ok else 2
        r=write(load_config(a.config),a.output)
        print(json.dumps({"software_checks_passed":r["software_checks_passed"],"empirical_validation":False}))
        return 0 if r["software_checks_passed"] else 1
    except (ValueError,OSError,TypeError,ArithmeticError,RecursionError) as exc:
        print(str(exc),file=sys.stderr);return 2

if __name__=="__main__":
    raise SystemExit(main())
