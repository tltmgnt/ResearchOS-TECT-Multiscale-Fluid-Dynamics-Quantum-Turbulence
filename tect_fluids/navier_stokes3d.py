"""Bounded dealiased periodic 3D incompressible Navier–Stokes solver."""
import argparse
import json
import math
from pathlib import Path
import sys
import numpy as np
from .cli import digest, json_bytes, load_config
from .rheology import number

def validate(c):
    if type(c) is not dict or set(c)!={"initial_field","grid","viscosity","dt","steps","sample_every"}:
        raise ValueError("invalid 3D evolution configuration")
    if c["initial_field"] not in ("abc","taylor_green"):
        raise ValueError("unsupported initial field")
    if type(c["grid"]) is not int or c["grid"] not in (16,24,32):
        raise ValueError("expected grid 16, 24 or 32")
    number(c["viscosity"],"viscosity",.01,.1)
    number(c["dt"],"dt",.001,.02)
    for k in ("steps","sample_every"):
        if type(c[k]) is not int or not 1<=c[k]<=100:
            raise ValueError("invalid "+k)
    if c["steps"]%c["sample_every"] or c["steps"]//c["sample_every"]>40:
        raise ValueError("sample interval must divide steps; maximum 40 intervals")
    return dict(c)

class Periodic3D:
    def __init__(self,n,nu,dt):
        self.n,self.nu,self.dt=n,nu,dt
        k=np.fft.fftfreq(n,d=1/n)
        self.k=np.array(np.meshgrid(k,k,k,indexing="ij"))
        self.k2=np.sum(self.k*self.k,axis=0)
        self.keep=np.all(abs(self.k)<n/3,axis=0)
        self.inv=np.zeros_like(self.k2)
        np.divide(1,self.k2,out=self.inv,where=self.k2>0)
        self.shell=np.floor(np.sqrt(self.k2)+.5).astype(int)
    def fft(self,u):return np.fft.fftn(u,axes=(-3,-2,-1),norm="forward")
    def real(self,u):return np.fft.ifftn(u,axes=(-3,-2,-1),norm="forward").real
    def project(self,u):
        return (u-self.k*(np.sum(self.k*u,axis=0)*self.inv))*self.keep
    def curl(self,u):
        x,y,z=self.k
        a,b,c=u
        return 1j*np.array([y*c-z*b,z*a-x*c,x*b-y*a])
    def initial(self,name):
        x,y,z=np.meshgrid(*([np.arange(self.n)*2*np.pi/self.n]*3),indexing="ij")
        if name=="abc":
            u=np.array([np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)])
        else:
            u=np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),np.zeros_like(x)])
        return self.project(self.fft(u))
    def nonlinear(self,u):
        v=self.real(u)
        w=self.real(self.curl(u))
        cross=np.array([v[1]*w[2]-v[2]*w[1],v[2]*w[0]-v[0]*w[2],v[0]*w[1]-v[1]*w[0]])
        return self.project(self.fft(cross))
    def rhs(self,u):
        nl=self.nonlinear(u)
        power=np.sum(abs(u)**2,axis=0)
        transfer=np.sum((u.conj()*nl).real,axis=0)
        rates=np.array([self.nu*np.sum(self.k2*power),self.nu*np.sum(self.k2**2*power),
                        np.sum(self.k2*transfer)])
        return nl-self.nu*self.k2*u,rates
    def guard(self,u):
        v=self.real(u)
        courant=self.dt*sum(float(abs(x).max()) for x in v)/(2*np.pi/self.n)
        diffusion=self.dt*self.nu*float(self.k2[self.keep].max())
        if not math.isfinite(courant) or courant>.3 or diffusion>1:
            raise ArithmeticError("3D timestep guard exceeded")
        return courant
    def step(self,u):
        h=self.dt
        self.guard(u);a,ra=self.rhs(u)
        v=u+h*a/2;self.guard(v);b,rb=self.rhs(v)
        v=u+h*b/2;self.guard(v);c,rc=self.rhs(v)
        v=u+h*c;self.guard(v);d,rd=self.rhs(v)
        out=self.project(u+h*(a+2*b+2*c+d)/6)
        self.guard(out)
        return out,h*(ra+2*rb+2*rc+rd)/6
    def quantities(self,u):
        power=np.sum(abs(u)**2,axis=0)
        return float(.5*power.sum()),float(.5*np.sum(self.k2*power))
    def snapshot(self,u,time,integrated,initial):
        E,Z=self.quantities(u)
        nl=self.nonlinear(u)
        power=np.sum(abs(u)**2,axis=0)
        transfer=np.sum((u.conj()*nl).real,axis=0)
        w=self.real(self.curl(u))
        # Independent real-space contraction omega_i omega_j partial_j u_i.
        stretch=sum(float(np.mean(w[i]*w[j]*self.real(1j*self.k[j]*u[i]))) for i in range(3) for j in range(3))
        spectral_stretch=float(np.sum(self.k2*transfer))
        shell_E=np.bincount(self.shell.ravel(),weights=(.5*power).ravel())
        shell_T=np.bincount(self.shell.ravel(),weights=transfer.ravel(),minlength=len(shell_E))
        flux=-np.cumsum(shell_T)
        return {"time":time,"energy":E,"enstrophy":Z,"helicity":float(np.sum((u.conj()*self.curl(u)).real)),
                "viscous_energy_loss_rate":float(self.nu*np.sum(self.k2*power)),
                "viscous_enstrophy_loss_rate":float(self.nu*np.sum(self.k2**2*power)),
                "vortex_stretching":stretch,"spectral_enstrophy_production":spectral_stretch,
                "stretching_identity_residual":stretch-spectral_stretch,
                "integrated_energy_loss":float(integrated[0]),"integrated_enstrophy_loss":float(integrated[1]),
                "integrated_vortex_stretching":float(integrated[2]),
                "energy_balance_residual":E-initial[0]+float(integrated[0]),
                "enstrophy_balance_residual":Z-initial[1]+float(integrated[1]-integrated[2]),
                "nonlinear_energy_sum":float(transfer.sum()),
                "divergence_max":float(abs(self.real(1j*np.sum(self.k*u,axis=0))).max()),
                "discarded_mode_max":float(abs(u[:,~self.keep]).max()),
                "courant_proxy":self.guard(u),
                "shells":[{"k":i,"energy":float(e),"nonlinear_transfer":float(t),"outward_flux":float(f)}
                          for i,(e,t,f) in enumerate(zip(shell_E,shell_T,flux))]}

def solve(config, *, observer=None):
    c=validate(config)
    model=Periodic3D(c["grid"],c["viscosity"],c["dt"])
    u0=model.initial(c["initial_field"]);u=u0.copy()
    initial=model.quantities(u0);integrated=np.zeros(3)
    with np.errstate(over="raise",invalid="raise",divide="raise"):
        rows=[model.snapshot(u,0.,integrated,initial)]
        if observer is not None:observer(model,u,0.)
        for step in range(1,c["steps"]+1):
            u,rate=model.step(u);integrated+=rate
            if observer is not None:observer(model,u,step*c["dt"])
            if step%c["sample_every"]==0:
                rows.append(model.snapshot(u,step*c["dt"],integrated,initial))
    checks={"energy_balance":all(abs(r["energy_balance_residual"])<1e-6 for r in rows),
            "enstrophy_balance":all(abs(r["enstrophy_balance_residual"])<1e-5 for r in rows),
            "energy_nonincreasing":all(b["energy"]<=a["energy"]+1e-11 for a,b in zip(rows,rows[1:])),
            "nonlinear_energy_cancellation":all(abs(r["nonlinear_energy_sum"])<1e-10 for r in rows),
            "stretching_identity":all(abs(r["stretching_identity_residual"])<1e-9 for r in rows),
            "shell_energy_closure":all(abs(sum(s["energy"] for s in r["shells"])-r["energy"])<1e-10 for r in rows),
            "incompressibility":all(r["divergence_max"]<1e-10 for r in rows),
            "dealiasing_mask":all(r["discarded_mode_max"]==0 for r in rows)}
    if c["initial_field"]=="abc":
        checks["analytic_energy"]=all(abs(r["energy"]-1.5*math.exp(-2*c["viscosity"]*r["time"]))<1e-8 for r in rows)
        checks["analytic_final_field"]=bool(np.max(abs(u-u0*math.exp(-c["viscosity"]*rows[-1]["time"])))<1e-8)
    else:
        checks["nonzero_nonlinear_transfer"]=any(abs(s["nonlinear_transfer"])>1e-9 for r in rows[1:] for s in r["shells"])
        checks["nonzero_vortex_stretching"]=any(abs(r["vortex_stretching"])>1e-9 for r in rows[1:])
    report={"schema_version":1,"config":c,"units":"dimensionless","snapshots":rows,"checks":checks,
            "software_checks_passed":all(checks.values()),"claim_state":"UNVERIFIED","empirical_validation":False,
            "independent_reproduction":False,
            "limitations":["Unforced periodic incompressible Newtonian cube; bounded synthetic initial fields",
                           "Finite Fourier truncation and RK4, not a certified continuum solution",
                           "Instantaneous shell flux and stretching are discrete model quantities, not an established turbulent cascade",
                           "No walls, general geometry, adaptive grid, physical calibration or empirical validation"]}
    json_bytes(report)
    return report,u

def evolve(config):
    return solve(config)[0]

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
    path=Path(path)
    names={"config.json","report.json","manifest.json"}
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
            ok=verify(a.bundle)
            print(json.dumps({"replay_matches":ok,"empirical_validation":False}))
            return 0 if ok else 2
        r=write(load_config(a.config),a.output)
        print(json.dumps({"software_checks_passed":r["software_checks_passed"],"empirical_validation":False}))
        return 0 if r["software_checks_passed"] else 1
    except (ValueError,OSError,TypeError,ArithmeticError,RecursionError) as exc:
        print(str(exc),file=sys.stderr);return 2

if __name__=="__main__":
    raise SystemExit(main())
