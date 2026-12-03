"""Bounded dimensionless periodic 2D incompressible viscous fluid evolution."""
import argparse
import html
import json
import math
from pathlib import Path
import platform
import sys
import numpy as np
from . import __version__
from .cli import load_config, json_bytes, digest

def validate(c):
    keys={"schema_version","initial_field","grid","viscosity","dt","steps","sample_every"}
    if type(c) is not dict or set(c)!=keys or type(c["schema_version"]) is not int or c["schema_version"]!=1:
        raise ValueError("invalid evolution schema")
    if c["initial_field"] not in ("taylor_green","interacting_modes"):
        raise ValueError("unknown reference initial field")
    if type(c["grid"]) is not int or c["grid"] not in (32,64):
        raise ValueError("grid must be 32 or 64")
    for name,lo,hi in (("viscosity",.01,.1),("dt",.001,.005)):
        v=c[name]
        if type(v) not in (float,int) or not lo<=v<=hi:
            raise ValueError(name+" outside reference range")
    for name,lo,hi in (("steps",1,400),("sample_every",1,400)):
        v=c[name]
        if type(v) is not int or not lo<=v<=hi:raise ValueError(name+" outside reference range")
    if c["steps"]%c["sample_every"] or c["steps"]//c["sample_every"]>100:
        raise ValueError("sample_every must divide steps, with at most 100 intervals")
    return dict(c)

class PeriodicModel:
    def __init__(self,n,nu,dt):
        self.n,self.nu,self.dt=n,nu,dt
        k=np.fft.fftfreq(n,d=1/n)
        self.kx,self.ky=np.meshgrid(k,k,indexing="ij")
        self.k2=self.kx**2+self.ky**2
        self.inv=np.zeros_like(self.k2)
        np.divide(1,self.k2,out=self.inv,where=self.k2>0)
        # Strict 2/3 truncation excludes equality at the cutoff.
        self.keep=(abs(self.kx)<n/3)&(abs(self.ky)<n/3)&(self.k2>0)
        self.shell=np.floor(np.sqrt(self.k2)+.5).astype(int)
    def fft(self,a):return np.fft.fft2(a,norm="forward")
    def real(self,a):return np.fft.ifft2(a,norm="forward").real
    def initial(self,name):
        x=np.arange(self.n)*2*np.pi/self.n
        X,Y=np.meshgrid(x,x,indexing="ij")
        w=2*np.sin(X)*np.sin(Y)
        if name=="interacting_modes":w+=.3*np.cos(2*X+Y)
        return self.fft(w)*self.keep
    def velocity(self,w):
        psi=w*self.inv
        return self.real(1j*self.ky*psi),self.real(-1j*self.kx*psi)
    def nonlinear(self,w):
        u,v=self.velocity(w)
        wx=self.real(1j*self.kx*w); wy=self.real(1j*self.ky*w)
        return -self.fft(u*wx+v*wy)*self.keep
    def rhs(self,w):
        return self.nonlinear(w)-self.nu*self.k2*w
    def quantities(self,w):
        power=abs(w)**2
        return (float(.5*np.sum(power*self.inv)),float(.5*np.sum(power)),
                float(self.nu*np.sum(power)),float(self.nu*np.sum(self.k2*power)))
    def guard(self,w):
        u,v=self.velocity(w)
        courant=self.dt*(float(abs(u).max())+float(abs(v).max()))/(2*np.pi/self.n)
        diffusive=self.dt*self.nu*float(self.k2[self.keep].max())
        if not math.isfinite(courant) or courant>.2 or diffusive>1:
            raise ArithmeticError("reference timestep guard exceeded")
        return courant
    def step(self,w):
        h=self.dt
        self.guard(w);a=self.rhs(w)
        w2=w+h*a/2;self.guard(w2);b=self.rhs(w2)
        w3=w+h*b/2;self.guard(w3);c=self.rhs(w3)
        w4=w+h*c;self.guard(w4);d=self.rhs(w4)
        out=(w+h*(a+2*b+2*c+d)/6)*self.keep
        self.guard(out)
        rates=np.array([self.quantities(z)[2:] for z in (w,w2,w3,w4)])
        integrated=h*(rates[0]+2*rates[1]+2*rates[2]+rates[3])/6
        return out,integrated
    def snapshot(self,w,w0,time,integrated,initial):
        E,Z,ed,zd=self.quantities(w)
        nl=self.nonlinear(w)
        modal_transfer=(np.conj(w)*nl).real*self.inv
        modal_enstrophy_transfer=(np.conj(w)*nl).real
        shell_E=np.bincount(self.shell.ravel(),weights=(.5*abs(w)**2*self.inv).ravel())
        shell_T=np.bincount(self.shell.ravel(),weights=modal_transfer.ravel(),minlength=len(shell_E))
        flux=-np.cumsum(shell_T)
        u,v=self.velocity(w)
        omega=self.real(w);om0=self.real(w0)
        norm=float(np.linalg.norm(omega)*np.linalg.norm(om0))
        corr=float(np.sum(omega*om0)/norm) if norm else None
        return {"time":time,"energy":E,"enstrophy":Z,"viscous_energy_loss_rate":ed,
                "viscous_enstrophy_loss_rate":zd,"integrated_energy_loss":float(integrated[0]),
                "integrated_enstrophy_loss":float(integrated[1]),
                "energy_balance_residual":E-initial[0]+float(integrated[0]),
                "enstrophy_balance_residual":Z-initial[1]+float(integrated[1]),
                "nonlinear_energy_sum":float(modal_transfer.sum()),
                "nonlinear_enstrophy_sum":float(modal_enstrophy_transfer.sum()),
                "max_abs_vorticity":float(abs(omega).max()),
                "vorticity_pattern_correlation":corr,
                "vorticity_above_half_initial_peak_fraction":float(np.mean(abs(omega)>.5*abs(om0).max())),
                "courant_proxy":self.guard(w),
                "velocity_rms":float(np.sqrt(np.mean(u*u+v*v))),
                "shells":[{"k":i,"energy":float(e),"nonlinear_transfer":float(t),"outward_flux":float(f)}
                          for i,(e,t,f) in enumerate(zip(shell_E,shell_T,flux))],
                "discarded_mode_max":float(abs(w[~self.keep]).max())}

def evolve(config):
    c=validate(config)
    model=PeriodicModel(c["grid"],c["viscosity"],c["dt"])
    w0=model.initial(c["initial_field"]);w=w0.copy()
    initial=model.quantities(w0)
    accumulated=np.zeros(2)
    with np.errstate(over="raise",invalid="raise",divide="raise"):
        rows=[model.snapshot(w,w0,0.,accumulated,initial)]
        for step in range(1,c["steps"]+1):
            w,loss=model.step(w);accumulated+=loss
            if step%c["sample_every"]==0:
                rows.append(model.snapshot(w,w0,step*c["dt"],accumulated,initial))
    checks={
        "energy_balance":all(abs(r["energy_balance_residual"])<1e-7 for r in rows),
        "enstrophy_balance":all(abs(r["enstrophy_balance_residual"])<1e-6 for r in rows),
        "energy_nonincreasing":all(b["energy"]<=a["energy"]+1e-12 for a,b in zip(rows,rows[1:])),
        "enstrophy_nonincreasing":all(b["enstrophy"]<=a["enstrophy"]+1e-12 for a,b in zip(rows,rows[1:])),
        "nonlinear_energy_cancellation":all(abs(r["nonlinear_energy_sum"])<1e-10 for r in rows),
        "nonlinear_enstrophy_cancellation":all(abs(r["nonlinear_enstrophy_sum"])<1e-9 for r in rows),
        "shell_energy_closure":all(abs(sum(s["energy"] for s in r["shells"])-r["energy"])<1e-12 for r in rows),
        "truncation_preserved":all(r["discarded_mode_max"]==0 for r in rows)}
    if c["initial_field"]=="taylor_green":
        checks["analytic_energy"]=all(abs(r["energy"]-.25*math.exp(-4*c["viscosity"]*r["time"]))<1e-10 for r in rows)
        exact=w0*math.exp(-2*c["viscosity"]*rows[-1]["time"])
        checks["analytic_final_field"]=float(np.max(abs(w-exact)))<1e-9
    else:
        checks["nonzero_mode_interaction"]=any(abs(s["nonlinear_transfer"])>1e-9 for r in rows[1:] for s in r["shells"])
    report={"schema_version":1,"config":c,"snapshots":rows,"checks":checks,
            "software_checks_passed":all(checks.values()),"claim_state":"UNVERIFIED",
            "empirical_validation":False,"independent_reproduction":False,
            "environment":{"python":platform.python_version(),"numpy":np.__version__,"package":__version__},
            "limitations":["unforced dimensionless 2D periodic incompressible Newtonian fluid only",
                           "finite spectral truncation and explicit RK4; not a certified PDE trajectory",
                           "shell transfer and flux are instantaneous discrete model quantities",
                           "no inertial-range cascade, 3D vortex stretching, or material vortex tracking established",
                           "no grid or timestep convergence established for arbitrary data"]}
    json_bytes(report)
    return report

def bundle(config):
    report=evolve(config);rows=report["snapshots"]
    end=rows[-1]["time"];initial=rows[0]["energy"]
    points=" ".join(f'{20+280*r["time"]/end:.6f},{135-110*r["energy"]/initial:.6f}' for r in rows)
    page=('<!doctype html><html lang="en"><meta charset="utf-8"><title>Fluid evolution</title>'
          '<h1>Periodic fluid evolution</h1><p>Dimensionless synthetic model. Empirical validation outstanding.</p>'
          '<h2>Energy relative to initial energy</h2><svg viewBox="0 0 320 160" role="img" aria-label="Energy evolution">'
          '<path d="M20 15 V135 H300" fill="none" stroke="black"/><polyline fill="none" stroke="#247ba0" stroke-width="2" points="'+points+'"/></svg>'
          '<pre style="white-space:pre-wrap">'+html.escape(json_bytes(report).decode())+'</pre></html>').encode()
    files={"config.json":json_bytes(config),"report.json":json_bytes(report),"review.html":page}
    files["manifest.json"]=json_bytes({"sha256":{k:digest(v) for k,v in files.items()},
                                     "scope":"replay consistency, not authenticity"})
    return files,report

def write(config,path):
    files,report=bundle(config);path=Path(path);path.mkdir(exist_ok=False)
    for k,v in files.items():(path/k).write_bytes(v)
    return report

def verify(path):
    path=Path(path);names={"config.json","report.json","review.html","manifest.json"}
    if {p.name for p in path.iterdir()}!=names or any((path/n).is_symlink() or not (path/n).is_file() for n in names):return False
    expected,_=bundle(load_config(path/"config.json"))
    return all((path/n).stat().st_size==len(b) and (path/n).read_bytes()==b for n,b in expected.items())

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest="command",required=True)
    run=sub.add_parser("run");run.add_argument("config");run.add_argument("--output",required=True)
    check=sub.add_parser("verify");check.add_argument("bundle");a=p.parse_args(argv)
    try:
        if a.command=="run":
            r=write(load_config(a.config),a.output)
            print(json.dumps({"software_checks_passed":r["software_checks_passed"],"empirical_validation":False}))
            return 0 if r["software_checks_passed"] else 1
        ok=verify(a.bundle);print(json.dumps({"replay_matches":ok,"empirical_validation":False}))
        return 0 if ok else 2
    except (ValueError,OSError,TypeError,ArithmeticError,RecursionError) as e:
        print(str(e),file=sys.stderr);return 2

if __name__=="__main__":
    raise SystemExit(main())
