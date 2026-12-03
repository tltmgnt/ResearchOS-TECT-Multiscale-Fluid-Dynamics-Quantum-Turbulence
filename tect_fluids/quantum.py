"""Bounded dimensionless periodic defocusing Gross-Pitaevskii reference."""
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
    fields={"schema_version","initial_field","grid","coupling","dt","steps","sample_every"}
    if type(c) is not dict or set(c)!=fields or type(c["schema_version"]) is not int or c["schema_version"]!=1:
        raise ValueError("invalid quantum reference schema")
    if c["initial_field"] not in ("plane_wave","vortex_quartet"):
        raise ValueError("unknown initial field")
    if type(c["grid"]) is not int or c["grid"] not in (32,64):
        raise ValueError("grid must be 32 or 64")
    for name,lo,hi in (("coupling",.1,1.),("dt",.0005,.005)):
        val=c[name]
        if type(val) not in (float,int) or not lo<=val<=hi:
            raise ValueError(name+" outside reference range")
    for name in ("steps","sample_every"):
        val=c[name]
        if type(val) is not int or not 1<=val<=400:
            raise ValueError(name+" outside reference range")
    if c["steps"]%c["sample_every"] or c["steps"]//c["sample_every"]>100:
        raise ValueError("sample_every must divide steps, at most 100 intervals")
    return dict(c)

def winding_cells(psi,density_floor=1e-12,phase_margin=1e-6):
    """Oriented periodic plaquettes; flag low-density or ambiguous edges."""
    phase=np.angle(psi)
    x=np.roll(phase,-1,axis=0);y=np.roll(phase,-1,axis=1)
    xy=np.roll(x,-1,axis=1)
    def wrap(a):return np.angle(np.exp(1j*a))
    edges=np.stack([wrap(x-phase),wrap(xy-x),wrap(y-xy),wrap(phase-y)])
    rho=abs(psi)**2
    low=np.minimum.reduce([rho,np.roll(rho,-1,0),np.roll(rho,-1,1),
        np.roll(np.roll(rho,-1,0),-1,1)])<=density_floor
    charge=edges.sum(axis=0)/(2*np.pi)
    nearest=np.rint(charge)
    ambiguous=low|np.any(abs(edges)>=np.pi-phase_margin,axis=0)|(abs(charge-nearest)>1e-8)
    found=[{"cell_xy":[int(i),int(j)],"charge":int(nearest[i,j])}
           for i,j in np.argwhere((nearest!=0)&~ambiguous)]
    return {"positive_charge":sum(max(v["charge"],0) for v in found),
            "negative_charge":sum(min(v["charge"],0) for v in found),
            "net_resolved_charge":sum(v["charge"] for v in found),
            "unresolved_cells":int(ambiguous.sum()),"resolved_nonzero_cells":found,
            "density_floor":density_floor,"phase_margin_rad":phase_margin}

class QuantumReference:
    def __init__(self,n,g,dt):
        self.n,self.g,self.dt=n,g,dt
        x=(np.arange(n)+.5)*2*np.pi/n
        self.x,self.y=np.meshgrid(x,x,indexing="ij")
        k=np.fft.fftfreq(n,d=1/n)
        self.kx,self.ky=np.meshgrid(k,k,indexing="ij")
        self.k2=self.kx**2+self.ky**2
        self.linear_phase=np.exp(-.5j*self.k2*dt)
    def initial(self,kind):
        if kind=="plane_wave":return np.exp(1j*self.x)
        psi=np.sin(self.x)+1j*np.sin(self.y)
        return psi/np.sqrt(np.mean(abs(psi)**2))
    def step(self,psi):
        psi=psi*np.exp(-.5j*self.dt*self.g*abs(psi)**2)
        psi=np.fft.ifft2(np.fft.fft2(psi)*self.linear_phase)
        return psi*np.exp(-.5j*self.dt*self.g*abs(psi)**2)
    def snapshot(self,psi,t):
        rho=abs(psi)**2
        f=np.fft.fft2(psi,norm="forward")
        kinetic=float(.5*np.sum(self.k2*abs(f)**2))
        interaction=float(.5*self.g*np.mean(rho**2))
        px=np.fft.ifft2(1j*self.kx*f,norm="forward")
        py=np.fft.ifft2(1j*self.ky*f,norm="forward")
        jx=(np.conj(psi)*px).imag;jy=(np.conj(psi)*py).imag
        edge=(abs(self.kx)>=self.n/3)|(abs(self.ky)>=self.n/3)
        return {"time":t,"mean_density":float(rho.mean()),
                "density_min":float(rho.min()),"density_max":float(rho.max()),
                "kinetic_energy":kinetic,"interaction_energy":interaction,
                "total_energy":kinetic+interaction,
                "mean_current_xy":[float(jx.mean()),float(jy.mean())],
                "current_rms":float(np.sqrt(np.mean(jx*jx+jy*jy))),
                "high_wavenumber_norm_fraction":float(np.sum(abs(f[edge])**2)/np.sum(abs(f)**2)),
                "plaquette_winding":winding_cells(psi)}

def evolve(config):
    c=validate(config);m=QuantumReference(c["grid"],c["coupling"],c["dt"])
    initial=m.initial(c["initial_field"]);psi=initial.copy()
    with np.errstate(over="raise",invalid="raise",divide="raise"):
        rows=[m.snapshot(psi,0.)]
        for step in range(1,c["steps"]+1):
            psi=m.step(psi)
            if step%c["sample_every"]==0:rows.append(m.snapshot(psi,step*c["dt"]))
    start=rows[0]
    for r in rows:
        r["norm_drift"]=r["mean_density"]-start["mean_density"]
        r["energy_drift"]=r["total_energy"]-start["total_energy"]
    checks={"norm_conservation":all(abs(r["norm_drift"])<1e-10 for r in rows),
            "bounded_energy_drift":all(abs(r["energy_drift"])<1e-4 for r in rows),
            "nonnegative_energy":all(r["kinetic_energy"]>=0 and r["interaction_energy"]>=0 for r in rows),
            "spectral_edge_screen":all(r["high_wavenumber_norm_fraction"]<1e-5 for r in rows)}
    if c["initial_field"]=="plane_wave":
        exact=initial*np.exp(-1j*(.5+c["coupling"])*rows[-1]["time"])
        checks["plane_wave_exact"]=float(np.max(abs(psi-exact)))<1e-10
        checks["plane_wave_no_detected_vortices"]=all(not r["plaquette_winding"]["resolved_nonzero_cells"] and not r["plaquette_winding"]["unresolved_cells"] for r in rows)
    else:
        q=start["plaquette_winding"]
        checks["initial_quartet"]=q["positive_charge"]==2 and q["negative_charge"]==-2 and q["unresolved_cells"]==0
    report={"schema_version":1,"config":c,"snapshots":rows,"checks":checks,
            "software_checks_passed":all(checks.values()),"claim_state":"UNVERIFIED",
            "empirical_validation":False,"independent_reproduction":False,
            "environment":{"python":platform.python_version(),"numpy":np.__version__,"package":__version__},
            "limitations":["dimensionless periodic 2D conservative defocusing mean-field model",
              "no finite-temperature normal component or mutual friction",
              "sampled winding does not certify physical vortex trajectories",
              "no demonstrated quantum turbulence cascade, reconnection, or helium calibration",
              "finite spectral grid and split-step error; edge screen is not an error bound",
              "no general convergence or empirical validation established"]}
    json_bytes(report);return report

def bundle(config):
    report=evolve(config)
    page=('<!doctype html><html lang="en"><meta charset="utf-8"><title>Quantum fluid reference</title>'
          '<h1>Periodic quantum fluid evolution</h1><p>Dimensionless synthetic model; empirical validation outstanding.</p>'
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
