"""Linear periodic two-fluid transverse shear with prescribed density fractions."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
from .cli import digest, json_bytes, load_config
from .rheology import number

def validate(c):
    if type(c) is not dict or set(c)!={"normal_fraction","normal_kinematic_viscosity","drag","duration","steps","modes"}:
        raise ValueError("invalid two-fluid configuration")
    f=number(c["normal_fraction"],"normal_fraction",0.05,0.95)
    nu=number(c["normal_kinematic_viscosity"],"normal_kinematic_viscosity",0,2)
    drag=number(c["drag"],"drag",0,2)
    duration=number(c["duration"],"duration",0.05,10)
    steps=c["steps"]
    if type(steps) is not int or not 4<=steps<=100:
        raise ValueError("expected 4–100 output intervals")
    modes=c["modes"]
    if type(modes) is not list or not 1<=len(modes)<=9:
        raise ValueError("expected 1–9 modes")
    parsed=[];seen=set()
    for m in modes:
        if type(m) is not dict or set(m)!={"k","normal","superfluid"}:
            raise ValueError("invalid mode")
        k=m["k"]
        if type(k) is not int or not 0<=k<=8 or k in seen:
            raise ValueError("invalid or duplicate mode")
        seen.add(k)
        parsed.append((k,number(m["normal"],"normal amplitude",-2,2),
                       number(m["superfluid"],"superfluid amplitude",-2,2)))
    return f,nu,drag,duration,steps,sorted(parsed)

def mode_solution(k,n,s,f,nu,drag):
    """Mass-weighted symmetric generator for normal and superfluid velocities."""
    rho=np.array([f,1-f])
    root=np.sqrt(rho)
    A=np.array([[-nu*k*k-drag/f,drag/(root[0]*root[1])],
                [drag/(root[0]*root[1]),-drag/(1-f)]])
    eig,Q=np.linalg.eigh(A)
    # Roundoff at a null eigenvalue must not create artificial growth.
    if np.max(eig)>1e-10:
        raise ValueError("unexpected positive eigenvalue")
    eig=np.minimum(eig,0)
    z=Q.T@(root*np.array([n,s]))
    V=Q*z[None,:]/root[:,None]
    weight=1. if k==0 else .5
    def at(t):
        v=V@np.exp(eig*t)
        return v
    def cumulative(t):
        rates=eig[:,None]+eig[None,:]
        integ=np.full((2,2),t)
        np.divide(np.expm1(rates*t),rates,out=integ,where=rates!=0)
        gram=weight*(V@integ@V.T)
        friction=drag*(gram[0,0]+gram[1,1]-2*gram[0,1])
        normal_work=drag*(gram[0,1]-gram[0,0])
        super_work=drag*(gram[0,1]-gram[1,1])
        viscous=f*nu*k*k*gram[0,0]
        return np.array([viscous,friction,normal_work,super_work])
    return at,cumulative,weight

def analyze(c):
    f,nu,drag,duration,steps,modes=validate(c)
    solutions=[(k,*mode_solution(k,n,s,f,nu,drag)) for k,n,s in modes]
    rows=[]
    initial=None
    max_momentum_error=0.
    for t in np.linspace(0,duration,steps+1):
        en=es=relative=momentum=0.
        budget=np.zeros(4)
        spectra=[]
        for k,at,cumulative,w in solutions:
            n,s=at(t)
            a=.5*f*w*n*n
            b=.5*(1-f)*w*s*s
            en+=a;es+=b
            relative+=w*(n-s)**2
            if k==0:
                momentum=f*n+(1-f)*s
            budget+=cumulative(t)
            spectra.append({"k":k,"normal_amplitude":float(n),"superfluid_amplitude":float(s),
                            "normal_energy":float(a),"superfluid_energy":float(b)})
        visc,friction,wn,ws=budget
        if initial is None:
            initial=(en,es,momentum)
        max_momentum_error=max(max_momentum_error,abs(momentum-initial[2]))
        rows.append({"time":float(t),"normal_energy":float(en),"superfluid_energy":float(es),
                     "total_kinetic_energy":float(en+es),"relative_velocity_rms":float(np.sqrt(relative)),
                     "mean_momentum":float(momentum),"cumulative_viscous_loss":float(visc),
                     "cumulative_friction_loss":float(friction),"cumulative_normal_friction_work":float(wn),
                     "cumulative_superfluid_friction_work":float(ws),
                     "total_energy_balance_residual":float(en+es-initial[0]-initial[1]+visc+friction),
                     "normal_energy_balance_residual":float(en-initial[0]+visc-wn),
                     "superfluid_energy_balance_residual":float(es-initial[1]-ws),
                     "friction_work_identity_residual":float(wn+ws+friction),
                     "modes":spectra})
    tolerance=1e-9*max(1,initial[0]+initial[1])
    checks={"mean_momentum_conservation":max_momentum_error<1e-10,
            "total_energy_balance":all(abs(r["total_energy_balance_residual"])<tolerance for r in rows),
            "component_energy_balance":all(abs(r["normal_energy_balance_residual"])<tolerance and abs(r["superfluid_energy_balance_residual"])<tolerance for r in rows),
            "friction_work_identity":all(abs(r["friction_work_identity_residual"])<tolerance for r in rows),
            "nonnegative_losses":all(r["cumulative_viscous_loss"]>=-tolerance and r["cumulative_friction_loss"]>=-tolerance for r in rows),
            "nonincreasing_total_energy":all(b["total_kinetic_energy"]<=a["total_kinetic_energy"]+tolerance for a,b in zip(rows,rows[1:]))}
    r={"schema_version":1,"units":"dimensionless","normal_fraction":f,"superfluid_fraction":1-f,
       "temperature_model":"prescribed fractions only; no temperature calibration",
       "snapshots":rows,"checks":{k:bool(v) for k,v in checks.items()},
       "software_checks_passed":bool(all(checks.values())),"claim_state":"UNVERIFIED",
       "empirical_validation":False,"independent_reproduction":False,
       "limitations":["Phenomenological linear transverse periodic shear; no nonlinear advection or compressibility",
                      "Fixed positive density fractions, not derived from temperature or a material equation of state",
                      "Isotropic linear drag surrogate, not vortex-dependent HVBK mutual friction",
                      "Kinetic energy loss is not a resolved thermal or entropy evolution",
                      "No quantized vortex dynamics, second sound, microscopic derivation or experimental calibration"]}
    json_bytes(r)
    return r

def bundle(c):
    r=analyze(c)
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
    except (ValueError,OSError,TypeError,ArithmeticError,RecursionError) as e:
        print(str(e),file=sys.stderr);return 2

if __name__=="__main__":
    raise SystemExit(main())
