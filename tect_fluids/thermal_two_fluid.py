"""Bounded thermally coupled two-fluid shear with phenomenological closure."""
import argparse
import json
import math
from pathlib import Path
import sys
import numpy as np
from .cli import digest, json_bytes, load_config
from .rheology import number

def validate(c):
    if type(c) is not dict or set(c)!={"initial_temperature","heat_capacity","fraction_exponent","normal_kinematic_viscosity","drag","dt","steps","sample_every","modes"}:
        raise ValueError("invalid thermal two-fluid configuration")
    for k,lo,hi in (("initial_temperature",.35,.75),("heat_capacity",2,20),
                    ("fraction_exponent",1,2),("normal_kinematic_viscosity",0,.2),
                    ("drag",0,.4),("dt",.001,.02)):
        number(c[k],k,lo,hi)
    for k in ("steps","sample_every"):
        if type(c[k]) is not int or not 1<=c[k]<=100:raise ValueError("invalid "+k)
    if c["steps"]%c["sample_every"] or c["steps"]//c["sample_every"]>40 or c["steps"]*c["dt"]>1:
        raise ValueError("bounded duration and sample interval required")
    if type(c["modes"]) is not list or not 1<=len(c["modes"])<=5:
        raise ValueError("expected 1–5 modes")
    seen=set()
    for m in c["modes"]:
        if type(m) is not dict or set(m)!={"k","normal","superfluid"}:
            raise ValueError("invalid mode")
        k=m["k"]
        if type(k) is not int or not 0<=k<=4 or k in seen:raise ValueError("invalid mode wavenumber")
        seen.add(k)
        number(m["normal"],"normal amplitude",-.5,.5)
        number(m["superfluid"],"superfluid amplitude",-.5,.5)
    return dict(c)

class ThermalModel:
    def __init__(self,c):
        self.cv=c["heat_capacity"];self.p=c["fraction_exponent"]
        self.nu=c["normal_kinematic_viscosity"];self.drag=c["drag"];self.h=c["dt"]
        modes=sorted(c["modes"],key=lambda m:m["k"])
        self.k=np.array([m["k"] for m in modes])
        self.w=np.where(self.k==0,1.,.5)
        self.T0=c["initial_temperature"]
        f=self.T0**self.p
        n=np.array([m["normal"] for m in modes]);s=np.array([m["superfluid"] for m in modes])
        U=f*n+(1-f)*s;q=np.sqrt(f*(1-f))*(n-s)
        # State: T, cumulative viscous loss, drag loss, entropy production, U, q.
        self.y0=np.concatenate(([self.T0,0.,0.,0.],U,q))
        self.size=len(modes)
    def fields(self,y):
        if not np.isfinite(y).all():raise ArithmeticError("nonfinite thermal state")
        T=float(y[0])
        if not .25<T<.95:raise ArithmeticError("temperature outside subcritical reference domain")
        f=T**self.p
        if not .05<f<.95:raise ArithmeticError("density fraction guard exceeded")
        a=np.sqrt(f*(1-f));U=y[4:4+self.size];q=y[4+self.size:]
        n=U+(1-f)/a*q;s=U-f/a*q
        visc=f*self.nu*float(np.sum(self.w*self.k**2*n*n))
        friction=self.drag*float(np.sum(self.w*q*q/(a*a)))
        if self.h*(self.nu*float(np.max(self.k**2))+self.drag/(a*a))>.5:
            raise ArithmeticError("thermal timestep guard exceeded")
        return T,f,a,U,q,n,s,visc,friction
    def rhs(self,y):
        T,f,a,U,q,n,s,visc,friction=self.fields(y)
        heating=visc+friction
        dU=-f*self.nu*self.k**2*n
        dq=-a*self.nu*self.k**2*n-self.drag*q/(a*a)
        return np.concatenate(([heating/self.cv,visc,friction,heating/T],dU,dq))
    def step(self,y):
        h=self.h
        a=self.rhs(y);b=self.rhs(y+h*a/2);c=self.rhs(y+h*b/2);d=self.rhs(y+h*c)
        out=y+h*(a+2*b+2*c+d)/6
        self.fields(out)
        return out
    def snapshot(self,y,t):
        T,f,a,U,q,n,s,visc,friction=self.fields(y)
        en=.5*f*float(np.sum(self.w*n*n));es=.5*(1-f)*float(np.sum(self.w*s*s))
        kinetic=en+es
        thermal=self.cv*(T-self.T0)
        entropy=self.cv*math.log(T/self.T0)
        initial=.5*float(np.sum(self.w*(self.y0[4:4+self.size]**2+self.y0[4+self.size:]**2)))
        zero=self.k==0
        momentum=float(np.sum(U[zero]))
        return {"time":t,"temperature":T,"normal_fraction":f,"superfluid_fraction":1-f,
                "normal_energy":en,"superfluid_energy":es,"kinetic_energy":kinetic,
                "thermal_energy_increase":thermal,"total_energy_relative_thermal_baseline":kinetic+thermal,
                "entropy_increase":entropy,"entropy_production_rate":(visc+friction)/T,
                "viscous_heating_rate":visc,"friction_heating_rate":friction,
                "integrated_viscous_heating":float(y[1]),"integrated_friction_heating":float(y[2]),
                "integrated_entropy_production":float(y[3]),
                "energy_balance_residual":kinetic+thermal-initial,
                "heating_balance_residual":thermal-float(y[1]+y[2]),
                "entropy_balance_residual":entropy-float(y[3]),
                "kinetic_coordinate_residual":kinetic-.5*float(np.sum(self.w*(U*U+q*q))),
                "mean_momentum":momentum,"relative_velocity_rms":float(np.sqrt(np.sum(self.w*(n-s)**2))),
                "modes":[{"k":int(k),"normal_amplitude":float(v),"superfluid_amplitude":float(z),
                          "barycentric_amplitude":float(u),"mass_weighted_relative_amplitude":float(r)}
                         for k,v,z,u,r in zip(self.k,n,s,U,q)]}

def solve(config):
    c=validate(config);m=ThermalModel(c);y=m.y0.copy()
    rows=[m.snapshot(y,0.)]
    for i in range(1,c["steps"]+1):
        y=m.step(y)
        if i%c["sample_every"]==0:rows.append(m.snapshot(y,i*c["dt"]))
    checks={"total_energy_balance":all(abs(r["energy_balance_residual"])<1e-7 for r in rows),
            "thermal_budget":all(abs(r["heating_balance_residual"])<1e-10 for r in rows),
            "entropy_budget":all(abs(r["entropy_balance_residual"])<1e-7 for r in rows),
            "kinetic_coordinate_identity":all(abs(r["kinetic_coordinate_residual"])<1e-12 for r in rows),
            "mass_fraction_closure":all(abs(r["normal_fraction"]+r["superfluid_fraction"]-1)<1e-12 for r in rows),
            "nonnegative_dissipation":all(min(r["viscous_heating_rate"],r["friction_heating_rate"],r["entropy_production_rate"])>=0 for r in rows),
            "temperature_nondecreasing":all(b["temperature"]>=a["temperature"]-1e-12 for a,b in zip(rows,rows[1:])),
            "entropy_nondecreasing":all(b["entropy_increase"]>=a["entropy_increase"]-1e-12 for a,b in zip(rows,rows[1:])),
            "mean_momentum_conservation":all(abs(r["mean_momentum"]-rows[0]["mean_momentum"])<1e-12 for r in rows),
            "kinetic_energy_nonincreasing":all(b["kinetic_energy"]<=a["kinetic_energy"]+1e-10 for a,b in zip(rows,rows[1:]))}
    report={"schema_version":1,"config":c,"units":"dimensionless","snapshots":rows,"checks":checks,
            "software_checks_passed":all(checks.values()),"claim_state":"UNVERIFIED",
            "empirical_validation":False,"independent_reproduction":False,
            "limitations":["Spatial cosine shear modes share one spatially uniform thermal reservoir; no heat transport or pressure dynamics",
                           "Illustrative normal fraction T^p and constant heat capacity, not measured helium or a material equation of state",
                           "Mass conversion closure keeps barycentric and mass-weighted relative coordinates fixed absent dissipative forces",
                           "Linear isotropic drag, not vortex-dependent HVBK friction; no second sound or quantum vortex motion",
                           "No absolute temperature calibration, thermodynamic phase transition or empirical validation"]}
    json_bytes(report)
    return report,y

def evolve(c):return solve(c)[0]

def bundle(c):
    r=evolve(c)
    files={"config.json":json_bytes(c),"report.json":json_bytes(r)}
    files["manifest.json"]=json_bytes({"sha256":{k:digest(v) for k,v in files.items()},"scope":"local replay consistency, not authenticity"})
    return files,r

def write(c,path):
    files,r=bundle(c);path=Path(path);path.mkdir(exist_ok=False)
    for k,v in files.items():(path/k).write_bytes(v)
    return r

def verify(path):
    path=Path(path);names={"config.json","report.json","manifest.json"}
    if {p.name for p in path.iterdir()}!=names or any((path/k).is_symlink() or not (path/k).is_file() for k in names):return False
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
