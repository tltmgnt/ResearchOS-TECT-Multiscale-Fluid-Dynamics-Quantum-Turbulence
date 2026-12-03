"""Homogeneous small-strain shear reference models, not spatial flow solvers."""
import argparse
import html
import json
import math
from pathlib import Path
import platform
import sys
import numpy as np
from . import __version__
from .cli import json_bytes, digest, load_config

def number(value, name, lo, hi):
    if type(value) not in (float,int) or not lo<=value<=hi:
        raise ValueError(name+" outside reference range")
    return float(value)

def validate(c):
    fields={"schema_version","newtonian_viscosity","carreau","maxwell","shear_rates",
            "frequencies","segments"}
    if type(c) is not dict or set(c)!=fields or type(c["schema_version"]) is not int or c["schema_version"]!=1:
        raise ValueError("invalid rheology schema")
    eta=number(c["newtonian_viscosity"],"newtonian_viscosity",.01,10)
    a=c["carreau"]; m=c["maxwell"]
    if type(a) is not dict or set(a)!={"eta_zero","eta_infinity","time_scale","index"}:
        raise ValueError("invalid Carreau contract")
    if type(m) is not dict or set(m)!={"solvent_viscosity","polymer_viscosity","relaxation_time"}:
        raise ValueError("invalid Maxwell contract")
    z=number(a["eta_zero"],"eta_zero",.01,10)
    inf=number(a["eta_infinity"],"eta_infinity",.001,10)
    if inf>z:raise ValueError("eta_infinity must not exceed eta_zero")
    ca={"eta_zero":z,"eta_infinity":inf,
        "time_scale":number(a["time_scale"],"time_scale",.1,10),
        "index":number(a["index"],"index",.2,1.8)}
    mx={"solvent_viscosity":number(m["solvent_viscosity"],"solvent_viscosity",0,10),
        "polymer_viscosity":number(m["polymer_viscosity"],"polymer_viscosity",.01,10),
        "relaxation_time":number(m["relaxation_time"],"relaxation_time",.1,10)}
    def series(name,lo,hi):
        s=c[name]
        if type(s) is not list or not 1<=len(s)<=64:raise ValueError("invalid "+name)
        return [number(x,name,lo,hi) for x in s]
    segments=c["segments"]
    if type(segments) is not list or not 1<=len(segments)<=64:
        raise ValueError("invalid segments")
    parsed=[]
    for s in segments:
        if type(s) is not dict or set(s)!={"duration","shear_rate"}:raise ValueError("invalid segment")
        parsed.append({"duration":number(s["duration"],"duration",.01,5),
                       "shear_rate":number(s["shear_rate"],"shear_rate",-.5,.5)})
    if sum(s["duration"] for s in parsed)>30:raise ValueError("reference duration limit")
    # Small-strain regime: bound accumulated absolute imposed strain.
    if sum(s["duration"]*abs(s["shear_rate"]) for s in parsed)>1:
        raise ValueError("absolute imposed strain exceeds reference bound")
    return {"schema_version":1,"newtonian_viscosity":eta,"carreau":ca,"maxwell":mx,
            "shear_rates":series("shear_rates",-.5,.5),
            "frequencies":series("frequencies",.01,10),"segments":parsed}

def constitutive(c):
    a=c["carreau"]
    rows=[]
    for g in c["shear_rates"]:
        eta=a["eta_infinity"]+(a["eta_zero"]-a["eta_infinity"])*(1+(a["time_scale"]*g)**2)**((a["index"]-1)/2)
        rows.append({"shear_rate":g,"newtonian_viscosity":c["newtonian_viscosity"],
                     "carreau_viscosity":eta,"newtonian_stress":c["newtonian_viscosity"]*g,
                     "carreau_stress":eta*g,"newtonian_dissipation":c["newtonian_viscosity"]*g*g,
                     "carreau_dissipation":eta*g*g})
    return rows

def oscillatory(m,frequencies):
    rows=[]
    G=m["polymer_viscosity"]/m["relaxation_time"]
    for w in frequencies:
        x=w*m["relaxation_time"]
        storage=G*x*x/(1+x*x)
        loss=G*x/(1+x*x)+m["solvent_viscosity"]*w
        rows.append({"angular_frequency":w,"storage_modulus":storage,"loss_modulus":loss,
                     "loss_tangent":loss/storage,"complex_viscosity_magnitude":math.hypot(storage,loss)/w})
    return rows

def history(m,segments):
    # Scalar Maxwell stress p with parallel Newtonian solvent stress.
    # lambda*p' + p = eta_p*g; p(0)=0.
    ep,es,L=m["polymer_viscosity"],m["solvent_viscosity"],m["relaxation_time"]
    G=ep/L
    t=p=work_total=loss_total=0.
    rows=[]
    for s in segments:
        h,g=s["duration"],s["shear_rate"]
        steady=ep*g; d=p-steady
        b=-math.expm1(-h/L); b2=-math.expm1(-2*h/L)
        end=steady+d*math.exp(-h/L)
        integral_p=steady*h+d*L*b
        integral_p2=steady**2*h+2*steady*d*L*b+d*d*L*b2/2
        work=g*integral_p+es*g*g*h
        loss=integral_p2/ep+es*g*g*h
        storage=(end*end-p*p)/(2*G)
        work_total+=work;loss_total+=loss;t+=h
        rows.append({"end_time":t,"duration":h,"shear_rate":g,"polymer_stress_start":p,
                     "polymer_stress_end":end,"total_stress_end_left":end+es*g,
                     "stored_energy_end":end*end/(2*G),"storage_change":storage,
                     "segment_work":work,"segment_dissipation":loss,
                     "segment_balance_residual":work-loss-storage,
                     "cumulative_work":work_total,"cumulative_dissipation":loss_total,
                     "cumulative_balance_residual":work_total-loss_total-end*end/(2*G)})
        p=end
    return rows

def analyze(config):
    c=validate(config)
    flow=constitutive(c);freq=oscillatory(c["maxwell"],c["frequencies"]);rows=history(c["maxwell"],c["segments"])
    checks={"positive_viscosity":all(r["carreau_viscosity"]>0 for r in flow),
            "nonnegative_constitutive_dissipation":all(r["carreau_dissipation"]>=0 and r["newtonian_dissipation"]>=0 for r in flow),
            "nonnegative_viscoelastic_dissipation":all(r["segment_dissipation"]>=-1e-12 for r in rows),
            "nonnegative_moduli":all(r["storage_modulus"]>=0 and r["loss_modulus"]>=0 for r in freq),
            "segment_energy_balance":all(abs(r["segment_balance_residual"])<1e-10 for r in rows),
            "cumulative_energy_balance":all(abs(r["cumulative_balance_residual"])<1e-10 for r in rows),
            "zero_rate_relaxation":all(math.isclose(r["polymer_stress_end"],r["polymer_stress_start"]*math.exp(-r["duration"]/c["maxwell"]["relaxation_time"]),rel_tol=1e-12,abs_tol=1e-12) for r in rows if r["shear_rate"]==0)}
    report={"schema_version":1,"config":c,"constitutive":flow,"oscillatory":freq,"history":rows,"checks":checks,
            "software_checks_passed":all(checks.values()),"claim_state":"UNVERIFIED",
            "empirical_validation":False,"independent_reproduction":False,
            "environment":{"python":platform.python_version(),"numpy":np.__version__,"package":__version__},
            "limitations":["dimensionless homogeneous shear constitutive references only",
                           "no spatial momentum coupling, normal stress, nonlinear elastic instability or temperature dependence",
                           "no measured material parameter calibration or empirical validation",
                           "index above one is an illustrative thickening branch, not a calibrated high-rate asymptote",
                           "small-strain scalar Maxwell plus parallel solvent model, not a full tensorial Oldroyd-B solver"]}
    json_bytes(report);return report

def bundle(config):
    report=analyze(config)
    page=('<!doctype html><html lang="en"><meta charset="utf-8"><title>Fluid rheology</title>'
          '<h1>Homogeneous fluid rheology</h1><p>Dimensionless synthetic reference; empirical validation outstanding.</p>'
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
    if {p.name for p in path.iterdir()}!=names or any((path/n).is_symlink() or not (path/n).is_file() for n in names):
        return False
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
