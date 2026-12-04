"""Finite-scale velocity moments and exact synthetic dyadic mass references."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
from . import measurements
from .cli import digest, json_bytes

ORDERS=(0,1,2,3,4)

def fit(x,y):
    """Descriptive log-log least squares only; no independent error model."""
    if len(x)<3 or any(v<=0 for v in y):
        return None
    lx=np.log(np.asarray(x,dtype=float))
    ly=np.log(np.asarray(y,dtype=float))
    xc=lx-lx.mean()
    yc=ly-ly.mean()
    slope=float(np.dot(xc,yc)/np.dot(xc,xc))
    residual=yc-slope*xc
    return {"slope":slope,"points":len(x),"range":[float(x[0]),float(x[-1])],
            "log_rmse":float(np.sqrt(np.mean(residual**2)))}

def cascade(weights,levels):
    if type(weights) is not list or len(weights)!=4 or type(levels) is not int or not 3<=levels<=7:
        raise ValueError("expected four positive weights and 3–7 cascade levels")
    w=np.array([measurements.scalar(v,"weight") for v in weights])
    if np.any(w<0.01) or not np.isclose(w.sum(),1,rtol=0,atol=1e-12):
        raise ValueError("weights must sum to one and each be at least 0.01")
    w=w/w.sum()
    grid=np.ones((1,1))
    scales=[]
    for level in range(1,levels+1):
        grid=np.kron(grid,w.reshape(2,2))
        scales.append({"level":level,"side_fraction":2.**(-level),
                       "mass":float(grid.sum()),
                       "partition_sums":[float(np.sum(grid**q)) for q in ORDERS],
                       "entropy":float(-np.sum(grid*np.log(grid)))})
    dimensions=[]
    for i,q in enumerate(ORDERS):
        expected_tau=float(-np.log2(np.sum(w**q)))
        observed=fit([s["side_fraction"] for s in scales],
                     [s["partition_sums"][i] for s in scales])
        expected_d=float(-np.sum(w*np.log2(w))) if q==1 else expected_tau/(q-1)
        d_values=[s["entropy"]/(s["level"]*np.log(2)) for s in scales] if q==1 else None
        estimated_d=float(np.mean(d_values)) if q==1 else observed["slope"]/(q-1)
        dimensions.append({"q":q,"exact_tau":expected_tau,"fitted_tau":observed["slope"],
                           "exact_generalized_dimension":expected_d,
                           "estimated_generalized_dimension":estimated_d})
    passed=all(abs(s["mass"]-1)<1e-10 for s in scales) and all(
        abs(d["exact_tau"]-d["fitted_tau"])<1e-9 and
        abs(d["exact_generalized_dimension"]-d["estimated_generalized_dimension"])<1e-9
        for d in dimensions)
    return {"scales":scales,"dimensions":dimensions,"software_checks_passed":bool(passed),
            "scope":"deterministic dyadic mass construction, not a velocity cascade"}

def moment_report(data):
    x,y,dx,dy,frames=measurements.validate(data)
    result=[]
    with np.errstate(over="raise",invalid="raise",divide="raise"):
        for t,u,v,_,_ in frames:
            for direction,axis,spacing in (("x",1,dx),("y",0,dy)):
                n=u.shape[axis]
                lags=[2**j for j in range(6) if 2**j<n and 2**j<=n//2]
                rows=[]
                for lag in lags:
                    if axis==1:
                        du=u[:,lag:]-u[:,:-lag]; dv=v[:,lag:]-v[:,:-lag]
                    else:
                        du=u[lag:,:]-u[:-lag,:]; dv=v[lag:,:]-v[:-lag,:]
                    magnitude=np.hypot(du,dv)
                    rows.append({"lag_cells":lag,"separation_m":lag*spacing,
                                 "pairs":int(magnitude.size),
                                 "moments":[float(np.mean(magnitude**q)) for q in (1,2,3,4)]})
                fits=[]
                for i,q in enumerate((1,2,3,4)):
                    distances=[r["separation_m"] for r in rows]
                    values=[r["moments"][i] for r in rows]
                    fits.append({"q":q,"full_window":fit(distances,values),
                                 "omit_first":fit(distances[1:],values[1:]),
                                 "omit_last":fit(distances[:-1],values[:-1])})
                result.append({"time_s":t,"direction":direction,"rows":rows,"fits":fits})
    summaries=[]
    for direction in ("x","y"):
        for q in (1,2,3,4):
            slopes=[f["full_window"]["slope"] for r in result if r["direction"]==direction
                    for f in r["fits"] if f["q"]==q and f["full_window"] is not None]
            summaries.append({"direction":direction,"q":q,"resolved_frames":len(slopes),
                              "mean_slope":float(np.mean(slopes)) if slopes else None,
                              "min_slope":min(slopes,default=None),"max_slope":max(slopes,default=None)})
    return {"frames":result,"frame_slope_summary":summaries,
            "data_kind":data["data_kind"],"source_id":data["source_id"],
            "scope":"descriptive overlapping finite-grid velocity increments"}

def analyze(config):
    if type(config) is not dict or set(config)!={"weights","levels","measurement"}:
        raise ValueError("expected weights, levels and measurement")
    c=cascade(config["weights"],config["levels"])
    m=moment_report(config["measurement"])
    r={"schema_version":1,"cascade":c,"velocity_moments":m,
       "software_checks_passed":c["software_checks_passed"],
       "claim_state":"UNVERIFIED","empirical_validation":False,"independent_reproduction":False,
       "limitations":["Software checks apply only to the exact synthetic mass construction",
                      "Velocity moment slopes are descriptive fits, not established inertial-range scaling exponents",
                      "Overlapping increments and correlated frames do not justify independent confidence intervals",
                      "No negative-order moments, singularity spectrum inference, bootstrap or physical cascade identification",
                      "No model or measurement uncertainty propagation into fitted slopes"]}
    json_bytes(r)
    return r

def bundle(config):
    r=analyze(config)
    raw=json_bytes(config)
    if len(raw)>measurements.MAX_BYTES:raise ValueError("canonical input exceeds replay limit")
    files={"inputs.json":raw,"report.json":json_bytes(r)}
    files["manifest.json"]=json_bytes({"sha256":{k:digest(v) for k,v in files.items()},
                                     "scope":"local replay, not authenticated evidence"})
    return files,r

def write(config,path):
    files,r=bundle(config)
    path=Path(path);path.mkdir(exist_ok=False)
    for k,v in files.items():(path/k).write_bytes(v)
    return r

def verify(path):
    path=Path(path)
    names={"inputs.json","report.json","manifest.json"}
    if {p.name for p in path.iterdir()}!=names or any((path/k).is_symlink() or not (path/k).is_file() for k in names):
        return False
    files,_=bundle(measurements.load(path/"inputs.json"))
    return all((path/k).stat().st_size==len(v) and (path/k).read_bytes()==v for k,v in files.items())

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    run=sub.add_parser("run");run.add_argument("input");run.add_argument("--output",required=True)
    check=sub.add_parser("verify");check.add_argument("bundle")
    a=p.parse_args(argv)
    try:
        if a.command=="verify":
            ok=verify(a.bundle)
            print(json.dumps({"replay_matches":ok,"empirical_validation":False}))
            return 0 if ok else 2
        r=write(measurements.load(a.input),a.output)
        print(json.dumps({"software_checks_passed":r["software_checks_passed"],"empirical_validation":False}))
        return 0 if r["software_checks_passed"] else 1
    except (ValueError,OSError,TypeError,ArithmeticError,RecursionError) as exc:
        print(str(exc),file=sys.stderr);return 2

if __name__=="__main__":
    raise SystemExit(main())
