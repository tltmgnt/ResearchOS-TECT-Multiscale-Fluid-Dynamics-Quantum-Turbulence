"""Adaptive global Fourier refinement and RK4 step doubling for periodic 3D flow."""
import argparse
import json
import math
from pathlib import Path
import sys
import numpy as np
from .cli import digest, json_bytes, load_config
from .navier_stokes3d import Periodic3D
from .rheology import number

GRIDS=(16,24,32)

def validate(c):
    if type(c) is not dict or set(c)!={"initial_field","initial_grid","max_grid","viscosity","duration","initial_dt","absolute_tolerance","relative_tolerance","tail_threshold"}:
        raise ValueError("invalid adaptive configuration")
    if c["initial_field"] not in ("abc","taylor_green"):
        raise ValueError("invalid initial field")
    for k in ("initial_grid","max_grid"):
        if type(c[k]) is not int or c[k] not in GRIDS:raise ValueError("unsupported grid")
    if c["initial_grid"]>c["max_grid"]:raise ValueError("invalid grid bounds")
    for k,lo,hi in (("viscosity",.01,.1),("duration",.05,.5),("initial_dt",.002,.04),
                    ("absolute_tolerance",1e-13,1e-6),("relative_tolerance",1e-12,1e-4),
                    ("tail_threshold",1e-12,.01)):
        number(c[k],k,lo,hi)
    return dict(c)

def tail_fraction(model,u):
    # Outer third of the retained componentwise bandwidth; enstrophy weighted.
    cutoff=int(np.max(abs(model.k[:,model.keep])))
    band=model.keep & (np.max(abs(model.k),axis=0)>=math.ceil(2*cutoff/3))
    power=model.k2*np.sum(abs(u)**2,axis=0)
    total=float(power.sum())
    return float(power[band].sum()/total) if total>0 else 0.

def prolong(old,new,u):
    if new.n<=old.n:raise ValueError("only strict grid promotion supported")
    if np.any(u[:,~old.keep]!=0):raise ValueError("source contains discarded modes")
    modes=(np.fft.fftfreq(old.n,d=1/old.n)).round().astype(int)
    ids=modes%new.n
    out=np.zeros((3,new.n,new.n,new.n),dtype=complex)
    out[np.ix_(np.arange(3),ids,ids,ids)]=u
    if np.any(out[:,~new.keep]!=0):raise ArithmeticError("promotion discarded retained modes")
    return out

def trial(model,u,h):
    model.dt=h
    full,_=model.step(u)
    model.dt=h/2
    half,loss1=model.step(u)
    fine,loss2=model.step(half)
    model.dt=h
    err=float(np.linalg.norm(fine-full)/15)
    return fine,loss1+loss2,err

def solve(config, *, observer=None):
    c=validate(config)
    model=Periodic3D(c["initial_grid"],c["viscosity"],c["initial_dt"])
    u=model.initial(c["initial_field"])
    initial=model.quantities(u);integrated=np.zeros(3)
    t=0.;h=c["initial_dt"];rows=[];events=[];attempts=[]
    accepted=rejected=0;work=0
    def promote():
        nonlocal model,u
        while tail_fraction(model,u)>c["tail_threshold"] and model.n<c["max_grid"]:
            new=Periodic3D(GRIDS[GRIDS.index(model.n)+1],c["viscosity"],model.dt)
            before=model.quantities(u);tail=tail_fraction(model,u)
            v=prolong(model,new,u)
            after=new.quantities(v)
            events.append({"time":t,"old_grid":model.n,"new_grid":new.n,
                           "trigger_tail_fraction":tail,"new_tail_fraction":tail_fraction(new,v),
                           "energy_change":after[0]-before[0],"enstrophy_change":after[1]-before[1]})
            model,u=new,v
    def record(step,error,limit):
        tail=tail_fraction(model,u)
        r=model.snapshot(u,t,integrated,initial)
        rows.append({**r,"grid":model.n,"accepted_dt":step,"estimated_local_error":error,
                     "local_error_limit":limit,"tail_fraction":tail,
                     "spatial_threshold_met":tail<=c["tail_threshold"]})
    promote()
    # Snapshot guard is diagnostic; set a small safe step before first record.
    model.dt=min(h,.002)
    record(0.,0.,0.)
    if observer is not None:observer(model,u,t)
    while t<c["duration"]-1e-14:
        if len(attempts)>=240:raise ArithmeticError("adaptive attempt budget exceeded")
        h=min(h,c["duration"]-t,.04)
        if h<1e-5 and c["duration"]-t>1e-5:raise ArithmeticError("adaptive timestep floor exceeded")
        grid=model.n
        # Weighted work proxy charges 3 RK4 steps per attempted trial, including
        # guard failures (upper bound, not measured FFT count or wall time).
        work+=12*grid**3
        try:
            v,loss,error=trial(model,u,h)
        except ArithmeticError as exc:
            if str(exc)!="3D timestep guard exceeded":raise
            attempts.append({"time":t,"grid":grid,"dt":h,"status":"GUARD_REJECTED"})
            rejected+=1;h*=.5;continue
        limit=c["absolute_tolerance"]+c["relative_tolerance"]*max(float(np.linalg.norm(u)),float(np.linalg.norm(v)))
        ratio=error/limit
        factor=2. if ratio==0 else min(2.,max(.2,.9*ratio**(-.2)))
        if ratio>1:
            attempts.append({"time":t,"grid":grid,"dt":h,"status":"ERROR_REJECTED","estimated_local_error":error,"limit":limit})
            rejected+=1;h*=min(.9,factor);continue
        attempts.append({"time":t,"grid":grid,"dt":h,"status":"ACCEPTED","estimated_local_error":error,"limit":limit})
        u=v;integrated+=loss;t=min(c["duration"],t+h);accepted+=1
        promote()
        model.dt=min(h/2,.002)
        record(h,error,limit)
        if observer is not None:observer(model,u,t)
        h*=factor
    checks={"accepted_error_limits":all(a["estimated_local_error"]<=a["limit"] for a in attempts if a["status"]=="ACCEPTED"),
            "final_time":abs(t-c["duration"])<1e-12,
            "promotion_conservation":all(abs(e["energy_change"])<1e-12 and abs(e["enstrophy_change"])<1e-11 for e in events),
            "incompressibility":all(r["divergence_max"]<1e-10 for r in rows),
            "dealiasing_mask":all(r["discarded_mode_max"]==0 for r in rows),
            "energy_balance":all(abs(r["energy_balance_residual"])<1e-6 for r in rows),
            "enstrophy_balance":all(abs(r["enstrophy_balance_residual"])<1e-5 for r in rows),
            "nonlinear_energy_cancellation":all(abs(r["nonlinear_energy_sum"])<1e-10 for r in rows),
            "stretching_identity":all(abs(r["stretching_identity_residual"])<1e-9 for r in rows),
            "energy_nonincreasing":all(b["energy"]<=a["energy"]+1e-11 for a,b in zip(rows,rows[1:]))}
    if c["initial_field"]=="abc":
        checks["analytic_energy"]=all(abs(r["energy"]-1.5*math.exp(-2*c["viscosity"]*r["time"]))<1e-8 for r in rows)
    report={"schema_version":1,"config":c,"units":"dimensionless","snapshots":rows,"grid_promotions":events,
            "attempts":attempts,"accepted_steps":accepted,"rejected_steps":rejected,
            "attempted_rhs_grid_point_upper_bound":work,
            "same_trial_sequence_max_grid_work_proxy":12*len(attempts)*c["max_grid"]**3,
            "spatial_threshold_met_at_all_snapshots":all(r["spatial_threshold_met"] for r in rows),
            "checks":checks,"software_checks_passed":all(checks.values()),
            "claim_state":"UNVERIFIED","empirical_validation":False,"independent_reproduction":False,
            "limitations":["Global periodic Fourier grid promotion only; no local mesh refinement or coarsening",
                           "RK4 step doubling estimates local temporal error, not global or continuum error",
                           "Outer-band enstrophy fraction is a resolution heuristic; unmet thresholds remain visible even if software checks pass",
                           "Work proxy excludes diagnostics, FFT scaling, memory traffic and measured runtime; no speedup established",
                           "Same bounded initial fields and physical scope as Phase XVI; no empirical validation"]}
    json_bytes(report)
    return report,u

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
        print(json.dumps({"software_checks_passed":r["software_checks_passed"],"spatial_threshold_met":r["spatial_threshold_met_at_all_snapshots"],"empirical_validation":False}))
        return 0 if r["software_checks_passed"] else 1
    except (ValueError,OSError,TypeError,ArithmeticError,RecursionError) as exc:
        print(str(exc),file=sys.stderr);return 2

if __name__=="__main__":
    raise SystemExit(main())
