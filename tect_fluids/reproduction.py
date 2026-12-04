"""Separate scalar reference calculations and external reproduction comparison."""
import argparse
import csv
import io
import json
import math
from pathlib import Path
import re
import sys
from .cli import digest, json_bytes, reject_duplicates, reject_constant
from .evidence_view import inspect_bundle, LIMIT

REL_TOL=1e-8
ABS_TOL=1e-10
PROTOCOL="fluid-selected-reference-v1"
COVERED=("benchmark","multifractal","spatial","two_fluid")

def finite(x):
    if type(x) not in (int,float) or not math.isfinite(x):
        raise ValueError("expected finite numeric metric")
    return float(x)

def metric_rows(inputs,reports):
    """No calls to the four primary analysis modules; shared inputs and equations."""
    rows=[]
    def add(case,name,expected,observed):
        expected=finite(expected);observed=finite(observed)
        limit=ABS_TOL+REL_TOL*abs(expected)
        rows.append({"id":case+"/"+name,"case":case,"expected":expected,
                     "observed":observed,"absolute_error":abs(observed-expected),
                     "limit":limit,"matches":abs(observed-expected)<=limit})
    c=inputs["spatial"];d=reports["spatial"]["diagnostics"]
    a=finite(c["amplitude"])
    if c["model"]=="abc_decay":
        b=a*math.exp(-c["viscosity"]*c["time"])
        e,z,h=1.5*b*b,1.5*b*b,3*b*b
    elif c["model"]=="taylor_green_snapshot":
        e,z,h=a*a/8,3*a*a/8,0
    elif c["model"]=="multiscale_snapshot":
        e,z,h=5*a*a/3,3*a*a,4*a*a
    else:raise ValueError("unsupported spatial reference")
    for k,v in (("energy",e),("enstrophy",z),("helicity",h)):
        add("spatial",k,v,d[k])
    c=inputs["multifractal"];d=reports["multifractal"]["cascade"]
    w=[finite(x) for x in c["weights"]]
    if len(w)!=4 or min(w)<=0 or abs(sum(w)-1)>1e-12:
        raise ValueError("invalid reference weights")
    w=[x/sum(w) for x in w]
    dims=d["dimensions"]
    if [x["q"] for x in dims]!=list(range(5)):
        raise ValueError("unexpected dimension inventory")
    for row in dims:
        q=row["q"]
        tau=-math.log2(sum(x**q for x in w))
        dim=-sum(x*math.log2(x) for x in w) if q==1 else tau/(q-1)
        add("multifractal","tau-"+str(q),tau,row["fitted_tau"])
        add("multifractal","dimension-"+str(q),dim,row["estimated_generalized_dimension"])
    c=inputs["benchmark"];m=c["manifest"];b=m["benchmark"]
    raw=c["csv_utf8"]
    if digest(raw.encode())!=m["csv_sha256"] or b["model"]!="affine_planar":
        raise ValueError("invalid benchmark reference")
    errors=[]
    for row in csv.DictReader(io.StringIO(raw)):
        x,y=(float(row[k])-b["origin_m"][i] for i,k in enumerate(("x_m","y_m")))
        du=float(row["u_m_s"])-(b["offset_m_s"][0]+b["gradient_s_inv"][0][0]*x+b["gradient_s_inv"][0][1]*y)
        dv=float(row["v_m_s"])-(b["offset_m_s"][1]+b["gradient_s_inv"][1][0]*x+b["gradient_s_inv"][1][1]*y)
        errors.append(du*du+dv*dv)
        if len(errors)>131072:raise ValueError("too many samples")
    if not errors:raise ValueError("empty benchmark")
    add("benchmark","vector-rmse",math.sqrt(math.fsum(errors)/len(errors)),reports["benchmark"]["benchmark"]["vector_rmse_m_s"])
    add("benchmark","samples",len(errors),reports["benchmark"]["benchmark"]["samples"])
    c=inputs["two_fluid"];d=reports["two_fluid"]["snapshots"]
    f=finite(c["normal_fraction"]);drag=finite(c["drag"]);nu=finite(c["normal_kinematic_viscosity"])
    if not 0<f<1 or drag<0 or nu<0:raise ValueError("invalid two-fluid coefficients")
    t=finite(c["duration"])
    # Direct scalar 2x2 exponential, not eigendecomposition.
    en=es=momentum=0.
    for mode in c["modes"]:
        k,n,s=mode["k"],mode["normal"],mode["superfluid"]
        aa=-nu*k*k-drag/f;bb=drag/f;cc=drag/(1-f);dd=-cc
        half=(aa+dd)/2
        delta=math.sqrt(((aa-dd)/2)**2+bb*cc)
        plus=math.exp((half+delta)*t)
        minus=math.exp((half-delta)*t)
        avg=(plus+minus)/2
        cross=(plus-minus)/(2*delta) if delta else t*math.exp(half*t)
        v=avg*n+cross*((aa-half)*n+bb*s)
        u=avg*s+cross*(cc*n+(dd-half)*s)
        weight=1 if k==0 else .5
        en+=.5*f*weight*v*v
        es+=.5*(1-f)*weight*u*u
        if k==0:momentum=f*n+(1-f)*s
    add("two_fluid","final-time",t,d[-1]["time"])
    add("two_fluid","normal-energy",en,d[-1]["normal_energy"])
    add("two_fluid","superfluid-energy",es,d[-1]["superfluid_energy"])
    add("two_fluid","mean-momentum",momentum,d[-1]["mean_momentum"])
    return sorted(rows,key=lambda r:r["id"])

def audit(path):
    path=Path(path)
    inspected=inspect_bundle(path)
    def read(name):
        with (path/name).open("rb") as f:raw=f.read(LIMIT+1)
        if len(raw)>LIMIT:raise ValueError("file exceeds limit")
        return raw
    manifest=read("manifest.json")
    hashes=json.loads(manifest,object_pairs_hook=reject_duplicates,parse_constant=reject_constant)["sha256"]
    def load(name):
        raw=read(name)
        if digest(raw)!=hashes[name]:raise ValueError("bundle changed during audit")
        return json.loads(raw,object_pairs_hook=reject_duplicates,parse_constant=reject_constant)
    inputs=load("inputs.json");reports=load("reports.json")
    if not set(COVERED)<=set(reports) or set(inputs)-{"efo"}!=set(reports)-{"remetheon"}:
        raise ValueError("unsupported study inventory")
    rows=metric_rows(inputs,reports)
    return {"schema_version":1,"protocol":PROTOCOL,"baseline_manifest_sha256":digest(manifest),
            "covered_cases":list(COVERED),"not_assessed_cases":sorted(set(reports)-set(COVERED)),
            "metrics":rows,"all_selected_metrics_match":all(r["matches"] for r in rows),
            "recorded_replay_matches":inspected["recorded_replay_matches"],"new_replay_performed":False,
            "independent_reproduction":False,"empirical_validation":False,"claim_state":"UNVERIFIED",
            "limitations":["Separate scalar algorithms share the same repository, equations and input fixtures",
                           "Only selected metrics, not whole-report or full model verification",
                           "Local file fingerprints are not source authentication or independent evidence"]}

def protocol(a):
    return {"schema_version":1,"protocol":PROTOCOL,"baseline_manifest_sha256":a["baseline_manifest_sha256"],
            "required_metrics":[r["id"] for r in a["metrics"]],
            "tolerance":{"absolute":ABS_TOL,"relative":REL_TOL},
            "submission_fields":["schema_version","protocol","baseline_manifest_sha256","reviewer_id",
                                 "implementation_sha256","environment","method","metrics"],
            "scope":"External reproduction submission format; human review and identity verification required"}

def compare(a,s):
    keys=set(protocol(a)["submission_fields"])
    if type(s) is not dict or set(s)!=keys or type(s["schema_version"]) is not int or s["schema_version"]!=1:
        raise ValueError("invalid submission schema")
    if s["protocol"]!=PROTOCOL or s["baseline_manifest_sha256"]!=a["baseline_manifest_sha256"]:
        raise ValueError("submission targets different baseline")
    for key in ("reviewer_id","environment","method"):
        if type(s[key]) is not str or not s[key].strip() or len(s[key])>2048:
            raise ValueError("invalid declaration "+key)
    if type(s["implementation_sha256"]) is not str or not re.fullmatch("[0-9a-f]{64}",s["implementation_sha256"]):
        raise ValueError("implementation fingerprint required")
    m=s["metrics"]
    if type(m) is not dict or set(m)!={r["id"] for r in a["metrics"]}:
        raise ValueError("submission metric inventory mismatch")
    rows=[]
    for r in a["metrics"]:
        v=finite(m[r["id"]]);err=abs(v-r["expected"])
        rows.append({"id":r["id"],"submitted":v,"expected":r["expected"],"absolute_error":err,
                     "limit":r["limit"],"matches":err<=r["limit"]})
    return {"protocol":PROTOCOL,"baseline_manifest_sha256":a["baseline_manifest_sha256"],
            "submission_sha256":digest(json_bytes(s)),"metrics":rows,
            "all_selected_metrics_match":a["all_selected_metrics_match"] and all(r["matches"] for r in rows),
            "declared_reviewer":s["reviewer_id"],"declared_implementation_sha256":s["implementation_sha256"],
            "independence_authenticated":False,"independent_reproduction":False,
            "empirical_validation":False,"claim_state":"UNVERIFIED",
            "review_status":"HUMAN_REVIEW_REQUIRED"}

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("bundle");p.add_argument("--output",required=True)
    p.add_argument("--submission")
    args=p.parse_args(argv)
    try:
        a=audit(args.bundle)
        files={"audit.json":json_bytes(a),"protocol.json":json_bytes(protocol(a))}
        matched=a["all_selected_metrics_match"]
        if args.submission:
            with Path(args.submission).open("rb") as f:raw=f.read(65537)
            if len(raw)>65536:raise ValueError("submission exceeds limit")
            s=json.loads(raw,object_pairs_hook=reject_duplicates,parse_constant=reject_constant)
            comparison=compare(a,s)
            matched=comparison["all_selected_metrics_match"]
            files["submission.json"]=json_bytes(s)
            files["comparison.json"]=json_bytes(comparison)
        files["manifest.json"]=json_bytes({"sha256":{k:digest(v) for k,v in files.items()},
                                           "scope":"local artifact fingerprints only"})
        out=Path(args.output);out.mkdir(exist_ok=False)
        for k,v in files.items():(out/k).write_bytes(v)
        print(json.dumps({"all_selected_metrics_match":matched,"independent_reproduction":False,"empirical_validation":False}))
        return 0 if matched else 1
    except (ValueError,OSError,TypeError,KeyError,ArithmeticError,RecursionError) as exc:
        print(str(exc),file=sys.stderr);return 2

if __name__=="__main__":
    raise SystemExit(main())
