"""Phase XXIV: expanded selected mathematical audit and review intake.

No claim transitions, identity authentication, or automatic scientific acceptance.
"""
import argparse
import json
import math
from pathlib import Path
import re
import sys
from .cli import digest, json_bytes, reject_duplicates, reject_constant
from .evidence_view import inspect_bundle, LIMIT
from .reproduction import metric_rows, finite, ABS_TOL, REL_TOL

PROTOCOL="fluid-validation-campaign-v1"
REVIEW_ITEMS=("independent_implementation","numerical_convergence","model_applicability",
              "source_license_and_provenance","calibration_and_uncertainty",
              "geometry_matched_experiment","conflicts_and_review")
HEX=re.compile("[0-9a-f]{64}")

def read(path,limit=LIMIT):
    path=Path(path)
    if path.is_symlink() or not path.is_file():raise ValueError("expected regular local file")
    with path.open("rb") as f:raw=f.read(limit+1)
    if len(raw)>limit:raise ValueError("file exceeds campaign limit")
    return raw

def parse(raw):
    return json.loads(raw,object_pairs_hook=reject_duplicates,parse_constant=reject_constant)

def extra_metrics(inputs,reports):
    """Analytic references plus consistency identities; no primary solver calls."""
    rows=[]
    def add(case,name,expected,observed,kind="analytic_reference",atol=ABS_TOL):
        expected,observed=finite(expected),finite(observed)
        limit=atol+REL_TOL*abs(expected)
        rows.append({"id":case+"/"+name,"case":case,"kind":kind,"expected":expected,
                     "observed":observed,"absolute_error":abs(observed-expected),
                     "limit":limit,"matches":abs(observed-expected)<=limit})
    c=inputs["classical"];d=reports["classical"]["diagnostics"]
    if c["model"]!="taylor_green":raise ValueError("expected classical Taylor–Green fixture")
    e=.25*math.exp(-4*c["viscosity"]*c["time"])
    for k,v in (("energy",e),("enstrophy",2*e),("viscous_dissipation_functional",4*c["viscosity"]*e)):
        add("classical",k,v,d[k])
    c=inputs["multiscale"];d=reports["multiscale"]["diagnostics"]
    if c["model"]!="kinematic_multiscale":raise ValueError("expected multiscale fixture")
    e=math.fsum(.25*(.25*k**(-1/3))**2 for k in (1,2,4,8))
    z=math.fsum(.5*k*k*(.25*k**(-1/3))**2 for k in (1,2,4,8))
    add("multiscale","energy",e,d["energy"])
    add("multiscale","enstrophy",z,d["enstrophy"])
    add("multiscale","dissipation",2*c["viscosity"]*z,d["viscous_dissipation_functional"])
    for case in ("navier_stokes3d","adaptive"):
        c=inputs[case];s=reports[case]["snapshots"];a,b=s[0],s[-1]
        e,z=(1.5,1.5) if c["initial_field"]=="abc" else (.125,.375)
        add(case,"initial-energy",e,a["energy"])
        add(case,"initial-enstrophy",z,a["enstrophy"])
        duration=c["duration"] if case=="adaptive" else c["steps"]*c["dt"]
        add(case,"final-time",duration,b["time"])
        add(case,"energy-budget",e,b["energy"]+b["integrated_energy_loss"],"reported_balance",1e-6)
        add(case,"enstrophy-budget",z,b["enstrophy"]+b["integrated_enstrophy_loss"]-b["integrated_vortex_stretching"],"reported_balance",1e-5)
    c=inputs["filaments"];s=reports["filaments"]["snapshots"];a=s[0]
    for i,length in enumerate(a["lengths"]):
        add("filaments","initial-length-"+str(i),2*c["nodes"]*math.sin(math.pi/c["nodes"]),length)
        add("filaments","initial-writhe-"+str(i),0,a["writhe"][i]["estimate"])
    for i,l in enumerate(a["links"]):
        add("filaments","initial-link-"+str(i),-1 if c["initial_geometry"]=="hopf_link" else 0,l["estimate"],"analytic_reference",.03)
    c=inputs["coupled_rheology"];s=reports["coupled_rheology"]["snapshots"];a,b=s[0],s[-1]
    e=.25**2/4
    add("coupled_rheology","initial-kinetic",e,a["kinetic_energy"])
    add("coupled_rheology","initial-elastic",0,a["elastic_free_energy"])
    add("coupled_rheology","total-budget",e,b["kinetic_energy"]+b["elastic_free_energy"]+b["integrated_solvent_loss"]+b["integrated_relaxation_loss"],"reported_balance",1e-6)
    c=inputs["thermal_two_fluid"];b=reports["thermal_two_fluid"]["snapshots"][-1]
    f=c["initial_temperature"]**c["fraction_exponent"]
    initial=math.fsum(.5*(1 if m["k"]==0 else .5)*(f*m["normal"]**2+(1-f)*m["superfluid"]**2) for m in c["modes"])
    T=b["temperature"]
    add("thermal_two_fluid","total-budget",initial,b["kinetic_energy"]+c["heat_capacity"]*(T-c["initial_temperature"]),"reported_balance",1e-7)
    add("thermal_two_fluid","entropy",c["heat_capacity"]*math.log(T/c["initial_temperature"]),b["integrated_entropy_production"],"reported_balance",1e-7)
    add("thermal_two_fluid","density-closure",T**c["fraction_exponent"],b["normal_fraction"],"reported_balance")
    add("thermal_two_fluid","mean-momentum",math.fsum(f*m["normal"]+(1-f)*m["superfluid"] for m in c["modes"] if m["k"]==0),b["mean_momentum"])
    return rows

def audit(path):
    path=Path(path);inspection=inspect_bundle(path)
    raw=read(path/"manifest.json");hashes=parse(raw)["sha256"]
    def get(name):
        b=read(path/name)
        if digest(b)!=hashes[name]:raise ValueError("bundle changed during audit")
        return parse(b)
    inputs,reports,summary=(get(k) for k in ("inputs.json","reports.json","summary.json"))
    if summary["schema_version"]!=11:raise ValueError("campaign requires unified schema 11")
    metrics=[dict(r,kind="analytic_reference") for r in metric_rows(inputs,reports)]
    metrics+=extra_metrics(inputs,reports)
    metrics.sort(key=lambda r:r["id"])
    if len({m["id"] for m in metrics})!=len(metrics):raise ValueError("duplicate metric")
    cases=[]
    for c in inspection["cases"]:
        selected=[m for m in metrics if m["case"]==c["id"]]
        cases.append({"id":c["id"],"software_status":c["software_status"],
                      "selected_audit_status":"PASS" if selected and all(m["matches"] for m in selected) else "FAIL" if selected else "NOT_ASSESSED",
                      "metric_count":len(selected),"external_review_status":"NOT_RECEIVED",
                      "empirical_validation":False,"claim_state":"UNVERIFIED"})
    return {"schema_version":1,"protocol":PROTOCOL,"baseline_manifest_sha256":digest(raw),
            "cases":cases,"metrics":metrics,"all_selected_metrics_match":all(m["matches"] for m in metrics),
            "no_reported_software_failures":all(c["software_status"]!="FAIL" for c in cases),
            "recorded_replay_matches":inspection["recorded_replay_matches"],
            "new_replay_performed":False,"source_authenticated":False,
            "independent_reproduction":False,"empirical_validation":False,"claim_state":"UNVERIFIED",
            "blockers":["No independently authenticated reviewer or implementation",
                        "Phase XXI raw public data and verified mapping not acquired",
                        "No geometry-matched TECT experimental prediction or validated uncertainty budget",
                        "Selected checks do not establish full-model convergence or applicability"]}

def protocol(a):
    # Do not require external reproduction of identities derived from primary reports.
    return {"schema_version":1,"protocol":PROTOCOL,"baseline_manifest_sha256":a["baseline_manifest_sha256"],
            "metric_requirements":[{"id":m["id"],"absolute_plus_relative_limit":m["limit"]}
                                   for m in a["metrics"] if m["kind"]=="analytic_reference"],
            "review_items":list(REVIEW_ITEMS),
            "submission_fields":["schema_version","protocol","baseline_manifest_sha256","reviewer_id",
                                 "implementation_sha256","environment","method","metrics","review_items"],
            "scope":"Declarations for human review only; no automatic validation"}

def intake(a,s):
    p=protocol(a)
    if type(s) is not dict or set(s)!=set(p["submission_fields"]) or type(s["schema_version"]) is not int or s["schema_version"]!=1:
        raise ValueError("invalid submission structure")
    if s["protocol"]!=PROTOCOL or s["baseline_manifest_sha256"]!=a["baseline_manifest_sha256"]:
        raise ValueError("submission baseline mismatch")
    for k in ("reviewer_id","environment","method"):
        if type(s[k]) is not str or not s[k].strip() or len(s[k])>4096:raise ValueError("invalid declaration "+k)
    if type(s["implementation_sha256"]) is not str or not HEX.fullmatch(s["implementation_sha256"]):
        raise ValueError("invalid implementation fingerprint")
    expected={m["id"]:m for m in a["metrics"] if m["kind"]=="analytic_reference"}
    if type(s["metrics"]) is not dict or set(s["metrics"])!=set(expected):raise ValueError("metric inventory mismatch")
    if type(s["review_items"]) is not dict or set(s["review_items"])!=set(REVIEW_ITEMS):raise ValueError("review inventory mismatch")
    for k,r in s["review_items"].items():
        if type(r) is not dict or set(r)!={"disposition","rationale","artifact_sha256"} or r["disposition"] not in ("SUPPORTED","NOT_SUPPORTED","NOT_ASSESSED"):
            raise ValueError("invalid review declaration")
        if type(r["rationale"]) is not str or not r["rationale"].strip() or len(r["rationale"])>4096:
            raise ValueError("review rationale required")
        h=r["artifact_sha256"]
        if h is not None and (type(h) is not str or not HEX.fullmatch(h)):raise ValueError("invalid artifact fingerprint")
        if r["disposition"]=="SUPPORTED" and h is None:raise ValueError("supported declaration requires artifact fingerprint")
    comparisons=[]
    for k,m in sorted(expected.items()):
        v=finite(s["metrics"][k]);err=abs(v-m["expected"])
        comparisons.append({"id":k,"submitted":v,"expected":m["expected"],"error":err,"limit":m["limit"],"matches":err<=m["limit"]})
    return {"protocol":PROTOCOL,"baseline_manifest_sha256":a["baseline_manifest_sha256"],
            "submission_sha256":digest(json_bytes(s)),"declared_reviewer":s["reviewer_id"],
            "comparisons":comparisons,"all_submitted_metrics_match":all(r["matches"] for r in comparisons),
            "declared_review_items":s["review_items"],"artifact_bytes_verified":False,
            "identity_authenticated":False,"independence_authenticated":False,
            "review_status":"HUMAN_REVIEW_REQUIRED","claim_state":"UNVERIFIED",
            "independent_reproduction":False,"empirical_validation":False}

def write(path,out,submission=None):
    a=audit(path)
    files={"audit.json":json_bytes(a),"protocol.json":json_bytes(protocol(a))}
    ok=a["all_selected_metrics_match"] and a["no_reported_software_failures"] and a["recorded_replay_matches"]
    if submission is not None:
        s=parse(read(submission,256*1024));r=intake(a,s)
        files.update({"submission.json":json_bytes(s),"intake.json":json_bytes(r)})
        ok=ok and r["all_submitted_metrics_match"]
    files["manifest.json"]=json_bytes({"sha256":{k:digest(v) for k,v in files.items()},
                                      "scope":"local fingerprints only"})
    out=Path(out);out.mkdir(exist_ok=False)
    for k,v in files.items():(out/k).write_bytes(v)
    return a,ok

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("bundle");p.add_argument("--output",required=True);p.add_argument("--submission")
    args=p.parse_args(argv)
    try:
        a,ok=write(args.bundle,args.output,args.submission)
        print(json.dumps({"selected_metrics":len(a["metrics"]),"software_audit_passed":ok,
                          "independent_reproduction":False,"empirical_validation":False}))
        return 0 if ok else 1
    except (ValueError,OSError,TypeError,KeyError,ArithmeticError,RecursionError) as exc:
        print(str(exc),file=sys.stderr);return 2

if __name__=="__main__":
    raise SystemExit(main())
