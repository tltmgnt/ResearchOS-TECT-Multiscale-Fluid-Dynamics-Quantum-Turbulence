"""Unified reference study with actual pinned REMETHEON and TECT replay."""
import argparse
import base64
import html
import json
from pathlib import Path
import subprocess
import sys
from . import models, measurements, geometry, evolution, rheology, quantum, spatial, benchmarks, multifractal, spatial_rheology, two_fluid, navier_stokes3d, filaments, coupled_rheology, thermal_two_fluid, adaptive
from .cli import json_bytes, digest, load_config
from .remetheon_bridge import crosscheck, UPSTREAM

CORE_REVISION="f0a0f42d09b532ae797e0497d8e089f21f7cb2cd"
CASES={
    "classical":"taylor_green.json",
    "multiscale":"multiscale.json",
    "measurement":"planar_velocimetry.json",
    "geometry":"geometry_rotation.json",
    "evolution":"evolution_interacting.json",
    "rheology":"rheology_reference.json",
    "quantum":"quantum_vortex_quartet.json",
    "efo":"piv_observation.json",
    "spatial":"spatial_multiscale.json",
    "benchmark":"benchmark_rotation.json",
    "multifractal":"multifractal_reference.json",
    "spatial_rheology":"spatial_rheology_reference.json",
    "two_fluid":"two_fluid_reference.json",
    "navier_stokes3d":"navier_stokes3d_reference.json",
    "filaments":"filament_reference.json",
    "coupled_rheology":"coupled_rheology_reference.json",
    "thermal_two_fluid":"thermal_two_fluid_reference.json",
    "adaptive":"adaptive_reference.json"}
SCOPES={
    "classical":"Analytic viscous reference consistency",
    "multiscale":"Prescribed velocity field spectral consistency",
    "measurement":"Synthetic planar measurement processing",
    "geometry":"Finite-scale geometric diagnostics",
    "evolution":"Bounded periodic time evolution",
    "rheology":"Homogeneous constitutive and stress-history checks",
    "quantum":"Bounded conservative mean-field checks",
    "remetheon":"Exact reference comparison and declared observation replay",
    "spatial":"Periodic 3D reference field and finite voxel topology",
    "benchmark":"Synthetic dataset ingestion and declared affine comparison",
    "multifractal":"Exact dyadic mass reference and descriptive planar velocity moments",
    "spatial_rheology":"Prescribed periodic tensorial viscoelastic and separate Carreau reference",
    "two_fluid":"Linear periodic two-fluid shear and drag energy exchange reference",
    "navier_stokes3d":"Bounded nonlinear 3D periodic incompressible evolution and discrete budgets",
    "filaments":"Regularized polygonal vortex evolution and approximate Gauss topology",
    "coupled_rheology":"Bounded momentum-coupled 2D Oldroyd-B stress transport and energy exchange",
    "thermal_two_fluid":"Phenomenological thermal two-fluid energy and entropy balance",
    "adaptive":"Adaptive global Fourier refinement and local timestep error control"}

def core_checkout(path):
    root=Path(path).resolve()
    def git(*args):
        return subprocess.check_output(["git","-C",str(root),*args],text=True).strip()
    if Path(git("rev-parse","--show-toplevel")).resolve()!=root or git("rev-parse","HEAD")!=CORE_REVISION:
        raise ValueError("expected pinned ResearchOS checkout")
    for name in ("tect_runtime/__init__.py","tect_runtime/core.py"):
        p=root/name
        if not p.is_file() or p.is_symlink() or not p.resolve().is_relative_to(root):
            raise ValueError("missing or unsafe core source")
        if git("hash-object","--no-filters",name)!=git("rev-parse",CORE_REVISION+":"+name):
            raise ValueError("modified core source")
    return root

WORKER = """
import json,sys
sys.path.insert(0,sys.argv[1])
from tect_runtime import replay, policy_default
request=json.load(sys.stdin)
scenario={"schema_version":1,"as_of":"2000-01-01T00:00:00Z",
          "policy":policy_default(),"operations":request["operations"]}
c=replay(scenario)
report=c.report()
if any(e["outcome"]!="PASS" for e in c.ledger):
    raise ValueError("unexpected ledger rejection")
if any(x["state"]!="UNVERIFIED" for x in report["state"]["claims"].values()):
    raise ValueError("unexpected claim state")
again=replay(scenario)
if again.ledger!=c.ledger or again.report()!=report:
    raise ValueError("ledger replay mismatch")
print(json.dumps({"scenario":scenario,"ledger":c.ledger,"report":report,
                  "replay_matches":True},allow_nan=False))
"""

def load_inputs(directory):
    root=Path(directory)
    return {key:(measurements.load(root/name) if key in ("measurement","geometry","benchmark","multifractal")
                 else load_config(root/name)) for key,name in CASES.items()}

def execute(inputs,remetheon,core):
    if type(inputs) is not dict or set(inputs)!=set(CASES):
        raise ValueError("study requires exact case set")
    if any(inputs[k].get("data_kind")!="synthetic" for k in ("measurement","geometry")):
        raise ValueError("reference study accepts only explicitly synthetic measurement fixtures")
    if not inputs["efo"].get("source_id","").startswith("synthetic:"):
        raise ValueError("reference study requires synthetic EFO label")
    if inputs["benchmark"].get("manifest",{}).get("data_kind")!="synthetic":
        raise ValueError("reference study requires synthetic benchmark fixture")
    if inputs["multifractal"].get("measurement",{}).get("data_kind")!="synthetic":
        raise ValueError("reference study requires synthetic multifractal measurement fixture")
    reports={
        "classical":models.analyze(inputs["classical"]),
        "multiscale":models.analyze(inputs["multiscale"]),
        "measurement":measurements.analyze_measurements(inputs["measurement"]),
        "geometry":geometry.analyze(inputs["geometry"]),
        "evolution":evolution.evolve(inputs["evolution"]),
        "rheology":rheology.analyze(inputs["rheology"]),
        "quantum":quantum.evolve(inputs["quantum"]),
        "remetheon":crosscheck(remetheon,inputs["efo"]),
        "spatial":spatial.analyze(inputs["spatial"]),
        "benchmark":benchmarks.analyze(inputs["benchmark"]),
        "multifractal":multifractal.analyze(inputs["multifractal"]),
        "spatial_rheology":spatial_rheology.analyze(inputs["spatial_rheology"]),
        "two_fluid":two_fluid.analyze(inputs["two_fluid"]),
        "navier_stokes3d":navier_stokes3d.evolve(inputs["navier_stokes3d"]),
        "filaments":filaments.evolve(inputs["filaments"]),
        "coupled_rheology":coupled_rheology.evolve(inputs["coupled_rheology"]),
        "thermal_two_fluid":thermal_two_fluid.evolve(inputs["thermal_two_fluid"]),
        "adaptive":adaptive.evolve(inputs["adaptive"])}
    # Processing without a model check is not promoted to a pass.
    summaries={}
    for key,r in reports.items():
        passed=r.get("software_checks_passed")
        summaries[key]={"scope":SCOPES[key],"report_sha256":digest(json_bytes(r)),
                        "software_status":"PASS" if passed is True else "FAIL" if passed is False else "NOT_ASSESSED",
                        "empirical_validation":False}
    operations=[]
    for key,s in summaries.items():
        operations.append({"op":"register","actor":"author","data":{
            "id":key,"statement":s["scope"]+" requires independent scientific review",
            "provenance":["sha256:"+s["report_sha256"]],"confidence":0,
            "assurance_scope":"Synthetic reference only"}})
        operations.append({"op":"transition","actor":"validator","data":{"claim":key,"target":"UNVERIFIED"}})
        # The runtime has no observation kind. An UNCERTAIN zero-weight validation
        # record merely attaches the report fingerprint; it cannot count as support.
        payload=json_bytes(s)
        operations.append({"op":"evidence","actor":"validator","data":{
            "id":key+"-reference","claim":key,"claim_version":1,"kind":"validation",
            "result":"UNCERTAIN","source":"local synthetic reference","method":"fluid-reference-summary-v1",
            "run_id":"reference-study","group":"shared-fixtures","weight":0,"quality":0,
            "reliability":0,"independence":0,"observed_at":"2000-01-01T00:00:00Z",
            "expires_at":"2000-01-02T00:00:00Z",
            "content_base64":base64.b64encode(payload).decode(),"sha256":digest(payload)}})
    root=core_checkout(core)
    p=subprocess.run([sys.executable,"-I","-c",WORKER,str(root)],input=json.dumps({"operations":operations}),
                     capture_output=True,text=True,check=True,timeout=30)
    governance=json.loads(p.stdout)
    summary={"schema_version":11,"cases":summaries,"remetheon_revision":UPSTREAM,
             "researchos_revision":CORE_REVISION,"tect_runtime_connected":True,
             "tect_replay_matches":governance["replay_matches"],
             "all_available_software_checks_passed":all(s["software_status"]!="FAIL" for s in summaries.values()),
             "claim_state":"UNVERIFIED","empirical_validation":False,"independent_reproduction":False,
             "cross_regime_energy_comparison":None,
             "limitations":["reference cases use distinct equations and units; no common physical energy scale",
                            "synthetic fixtures and shared local execution are not independent evidence",
                            "fixed governance dates are replay fixture labels, not real observation timestamps",
                            "no physical multiscale coupling, experimental acceptance or release approval"]}
    return summary,reports,governance

def bundle(inputs,remetheon,core):
    s,r,g=execute(inputs,remetheon,core)
    page=('<!doctype html><html lang="en"><meta charset="utf-8"><title>Fluid study</title>'
          '<h1>Unified fluid reference study</h1><p>Scientific claims remain unverified.</p>'
          '<pre style="white-space:pre-wrap">'+html.escape(json_bytes(s).decode())+'</pre></html>').encode()
    files={"inputs.json":json_bytes(inputs),"summary.json":json_bytes(s),"reports.json":json_bytes(r),
           "tect.json":json_bytes(g),"review.html":page}
    if len(files["inputs.json"])>measurements.MAX_BYTES:raise ValueError("study input exceeds replay limit")
    files["manifest.json"]=json_bytes({"sha256":{k:digest(v) for k,v in files.items()},
                                     "scope":"local replay consistency, not authenticity"})
    return files,s

def write(inputs,remetheon,core,path):
    files,s=bundle(inputs,remetheon,core)
    path=Path(path);path.mkdir(exist_ok=False)
    for k,v in files.items():(path/k).write_bytes(v)
    return s

def verify(path,remetheon,core):
    path=Path(path)
    names={"inputs.json","summary.json","reports.json","tect.json","review.html","manifest.json"}
    if {p.name for p in path.iterdir()}!=names or any((path/n).is_symlink() or not (path/n).is_file() for n in names):return False
    expected,_=bundle(measurements.load(path/"inputs.json"),remetheon,core)
    return all((path/n).stat().st_size==len(b) and (path/n).read_bytes()==b for n,b in expected.items())

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--remetheon",required=True);p.add_argument("--researchos",required=True)
    sub=p.add_subparsers(dest="command",required=True)
    run=sub.add_parser("run");run.add_argument("--examples",required=True);run.add_argument("--output",required=True)
    check=sub.add_parser("verify");check.add_argument("bundle")
    a=p.parse_args(argv)
    try:
        if a.command=="run":
            s=write(load_inputs(a.examples),a.remetheon,a.researchos,a.output)
            print(json.dumps(s));return 0 if s["all_available_software_checks_passed"] else 1
        ok=verify(a.bundle,a.remetheon,a.researchos)
        print(json.dumps({"replay_matches":ok,"empirical_validation":False}));return 0 if ok else 2
    except (ValueError,OSError,TypeError,AttributeError,ArithmeticError,subprocess.SubprocessError,RecursionError) as e:
        print(str(e),file=sys.stderr)
        if isinstance(e,subprocess.CalledProcessError) and e.stderr:print(e.stderr,file=sys.stderr)
        return 2

if __name__=="__main__":
    raise SystemExit(main())
