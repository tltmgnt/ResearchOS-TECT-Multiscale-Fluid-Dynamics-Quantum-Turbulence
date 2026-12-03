"""Opt-in, version-pinned exact fluid reference and measurement evidence adapter."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
from fractions import Fraction

from .cli import json_bytes, load_config
from .models import analyze

UPSTREAM = "eec518c3842d8a45faf859582ef0e90500900704"
UPSTREAM_FILES = ("mathos/__init__.py", "mathos/research/__init__.py",
                  "mathos/research/navier_stokes_engine.py",
                  "mathos/research/analytic_intervals.py",
                  "remetheon/__init__.py", "remetheon/efo.py")

def checked_checkout(path):
    """Require a trusted, pinned Git checkout with unchanged relevant sources."""
    root = Path(path).resolve()
    def git(*args):
        return subprocess.check_output(["git","-C",str(root),*args], text=True).strip()
    if Path(git("rev-parse","--show-toplevel")).resolve() != root:
        raise ValueError("expected upstream repository root")
    if git("rev-parse","HEAD") != UPSTREAM:
        raise ValueError("REMETHEON revision differs from pin")
    for name in UPSTREAM_FILES:
        f = root/name
        if not f.is_file() or f.is_symlink() or not f.resolve().is_relative_to(root):
            raise ValueError("missing or unsafe upstream file: "+name)
        if git("hash-object","--no-filters",name) != git("rev-parse",UPSTREAM+":"+name):
            raise ValueError("upstream source differs from pin: "+name)
    return root

def measurement_input(data):
    fields = {"source_id","observed_at","recorded_at","method","value","unit","standard_uncertainty"}
    if type(data) is not dict or set(data)!=fields:
        raise ValueError("measurement fields differ from contract")
    if data["method"] not in ("PIV","PTV","LDV","micro-PIV"):
        raise ValueError("unsupported measurement method")
    if data["unit"]!="m/s":
        raise ValueError("expected SI velocity unit m/s")
    for key in ("source_id","observed_at","recorded_at"):
        if type(data[key]) is not str or not data[key].strip():
            raise ValueError("missing "+key)
    for key in ("value","standard_uncertainty"):
        x=data[key]
        if type(x) not in (int,float) or not math.isfinite(x) or x<0:
            raise ValueError("expected finite nonnegative "+key)
    if data["standard_uncertainty"]==0:
        raise ValueError("positive declared uncertainty required")
    return dict(data)

# Isolated interpreter avoids incidental imports from the fluid package or current
# directory. The checkout must be trusted; this is not a sandbox.
WORKER = """
import json,sys
sys.path.insert(0,sys.argv[1])
from mathos.research.navier_stokes_engine import certify,verify
from mathos.research.analytic_intervals import unpack
from remetheon.efo import record,export_chain,verify_export
req=json.load(sys.stdin)
# Four exact Taylor-Green Fourier coefficients at t=0, embedded in 3D.
rows=[]
for sx in (-1,1):
    for sy in (-1,1):
        rows.append({"k":[sx,sy,0],"u":[[0,str(-sx)+"/4"],[0,str(sy)+"/4"],[0,0]]})
modes=[r["k"] for r in rows]
nu=req["viscosity"]
cert=certify(modes,rows,nu,orders=[0,1,2])
verified=verify(modes,rows,nu,cert)
scalars={k:str(unpack(cert[k])) for k in ("energy","gradient_l2_squared","energy_rate","transport_energy")}
m=req.get("measurement")
evidence=None
if m is not None:
    obs=record("observation",m["observed_at"],m["recorded_at"],m["source_id"],
        "Caller-declared fluid speed observation; provenance unverified",
        {"method":m["method"],"speed_m_s":m["value"],"standard_uncertainty_m_s":m["standard_uncertainty"]})
    evidence=export_chain((obs,))
    if not verify_export(evidence):
        raise ValueError("upstream EFO replay failed")
print(json.dumps({"certificate":cert,"certificate_replayed":verified,"exact_scalars":scalars,
                  "efo_observation":evidence},allow_nan=False))
"""

def crosscheck(checkout, measurement=None):
    root=checked_checkout(checkout)
    m=measurement_input(measurement) if measurement is not None else None
    # Fixed nondimensional, smooth reference. Exact rational upstream input.
    config={"schema_version":1,"model":"taylor_green","grid":64,"viscosity":.05,"time":0}
    local=analyze(config)["diagnostics"]
    p=subprocess.run([sys.executable,"-I","-c",WORKER,str(root)],
                     input=json.dumps({"viscosity":"1/20","measurement":m}),
                     text=True,capture_output=True,check=True,timeout=30)
    upstream=json.loads(p.stdout)
    exact=upstream["exact_scalars"]
    checks={
        "certificate_replayed":upstream["certificate_replayed"] is True,
        "exact_energy":Fraction(exact["energy"])==Fraction(1,4),
        "exact_gradient_norm":Fraction(exact["gradient_l2_squared"])==1,
        "exact_rate":Fraction(exact["energy_rate"])==Fraction(-1,20),
        "transport_cancellation":Fraction(exact["transport_energy"])==0,
        "numeric_energy_agreement":abs(local["energy"]-float(Fraction(exact["energy"])))<1e-12,
        "numeric_dissipation_agreement":abs(local["viscous_dissipation_functional"]+float(Fraction(exact["energy_rate"])))<1e-12,
        "numeric_enstrophy_agreement":abs(2*local["enstrophy"]-float(Fraction(exact["gradient_l2_squared"])))<1e-12,
    }
    return {"schema_version":1,"upstream_revision":UPSTREAM,
            "reference_config":config,"exact_reference":upstream,"checks":checks,
            "software_checks_passed":all(checks.values()),
            "claim_state":"UNVERIFIED","empirical_validation":False,
            "independent_reproduction":False,"tect_runtime_connected":False,
            "measurement_scope":"declared SI observation only; not compared to nondimensional fixture",
            "limits":["same mathematical fixture, not independent experimental evidence",
                      "instantaneous finite Fourier certificate, not verified time evolution",
                      "declared source and uncertainty are not authenticated"]}

def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkout",required=True)
    parser.add_argument("--measurement")
    parser.add_argument("--output",required=True)
    args=parser.parse_args(argv)
    try:
        result=crosscheck(args.checkout,load_config(args.measurement) if args.measurement else None)
        with Path(args.output).open("xb") as handle:
            handle.write(json_bytes(result))
        print(json.dumps({"software_checks_passed":result["software_checks_passed"],
                          "empirical_validation":False,"output":args.output}))
        return 0 if result["software_checks_passed"] else 1
    except (OSError,ValueError,TypeError,ArithmeticError,subprocess.SubprocessError) as exc:
        print(str(exc),file=sys.stderr)
        if isinstance(exc,subprocess.CalledProcessError) and exc.stderr:
            print(exc.stderr,file=sys.stderr)
        return 2

if __name__=="__main__":
    raise SystemExit(main())
