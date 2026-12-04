"""Local release-candidate qualification, not release approval or certification."""
import argparse
import importlib.metadata as md
from importlib.resources import files
import json
from pathlib import Path
import platform
import subprocess
import sys
import numpy as np
from . import __version__, study, ensemble, campaign
from .cli import digest, json_bytes
from .evidence_view import inspect_bundle

ASSETS=("index.html","style.css","app.js","volume.js")
BASELINE_NUMPY="2.2.6"
BASELINE_PYTHON={(3,11),(3,12)}
DIST="tect-multiscale-fluids"

def installed():
    distribution=md.distribution(DIST)
    assets=files("tect_fluids").joinpath("workspace_assets")
    return {"distribution_version":distribution.version,"module_version":__version__,
            "python":platform.python_version(),"numpy":np.__version__,"platform":platform.platform(),
            "assets":{name:digest(assets.joinpath(name).read_bytes()) for name in ASSETS},
            "version_consistent":distribution.version==__version__,
            "candidate_version":__version__=="0.2.0rc1",
            "reference_dependency_profile":np.__version__==BASELINE_NUMPY and sys.version_info[:2] in BASELINE_PYTHON}

def qualify(study_path,ensemble_path,remetheon,core):
    env=installed()
    s=inspect_bundle(study_path)
    a=campaign.audit(study_path)
    replay=study.verify(study_path,remetheon,core)
    e=ensemble.verify(ensemble_path)
    checks={"installed_version_consistent":env["version_consistent"],
            "candidate_version":env["candidate_version"],
            "reference_dependency_profile":env["reference_dependency_profile"],
            "expected_study_schema":s["schema_version"]==11 and len(s["cases"])==18,
            "expected_upstream_revisions":s["remetheon_revision"]==study.UPSTREAM and s["researchos_revision"]==study.CORE_REVISION,
            "canonical_study_replay":replay,
            "recorded_governance_replay":s["recorded_replay_matches"],
            "no_reported_software_failures":a["no_reported_software_failures"],
            "selected_audit":a["all_selected_metrics_match"] and len(a["metrics"])==47,
            "ensemble_fingerprints":e["fingerprints_match"],
            "ensemble_serial_replay":e["serial_replay_matches"]}
    # Bind numerical ensemble claims to the verified file, not a timing claim.
    numerical=campaign.parse(campaign.read(Path(ensemble_path)/"numerical.json",ensemble.MAX_FILE))
    checks["recorded_ensemble_checks"]=numerical.get("software_checks_passed") is True and all(numerical.get("checks",{}).get(k) is True for k in ("report_values_match","report_bytes_match","final_field_bytes_match","config_matches","solver_checks_passed"))
    return {"schema_version":1,"release_candidate":__version__,"environment":env,
            "study_manifest_sha256":digest(campaign.read(Path(study_path)/"manifest.json")),
            "ensemble_manifest_sha256":digest(campaign.read(Path(ensemble_path)/"manifest.json")),
            "checks":checks,"qualification_checks_passed":all(checks.values()),
            "case_inventory":s["cases"],"selected_audit_metric_count":len(a["metrics"]),
            "new_canonical_replay_performed":True,"new_parallel_replay_performed":False,
            "empirical_validation":False,"independent_reproduction":False,"claim_state":"UNVERIFIED",
            "publication_approved":False,"production_approved":False,
            "outstanding":["Release review and merge of stacked branches",
                           "Dependency vulnerability and supply-chain review, signature and hash-locked distributions",
                           "Independent browser, accessibility and security review",
                           "Independent scientific review and real experimental data acquisition",
                           "Geometry-matched empirical validation and performance characterization"]}

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    sub.add_parser("environment")
    q=sub.add_parser("qualify")
    for name in ("study","ensemble","remetheon","researchos","output"):q.add_argument("--"+name,required=True)
    a=p.parse_args(argv)
    try:
        if a.command=="environment":
            print(json.dumps(installed(),sort_keys=True));return 0
        r=qualify(a.study,a.ensemble,a.remetheon,a.researchos)
        raw=json_bytes(r)
        out=Path(a.output);out.mkdir(exist_ok=False)
        (out/"qualification.json").write_bytes(raw)
        (out/"manifest.json").write_bytes(json_bytes({"sha256":{"qualification.json":digest(raw)},"scope":"local fingerprint only"}))
        print(json.dumps({"qualification_checks_passed":r["qualification_checks_passed"],"checks":r["checks"],"publication_approved":False,"empirical_validation":False}))
        return 0 if r["qualification_checks_passed"] else 1
    except (ValueError,OSError,TypeError,KeyError,ArithmeticError,RecursionError,subprocess.SubprocessError) as exc:
        print(str(exc),file=sys.stderr);return 2

if __name__=="__main__":
    raise SystemExit(main())
