"""Bounded read-only inspection of an explicitly selected local study bundle."""
import json
from pathlib import Path
from .cli import digest, json_bytes, reject_duplicates, reject_constant

NAMES={"inputs.json","summary.json","reports.json","tect.json","review.html","manifest.json"}
LIMIT=16*1024*1024

def inspect_bundle(path):
    path=Path(path)
    if {p.name for p in path.iterdir()}!=NAMES or any((path/k).is_symlink() or not (path/k).is_file() for k in NAMES):
        raise ValueError("unexpected bundle inventory")
    raw={}
    for name in sorted(NAMES):
        with (path/name).open("rb") as f:raw[name]=f.read(LIMIT+1)
        if len(raw[name])>LIMIT:raise ValueError("bundle file exceeds inspection limit")
    def parse(name):
        return json.loads(raw[name],object_pairs_hook=reject_duplicates,parse_constant=reject_constant)
    manifest=parse("manifest.json")
    if type(manifest) is not dict or set(manifest.get("sha256",{}))!=NAMES-{"manifest.json"}:
        raise ValueError("invalid manifest inventory")
    if any(manifest["sha256"][k]!=digest(raw[k]) for k in NAMES-{"manifest.json"}):
        raise ValueError("bundle fingerprint mismatch")
    summary=parse("summary.json")
    reports=parse("reports.json")
    governance=parse("tect.json")
    cases=summary["cases"]
    claims=governance["report"]["state"]["claims"]
    evidence=governance["report"]["state"]["evidence"]
    ledger=governance["ledger"]
    if any(type(v) is not dict for v in (cases,reports,claims,evidence)) or type(ledger) is not list:
        raise ValueError("invalid study structure")
    if not cases or len(cases)>64 or set(cases)!=set(reports) or set(cases)!=set(claims) or len(evidence)>256 or len(ledger)>512:
        raise ValueError("inconsistent study inventory")
    rows=[]
    for key,s in sorted(cases.items()):
        if s["report_sha256"]!=digest(json_bytes(reports[key])):
            raise ValueError("case report fingerprint mismatch")
        if s["software_status"] not in ("PASS","FAIL","NOT_ASSESSED"):
            raise ValueError("unknown software status")
        if claims[key]["state"]!="UNVERIFIED" or s.get("empirical_validation") is not False:
            raise ValueError("only unverified reference bundles supported")
        rows.append({"id":key,"scope":s["scope"],"software_status":s["software_status"],
                     "claim_state":claims[key]["state"],"report_sha256":s["report_sha256"]})
    if summary.get("empirical_validation") is not False or summary.get("claim_state")!="UNVERIFIED":
        raise ValueError("only unverified reference bundles supported")
    if any(v.get("result")!="UNCERTAIN" or v.get("weight")!=0 for v in evidence.values()):
        raise ValueError("unexpected evidence assurance")
    return {"available":True,"schema_version":summary["schema_version"],"file_hashes_match":True,
            "case_hashes_match":True,"source_authenticated":False,"replay_performed":False,
            "recorded_replay_matches":governance.get("replay_matches") is True,
            "empirical_validation":False,"cases":rows,
            "ledger_entries":len(ledger),"evidence_records":len(evidence),
            "evidence":[{"id":k,"result":v["result"],"weight":v["weight"]} for k,v in sorted(evidence.items())],
            "remetheon_revision":summary.get("remetheon_revision"),"researchos_revision":summary.get("researchos_revision"),
            "scope":"Local fingerprint inspection only; recorded replay is not a new runtime execution or independent validation."}
