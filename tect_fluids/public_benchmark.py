"""Offline comparison of published PIV and numerical midplane flow-rate ratios."""
import argparse
import csv
from decimal import Decimal, InvalidOperation
import io
import json
import math
from pathlib import Path
import sys
from .cli import digest, json_bytes, load_config
from .measurements import load

DOI="10.5061/dryad.xksn02vwk"
SOURCE="https://doi.org/"+DOI
FILES={"experiment":"Experimental_flowrates_Figure2.csv",
       "simulation":"Numerical_flowrates_5x5arrays_Comparison_with_experiments_Figure2.csv"}
KEYS=("width_mm","spacing_mm","confinement","porosity","reynolds")
LIMIT=256*1024

def numeric(s):
    if not isinstance(s,str) or len(s)>64:raise ValueError("invalid numeric cell")
    try:d=Decimal(s.strip())
    except InvalidOperation as exc:raise ValueError("invalid decimal cell") from exc
    if not d.is_finite() or abs(d)>Decimal("1e12") or (d and abs(d)<Decimal("1e-12")):
        raise ValueError("numeric cell outside bounds")
    return d

def rows(raw,groups,kind):
    if type(raw) is not str or not 0<len(raw.encode("utf-8"))<=LIMIT:
        raise ValueError("CSV outside size limit")
    reader=csv.DictReader(io.StringIO(raw,newline=""),strict=True)
    header=reader.fieldnames
    if not header or len(header)>256 or len(set(header))!=len(header):
        raise ValueError("unique CSV headers required")
    fields=set(KEYS)|{"total","entering"}
    if kind=="experiment":fields|={"spread_total","spread_entering"}
    if type(groups) is not list or not 1<=len(groups)<=8:
        raise ValueError("expected 1–8 column groups")
    for group in groups:
        if type(group) is not dict or set(group)!={"columns","selectors"}:raise ValueError("invalid group")
        mapping=group["columns"];selectors=group["selectors"]
        if type(mapping) is not dict or set(mapping)!=fields or any(type(v) is not str or v not in header for v in mapping.values()) or len(set(mapping.values()))!=len(mapping):
            raise ValueError("invalid column mapping")
        if type(selectors) is not dict or not selectors or any(type(k) is not str or k not in header or type(v) is not str or not v.strip() for k,v in selectors.items()):
            raise ValueError("explicit geometry selector required")
    found={}
    for i,row in enumerate(reader,2):
        if i>4097 or None in row or any(v is None for v in row.values()):
            raise ValueError("invalid CSV row or row limit")
        for group in groups:
            mapping=group["columns"]
            if any(row[k].strip()!=v.strip() for k,v in group["selectors"].items()):continue
            cells={k:row[v].strip() for k,v in mapping.items()}
            if not any(cells.values()):continue
            if not all(cells.values()):raise ValueError("missing mapped value")
            vals={k:numeric(v) for k,v in cells.items()}
            key=tuple(vals[k] for k in KEYS)
            if key in found:raise ValueError("duplicate matched condition; no implicit averaging")
            if key[0]<=0 or key[1]<=0 or not 0<key[2]<=1 or not 0<key[3]<1 or key[4]<=0:
                raise ValueError("invalid physical condition")
            total,entering=float(vals["total"]),float(vals["entering"])
            if total<=0 or entering<0:raise ValueError("invalid flow rate")
            ratio=entering/total
            r={"ratio":ratio,"source_row":i}
            if kind=="experiment":
                st,se=float(vals["spread_total"]),float(vals["spread_entering"])
                if min(st,se)<0:raise ValueError("negative reported spread")
                # First-order sensitivity, not a calibrated uncertainty or CI.
                a=se/total;b=entering*st/(total*total)
                r["ratio_spread_sensitivity"]={"rho_minus_one":a+b,"rho_zero":math.hypot(a,b),"rho_plus_one":abs(a-b)}
            found[key]=r
    if not found:raise ValueError("no rows selected")
    return found

def key_json(key):
    return {k:format(v.normalize(),"f") for k,v in zip(KEYS,key)}

def analyze(package):
    if type(package) is not dict or set(package)!={"manifest","experiment_csv","simulation_csv"}:
        raise ValueError("expected manifest and two original CSV texts")
    m=package["manifest"]
    if type(m) is not dict or set(m)!={"schema_version","source_doi","data_kind","geometry","flow_rate_unit_note","experiment","simulation"} or type(m["schema_version"]) is not int or m["schema_version"]!=1:
        raise ValueError("invalid manifest")
    if m["source_doi"]!=DOI or m["geometry"]!="5x5" or m["data_kind"] not in ("synthetic_fixture","declared_public_download"):
        raise ValueError("unsupported source or geometry")
    if type(m["flow_rate_unit_note"]) is not str or not m["flow_rate_unit_note"].strip() or len(m["flow_rate_unit_note"])>512:
        raise ValueError("declare common units within each ratio and spread")
    data={}
    for kind in FILES:
        d=m[kind];raw=package[kind+"_csv"]
        if type(d) is not dict or set(d)!={"filename","sha256","groups"} or d["filename"]!=FILES[kind] or type(raw) is not str:
            raise ValueError("invalid file declaration")
        if digest(raw.encode("utf-8"))!=d["sha256"]:raise ValueError("raw CSV fingerprint mismatch")
        data[kind]=rows(raw,d["groups"],kind)
    e,s=data["experiment"],data["simulation"]
    matched=sorted(e.keys()&s.keys())
    if not matched:raise ValueError("no exactly matched physical conditions")
    out=[]
    for key in matched:
        residual=s[key]["ratio"]-e[key]["ratio"]
        out.append({"condition":key_json(key),"measured_ratio":e[key]["ratio"],"predicted_ratio":s[key]["ratio"],
                    "residual_prediction_minus_measurement":residual,
                    "measurement_spread_sensitivity":e[key]["ratio_spread_sensitivity"],
                    "experiment_source_row":e[key]["source_row"],"simulation_source_row":s[key]["source_row"]})
    residuals=[r["residual_prediction_minus_measurement"] for r in out]
    result={"schema_version":1,"source_doi":DOI,"source_uri":SOURCE,"data_kind":m["data_kind"],
            "source_authenticated":False,"license_review":"Dryad CC0 policy; verify selected downloaded version",
            "matched_conditions":len(out),"experiment_selected_conditions":len(e),"simulation_selected_conditions":len(s),
            "unmatched_experiment":[key_json(k) for k in sorted(e.keys()-s.keys())],
            "unmatched_simulation":[key_json(k) for k in sorted(s.keys()-e.keys())],
            "rows":out,"ratio_rmse":math.sqrt(math.fsum(v*v for v in residuals)/len(out)),
            "ratio_mae":math.fsum(abs(v) for v in residuals)/len(out),
            "ratio_bias":math.fsum(residuals)/len(out),
            "comparison_status":"DESCRIPTIVE_ONLY","claim_state":"UNVERIFIED",
            "empirical_validation":False,"independent_reproduction":False,
            "limitations":["Published numerical predictions are not predictions from TECT solvers",
                           "Only exact decimal condition joins; unmatched conditions are reported, no interpolation or tolerance matching",
                           "Column mapping, geometry selection, units and download provenance are user declarations",
                           "Published PIV standard deviations are treated as spread, not standard uncertainty of a mean",
                           "First-order ratio spread sensitivity varies unknown correlation; no confidence intervals or model uncertainty inferred",
                           "No validation threshold or scientific claim promotion"]}
    json_bytes(result)
    return result

def bundle(package):
    r=analyze(package)
    files={"inputs.json":json_bytes(package),"report.json":json_bytes(r)}
    files["manifest.json"]=json_bytes({"sha256":{k:digest(v) for k,v in files.items()},"scope":"local consistency, not source authentication"})
    return files,r

def write(package,path):
    files,r=bundle(package);path=Path(path);path.mkdir(exist_ok=False)
    for k,v in files.items():(path/k).write_bytes(v)
    return r

def verify(path):
    path=Path(path);names={"inputs.json","report.json","manifest.json"}
    if {p.name for p in path.iterdir()}!=names or any((path/k).is_symlink() or not (path/k).is_file() for k in names):return False
    files,_=bundle(load(path/"inputs.json"))
    return all((path/k).stat().st_size==len(v) and (path/k).read_bytes()==v for k,v in files.items())

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    run=sub.add_parser("run");run.add_argument("package");run.add_argument("--output",required=True)
    ingest=sub.add_parser("ingest");ingest.add_argument("manifest");ingest.add_argument("experiment");ingest.add_argument("simulation");ingest.add_argument("--output",required=True)
    check=sub.add_parser("verify");check.add_argument("bundle")
    a=p.parse_args(argv)
    try:
        if a.command=="verify":
            ok=verify(a.bundle);print(json.dumps({"replay_matches":ok,"empirical_validation":False}))
            return 0 if ok else 2
        if a.command=="ingest":
            package={"manifest":load_config(a.manifest)}
            for kind in FILES:
                with Path(getattr(a,kind)).open("rb") as f:raw=f.read(LIMIT+1)
                if len(raw)>LIMIT:raise ValueError("CSV outside size limit")
                package[kind+"_csv"]=raw.decode("utf-8")
        else:package=load(a.package)
        r=write(package,a.output)
        print(json.dumps({"matched_conditions":r["matched_conditions"],"comparison_status":r["comparison_status"],"empirical_validation":False}))
        return 0
    except (ValueError,OSError,TypeError,ArithmeticError,RecursionError,csv.Error) as exc:
        print(str(exc),file=sys.stderr);return 2

if __name__=="__main__":
    raise SystemExit(main())
