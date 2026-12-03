"""Create and replay immutable-by-convention local evidence bundles."""
import argparse
import hashlib
import html
import json
import platform
from pathlib import Path
import sys
import numpy as np
from . import __version__
from .models import analyze

def json_bytes(value):
    return (json.dumps(value,sort_keys=True,indent=2,allow_nan=False)+"\n").encode()

def reject_duplicates(pairs):
    result={}
    for k,v in pairs:
        if k in result:
            raise ValueError("duplicate JSON key: "+k)
        result[k]=v
    return result

def reject_constant(value):
    raise ValueError("nonfinite JSON constant: "+value)

def load_config(path):
    with Path(path).open("rb") as handle:
        data=handle.read(65537)
    if len(data)>65536:
        raise ValueError("config exceeds 64 KiB")
    return json.loads(data,object_pairs_hook=reject_duplicates,parse_constant=reject_constant)

def digest(data):
    return hashlib.sha256(data).hexdigest()

def render(report):
    d=report["diagnostics"]
    rows=[r for r in d["spectrum"] if r["energy"]>1e-15]
    max_energy=max((r["energy"] for r in rows),default=1.)
    bars="".join(f'<rect x="{25+i*30}" y="{140-110*r["energy"]/max_energy:.4f}" width="18" height="{110*r["energy"]/max_energy:.4f}" fill="#247ba0"/><text x="{34+i*30}" y="154" text-anchor="middle" font-size="10">{r["k"]}</text>' for i,r in enumerate(rows))
    return ('<!doctype html><html lang="en"><meta charset="utf-8"><title>Fluid reference review</title>'
            '<style>body{font:16px system-ui;max-width:900px;margin:2rem auto;padding:1rem}pre{white-space:pre-wrap;background:#eee;padding:1rem}</style>'
            '<h1>Multiscale fluid reference review</h1><p>Synthetic reference only; empirical validation outstanding.</p>'
            '<h2>Shell energy spectrum</h2><svg viewBox="0 0 '+str(max(240,60+30*len(rows)))+' 170" role="img" aria-label="Linear shell energy chart">'+bars+'</svg>'
            '<h2>Full report</h2><pre>'+html.escape(json_bytes(report).decode())+'</pre></html>').encode()

def bundle(config):
    report=analyze(config)
    report["environment"]={"python":platform.python_version(),"numpy":np.__version__,"package":__version__}
    files={"config.json":json_bytes(config),"report.json":json_bytes(report),"review.html":render(report)}
    files["manifest.json"]=json_bytes({"sha256":{k:digest(v) for k,v in files.items()},
                                     "scope":"local consistency, not authenticity"})
    return files,report

def write_bundle(config,output):
    files,report=bundle(config)
    output=Path(output)
    output.mkdir(exist_ok=False)
    for name,data in files.items():
        (output/name).write_bytes(data)
    return report

def verify_bundle(path):
    path=Path(path)
    if set(p.name for p in path.iterdir())!={"config.json","report.json","review.html","manifest.json"}:
        return False
    expected,_=bundle(load_config(path/"config.json"))
    return all(not (path/name).is_symlink() and (path/name).is_file()
               and (path/name).stat().st_size==len(data)
               and (path/name).read_bytes()==data for name,data in expected.items())

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    run=sub.add_parser("run");run.add_argument("config");run.add_argument("--output",required=True)
    verify=sub.add_parser("verify");verify.add_argument("bundle")
    args=p.parse_args(argv)
    try:
        if args.command=="run":
            report=write_bundle(load_config(args.config),args.output)
            print(json.dumps({"software_checks_passed":report["software_checks_passed"],
                              "empirical_validation":False,"output":args.output}))
            return 0 if report["software_checks_passed"] else 1
        valid=verify_bundle(args.bundle)
        print(json.dumps({"replay_matches":valid,"empirical_validation":False}))
        return 0 if valid else 2
    except (OSError,ValueError,TypeError,RecursionError) as exc:
        print(str(exc),file=sys.stderr)
        return 2

if __name__=="__main__":
    raise SystemExit(main())
