"""Bounded process-parallel 3D simulation ensembles and runtime observations."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import math
import multiprocessing as mp
import os
from pathlib import Path
import platform
import re
import statistics
import sys
import time
import numpy as np
from . import navier_stokes3d as ns
from .cli import digest, json_bytes, load_config, reject_duplicates, reject_constant

THREAD_KEYS=("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS",
             "BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS")
MAX_FILE=8*1024*1024
ATOL=1e-12
RTOL=1e-9

def validate(c):
    if type(c) is not dict or set(c)!={"workers","repeats","jobs"}:
        raise ValueError("invalid ensemble configuration")
    if type(c["workers"]) is not int or not 1<=c["workers"]<=4:
        raise ValueError("expected 1–4 workers")
    if type(c["repeats"]) is not int or not 1<=c["repeats"]<=3:
        raise ValueError("expected 1–3 repetitions")
    if type(c["jobs"]) is not list or not 2<=len(c["jobs"])<=12:
        raise ValueError("expected 2–12 jobs")
    if c["workers"]>len(c["jobs"]):raise ValueError("workers exceed job count")
    seen=set();work=0
    for j in c["jobs"]:
        if type(j) is not dict or set(j)!={"id","config"}:
            raise ValueError("invalid job declaration")
        name=j["id"]
        if type(name) is not str or not re.fullmatch("[a-zA-Z0-9_-]{1,48}",name) or name in seen:
            raise ValueError("invalid or duplicate job ID")
        seen.add(name)
        cfg=ns.validate(j["config"])
        if cfg["steps"]>40 or cfg["steps"]//cfg["sample_every"]>10:
            raise ValueError("ensemble job exceeds step or sample budget")
        work+=cfg["grid"]**3*cfg["steps"]
    if work*c["repeats"]>8_000_000:
        raise ValueError("ensemble aggregate work budget exceeded")
    return c

def _job(j):
    # Return report only; the final full complex field remains in the worker.
    r,u=ns.solve(j["config"])
    # Hash normalized coefficients, with explicit byte order and layout.
    field=np.ascontiguousarray(u,dtype="<c16")
    return {"id":j["id"],"config_sha256":digest(json_bytes(j["config"])),
            "report_sha256":digest(json_bytes(r)),"final_field_sha256":digest(field.tobytes()),
            "final_field_shape":list(field.shape),"final_field_bytes":field.nbytes,"report":r}

def serial(jobs):
    return [_job(j) for j in jobs]

def parallel(jobs,workers):
    # Spawn avoids inherited FFT/BLAS process state. map preserves input order.
    # No external input is executed as Python code.
    with ProcessPoolExecutor(max_workers=workers,mp_context=mp.get_context("spawn")) as pool:
        return list(pool.map(_job,jobs,chunksize=1))

def numerical_match(a,b):
    if type(a) is not type(b):return False
    if type(a) is dict:
        return a.keys()==b.keys() and all(numerical_match(a[k],b[k]) for k in a)
    if type(a) is list:
        return len(a)==len(b) and all(numerical_match(x,y) for x,y in zip(a,b))
    if type(a) is float:return math.isfinite(a) and math.isfinite(b) and math.isclose(a,b,rel_tol=RTOL,abs_tol=ATOL)
    return a==b

def compare(a,b):
    if [r["id"] for r in a]!=[r["id"] for r in b]:
        raise ValueError("ensemble job order mismatch")
    return [{"id":x["id"],"report_bytes_match":x["report_sha256"]==y["report_sha256"],
             "report_values_match":numerical_match(x["report"],y["report"]),
             "final_field_bytes_match":x["final_field_sha256"]==y["final_field_sha256"],
             "config_matches":x["config_sha256"]==y["config_sha256"],
             "software_checks_passed":x["report"]["software_checks_passed"] and y["report"]["software_checks_passed"]}
            for x,y in zip(a,b)]

def run(c):
    c=validate(c);jobs=c["jobs"];workers=c["workers"]
    baseline=None;comparisons=[];timings=[]
    for i in range(c["repeats"]):
        result={};elapsed={}
        # Alternate ordering to reduce systematic warm-up/order effects.
        order=("serial","parallel") if i%2==0 else ("parallel","serial")
        for mode in order:
            t=time.perf_counter()
            result[mode]=serial(jobs) if mode=="serial" else parallel(jobs,workers)
            elapsed[mode]=time.perf_counter()-t
        if baseline is None:baseline=result["serial"]
        comparisons.append({"repeat":i+1,"serial_vs_parallel":compare(result["serial"],result["parallel"]),
                            "serial_vs_first_serial":compare(baseline,result["serial"])})
        timings.append({"repeat":i+1,"order":list(order),"serial_seconds":elapsed["serial"],"parallel_seconds":elapsed["parallel"]})
    pairs=[p for r in comparisons for k in ("serial_vs_parallel","serial_vs_first_serial") for p in r[k]]
    checks={"report_values_match":all(p["report_values_match"] for p in pairs),
            "report_bytes_match":all(p["report_bytes_match"] for p in pairs),
            "final_field_bytes_match":all(p["final_field_bytes_match"] for p in pairs),
            "config_matches":all(p["config_matches"] for p in pairs),
            "solver_checks_passed":all(p["software_checks_passed"] for p in pairs)}
    numerical={"schema_version":1,"config_sha256":digest(json_bytes(c)),"jobs":baseline,
               "comparisons":comparisons,"checks":checks,"software_checks_passed":all(checks.values()),
               "claim_state":"UNVERIFIED","empirical_validation":False,"independent_reproduction":False}
    s=statistics.median(t["serial_seconds"] for t in timings)
    p=statistics.median(t["parallel_seconds"] for t in timings)
    field_sizes=sorted((r["final_field_bytes"] for r in baseline),reverse=True)
    performance={"schema_version":1,"timings":timings,"median_serial_seconds":s,
                 "median_parallel_seconds":p,"observed_speedup":s/p if p>0 else None,
                 "observed_parallel_efficiency":s/(p*workers) if p>0 else None,
                 "workers_requested":workers,"logical_cpu_count":os.cpu_count(),
                 "environment":{"python":platform.python_version(),"numpy":np.__version__,
                                "platform":platform.platform(),"machine":platform.machine(),
                                "thread_environment":{k:os.environ.get(k) for k in THREAD_KEYS}},
                 "final_coefficient_payload_bytes_avoided":sum(field_sizes),
                 "concurrent_final_field_bytes_proxy":sum(field_sizes[:workers]),
                 "limitations":["Process-level ensemble parallelism only, not a distributed single simulation or parallel FFT",
                                "Wall time includes process startup, imports, serialization and shutdown; no guaranteed speedup",
                                "Thread environment is recorded, not enforced; effective native thread counts and CPU quota may differ",
                                "Final coefficient bytes are exact payload sizes; concurrent field bytes are a proxy, not peak RSS",
                                "No runtime reproducibility requirement; numerical hashes are compared separately"]}
    return numerical,performance

def write(c,path):
    numerical,performance=run(c)
    files={"config.json":json_bytes(c),"numerical.json":json_bytes(numerical),
           "performance.json":json_bytes(performance)}
    if any(len(v)>MAX_FILE for v in files.values()):raise ValueError("ensemble output exceeds limit")
    files["manifest.json"]=json_bytes({"sha256":{k:digest(v) for k,v in files.items()},
                                      "scope":"local fingerprints, not authentication"})
    path=Path(path);path.mkdir(exist_ok=False)
    for k,v in files.items():(path/k).write_bytes(v)
    return numerical,performance

def verify(path):
    path=Path(path);names={"config.json","numerical.json","performance.json","manifest.json"}
    if {p.name for p in path.iterdir()}!=names or any((path/k).is_symlink() or not (path/k).is_file() for k in names):
        return {"fingerprints_match":False,"serial_replay_matches":False}
    raw={}
    for k in names:
        with (path/k).open("rb") as f:raw[k]=f.read(MAX_FILE+1)
        if len(raw[k])>MAX_FILE:raise ValueError("ensemble file exceeds limit")
    def parse(k):return json.loads(raw[k],object_pairs_hook=reject_duplicates,parse_constant=reject_constant)
    m=parse("manifest.json")
    if type(m) is not dict or m.get("sha256")!={k:digest(raw[k]) for k in names-{"manifest.json"}}:
        return {"fingerprints_match":False,"serial_replay_matches":False}
    c=validate(parse("config.json"));n=parse("numerical.json")
    replay=serial(c["jobs"])
    ok=(n["config_sha256"]==digest(json_bytes(c)) and json_bytes(n["jobs"])==json_bytes(replay))
    return {"fingerprints_match":True,"serial_replay_matches":ok,"parallel_rerun_performed":False,
            "timing_replayed":False,"empirical_validation":False,"independent_reproduction":False}

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    r=sub.add_parser("run");r.add_argument("config");r.add_argument("--output",required=True)
    v=sub.add_parser("verify");v.add_argument("bundle")
    a=p.parse_args(argv)
    try:
        if a.command=="verify":
            r=verify(a.bundle);print(json.dumps(r))
            return 0 if r["fingerprints_match"] and r["serial_replay_matches"] else 2
        n,pf=write(load_config(a.config),a.output)
        print(json.dumps({"software_checks_passed":n["software_checks_passed"],"observed_speedup":pf["observed_speedup"],"empirical_validation":False}))
        return 0 if n["software_checks_passed"] else 1
    except (ValueError,OSError,TypeError,ArithmeticError,KeyError,RuntimeError,RecursionError) as exc:
        print(str(exc),file=sys.stderr);return 2

if __name__=="__main__":
    raise SystemExit(main())
