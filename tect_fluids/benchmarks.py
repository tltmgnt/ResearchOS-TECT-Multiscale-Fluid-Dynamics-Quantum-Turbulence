"""Offline ingestion and collocated planar reference comparison."""
import argparse
import csv
import io
import json
from pathlib import Path
import sys
import numpy as np
from . import measurements
from .cli import digest, json_bytes, load_config

CSV_LIMIT = 2 * 1024 * 1024
HEADER = ["time_s","x_m","y_m","u_m_s","v_m_s","sigma_u_m_s","sigma_v_m_s"]
META = {"schema_version","dataset_id","data_kind","method","source_uri","license",
        "instrument","calibration_id","processing","coordinate_frame","csv_sha256","benchmark"}

def number(value, name):
    x = measurements.scalar(value,name)
    if abs(x)>1e9:
        raise ValueError(name+" outside reference bounds")
    return x

def metadata(m):
    if type(m) is not dict or set(m)!=META or type(m["schema_version"]) is not int or m["schema_version"]!=1:
        raise ValueError("invalid dataset manifest schema")
    for key in META-{"schema_version","benchmark"}:
        if type(m[key]) is not str or not m[key].strip() or len(m[key])>512:
            raise ValueError("invalid metadata: "+key)
    if m["data_kind"] not in ("synthetic","declared_measurement"):
        raise ValueError("explicit data kind required")
    if m["data_kind"]=="synthetic" and not m["dataset_id"].startswith("synthetic:"):
        raise ValueError("synthetic dataset label required")
    if m["data_kind"]=="declared_measurement" and m["dataset_id"].startswith("synthetic:"):
        raise ValueError("inconsistent dataset label")
    if m["coordinate_frame"]!="cartesian_xy_si":
        raise ValueError("only Cartesian xy SI is supported")
    b=m["benchmark"]
    if type(b) is not dict or set(b)!={"model","origin_m","offset_m_s","gradient_s_inv","rmse_limit_m_s","reference_id"} or b["model"]!="affine_planar":
        raise ValueError("expected declared affine planar benchmark")
    for key in ("origin_m","offset_m_s"):
        if type(b[key]) is not list or len(b[key])!=2:
            raise ValueError("invalid "+key)
        for v in b[key]:number(v,key)
    g=b["gradient_s_inv"]
    if type(g) is not list or len(g)!=2 or any(type(r) is not list or len(r)!=2 for r in g):
        raise ValueError("expected 2x2 velocity gradient")
    for row in g:
        for v in row:number(v,"gradient")
    if number(b["rmse_limit_m_s"],"RMSE limit")<=0:
        raise ValueError("positive RMSE limit required")
    if type(b["reference_id"]) is not str or not b["reference_id"].strip() or len(b["reference_id"])>512:
        raise ValueError("reference ID required")

def ingest(m, raw):
    metadata(m)
    if type(raw) is not bytes or not 0<len(raw)<=CSV_LIMIT:
        raise ValueError("CSV size outside bounds")
    if digest(raw)!=m["csv_sha256"]:
        raise ValueError("raw CSV fingerprint mismatch")
    try:
        reader=csv.reader(io.StringIO(raw.decode("utf-8"),newline=""),strict=True)
        if next(reader,None)!=HEADER:
            raise ValueError("CSV header must match SI schema exactly")
        records={}
        for row in reader:
            if len(row)!=len(HEADER) or len(records)>=131072:
                raise ValueError("invalid row or sample limit")
            t,x,y,u,v,su,sv=[number(float(s),name) for s,name in zip(row,HEADER)]
            if su<=0 or sv<=0:
                raise ValueError("positive declared uncertainties required")
            if (t,x,y) in records:
                raise ValueError("duplicate space-time sample")
            records[t,x,y]=(u,v,su,sv)
    except (csv.Error,UnicodeError) as exc:
        raise ValueError("invalid UTF-8 CSV") from exc
    times=sorted({k[0] for k in records})
    xs=sorted({k[1] for k in records})
    ys=sorted({k[2] for k in records})
    if not (1<=len(times)<=32 and 3<=len(xs)<=128 and 3<=len(ys)<=128):
        raise ValueError("dataset grid or frame count outside bounds")
    if len(records)!=len(times)*len(xs)*len(ys):
        raise ValueError("missing samples; complete common rectangular grid required")
    frames=[]
    for t in times:
        values=np.array([[records[t,x,y] for x in xs] for y in ys])
        su,sv=values[0,0,2:]
        if not np.all(values[:,:,2]==su) or not np.all(values[:,:,3]==sv):
            raise ValueError("uncertainties must be constant within each frame")
        frames.append({"time_s":t,"u_m_s":values[:,:,0].tolist(),"v_m_s":values[:,:,1].tolist(),
                       "sigma_u_m_s":float(su),"sigma_v_m_s":float(sv)})
    data={"schema_version":1,"source_id":m["dataset_id"],"method":m["method"],
          "data_kind":m["data_kind"],"x_m":xs,"y_m":ys,"frames":frames}
    measurements.validate(data)
    return data

def analyze(package):
    if type(package) is not dict or set(package)!={"manifest","csv_utf8"} or type(package["csv_utf8"]) is not str:
        raise ValueError("expected manifest and original UTF-8 CSV")
    m=package["manifest"]
    raw=package["csv_utf8"].encode("utf-8")
    data=ingest(m,raw)
    measurement=measurements.analyze_measurements(data)
    x,y,_,_,frames=measurements.validate(data)
    b=m["benchmark"]
    xy=np.stack(np.meshgrid(x,y,indexing="xy"),axis=-1)-np.array(b["origin_m"])
    pred=xy@np.array(b["gradient_s_inv"]).T+np.array(b["offset_m_s"])
    rows=[]
    sums=np.zeros(2)
    count=0
    with np.errstate(over="raise",invalid="raise",divide="raise"):
        for t,u,v,su,sv in frames:
            residual=np.stack((u,v),axis=-1)-pred
            flat=residual.reshape(-1,2)
            norm=np.linalg.norm(flat,axis=1)
            sq=np.sum(flat*flat,axis=0)
            sums+=sq
            count+=len(flat)
            rows.append({"time_s":t,"samples":len(flat),"component_bias_m_s":flat.mean(axis=0).tolist(),
                         "component_rmse_m_s":np.sqrt(sq/len(flat)).tolist(),
                         "vector_rmse_m_s":float(np.sqrt(sq.sum()/len(flat))),
                         "vector_mae_m_s":float(norm.mean()),
                         "max_vector_error_m_s":float(norm.max()),
                         "normalized_residual_rms":float(np.sqrt(np.mean((flat/np.array([su,sv]))**2)))})
        rmse=float(np.sqrt(sums.sum()/count))
    result={"schema_version":1,"dataset_id":m["dataset_id"],"data_kind":m["data_kind"],
            "provenance":{"declared":m,"raw_sha256":digest(raw),"raw_hash_matches":True,
                          "processed_sha256":digest(json_bytes(data)),"source_authenticated":False},
            "measurement":measurement,"benchmark":{"reference":b,"frames":rows,"samples":count,
                         "vector_rmse_m_s":rmse,"declared_rmse_limit_m_s":b["rmse_limit_m_s"],
                         "comparison_status":"WITHIN_DECLARED_LIMIT" if rmse<=b["rmse_limit_m_s"] else "OUTSIDE_DECLARED_LIMIT"},
            "claim_state":"UNVERIFIED","empirical_validation":False,"independent_reproduction":False,
            "limitations":["Source, licensing, calibration and reference independence are declarations, not verified facts",
                           "Only complete uniform collocated planar SI vectors; no interpolation or missing-data imputation",
                           "Affine reference parameters and error limit are supplied, not fitted; preregistration is not authenticated",
                           "Normalized residuals use declared component uncertainty only, not a statistical confidence test",
                           "No model uncertainty, covariance, discretization bias or out-of-plane flow resolved",
                           "Agreement with the supplied limit is not scientific validation"]}
    json_bytes(result)
    return result

def bundle(package):
    report=analyze(package)
    inputs=json_bytes(package)
    if len(inputs)>measurements.MAX_BYTES:
        raise ValueError("canonical package exceeds replay limit")
    files={"inputs.json":inputs,"report.json":json_bytes(report)}
    files["manifest.json"]=json_bytes({"sha256":{k:digest(v) for k,v in files.items()},
                                       "scope":"local consistency, not authenticated provenance"})
    return files,report

def write(package,path):
    files,r=bundle(package)
    path=Path(path)
    path.mkdir(exist_ok=False)
    for k,v in files.items():(path/k).write_bytes(v)
    return r

def verify(path):
    path=Path(path)
    names={"inputs.json","report.json","manifest.json"}
    if {p.name for p in path.iterdir()}!=names or any((path/k).is_symlink() or not (path/k).is_file() for k in names):
        return False
    files,_=bundle(measurements.load(path/"inputs.json"))
    return all((path/k).stat().st_size==len(v) and (path/k).read_bytes()==v for k,v in files.items())

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    run=sub.add_parser("ingest")
    run.add_argument("manifest");run.add_argument("csv");run.add_argument("--output",required=True)
    fixture=sub.add_parser("run")
    fixture.add_argument("package");fixture.add_argument("--output",required=True)
    check=sub.add_parser("verify");check.add_argument("bundle")
    a=p.parse_args(argv)
    try:
        if a.command=="verify":
            ok=verify(a.bundle)
            print(json.dumps({"replay_matches":ok,"empirical_validation":False}))
            return 0 if ok else 2
        if a.command=="ingest":
            with Path(a.csv).open("rb") as f:raw=f.read(CSV_LIMIT+1)
            if len(raw)>CSV_LIMIT:raise ValueError("CSV exceeds size limit")
            package={"manifest":load_config(a.manifest),"csv_utf8":raw.decode("utf-8")}
        else:
            package=measurements.load(a.package)
        r=write(package,a.output)
        print(json.dumps({"comparison_status":r["benchmark"]["comparison_status"],"empirical_validation":False}))
        return 0
    except (ValueError,OSError,TypeError,ArithmeticError,RecursionError) as exc:
        print(str(exc),file=sys.stderr)
        return 2

if __name__=="__main__":
    raise SystemExit(main())
