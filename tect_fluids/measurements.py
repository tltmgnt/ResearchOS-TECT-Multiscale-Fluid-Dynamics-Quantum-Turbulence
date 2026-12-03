"""Passive analysis of supplied planar two-component fluid velocimetry."""
import argparse
import html
import json
import platform
from pathlib import Path
import sys
import numpy as np
from . import __version__
from .cli import json_bytes, digest, reject_duplicates, reject_constant

MAX_BYTES = 8 * 1024 * 1024

def load(path):
    with Path(path).open("rb") as f:
        raw=f.read(MAX_BYTES+1)
    if len(raw)>MAX_BYTES:
        raise ValueError("measurement exceeds 8 MiB")
    return json.loads(raw,object_pairs_hook=reject_duplicates,parse_constant=reject_constant)

def scalar(x,name):
    if type(x) not in (int,float):
        raise ValueError(name+" must be numeric")
    try:
        x=float(x)
    except OverflowError as exc:
        raise ValueError(name+" out of range") from exc
    if not np.isfinite(x):
        raise ValueError(name+" must be finite")
    return x

def axis(values,name):
    if type(values) is not list or not 3<=len(values)<=128:
        raise ValueError(name+" needs 3–128 coordinates")
    a=np.array([scalar(x,name) for x in values])
    d=np.diff(a)
    if not np.isfinite(d).all() or not (d>0).all() or not np.allclose(d,d[0],rtol=1e-8,atol=0):
        raise ValueError(name+" must be strictly increasing and uniform")
    return a,float(d[0])

def field(values,shape,name):
    if type(values) is not list or len(values)!=shape[0]:
        raise ValueError(name+" rows do not match y coordinates")
    if any(type(row) is not list or len(row)!=shape[1] for row in values):
        raise ValueError(name+" columns do not match x coordinates")
    return np.array([[scalar(x,name) for x in row] for row in values])

def validate(data):
    keys={"schema_version","source_id","method","data_kind","x_m","y_m","frames"}
    if type(data) is not dict or set(data)!=keys or type(data["schema_version"]) is not int or data["schema_version"]!=1:
        raise ValueError("invalid measurement schema")
    if type(data["source_id"]) is not str or not data["source_id"].strip():
        raise ValueError("source_id required")
    if data["method"] not in ("PIV","PTV","LDV","micro-PIV"):
        raise ValueError("unsupported method")
    if data["data_kind"] not in ("synthetic","declared_measurement"):
        raise ValueError("explicit data_kind required")
    x,dx=axis(data["x_m"],"x_m"); y,dy=axis(data["y_m"],"y_m")
    frames=data["frames"]
    if type(frames) is not list or not 1<=len(frames)<=32:
        raise ValueError("expected 1–32 frames")
    if len(frames)*len(x)*len(y)>131072:
        raise ValueError("sample count exceeds reference limit")
    parsed=[]
    for f in frames:
        if type(f) is not dict or set(f)!={"time_s","u_m_s","v_m_s","sigma_u_m_s","sigma_v_m_s"}:
            raise ValueError("invalid frame schema")
        t=scalar(f["time_s"],"time_s")
        if parsed and t<=parsed[-1][0]:
            raise ValueError("frame times must increase")
        u=field(f["u_m_s"],(len(y),len(x)),"u")
        v=field(f["v_m_s"],u.shape,"v")
        su=scalar(f["sigma_u_m_s"],"sigma_u")
        sv=scalar(f["sigma_v_m_s"],"sigma_v")
        if su<=0 or sv<=0:
            raise ValueError("positive declared component uncertainties required")
        parsed.append((t,u,v,su,sv))
    return x,y,dx,dy,parsed

def stats(a):
    return {"mean":float(np.mean(a)),"rms":float(np.sqrt(np.mean(a*a))),
            "minimum":float(np.min(a)),"maximum":float(np.max(a))}

def increments(u,v,dx,dy):
    rows=[]
    for direction,axis,spacing in (("x",1,dx),("y",0,dy)):
        n=u.shape[axis]
        for lag in range(1,min(n-1,16)+1):
            if axis==1:
                du=u[:,lag:]-u[:,:-lag]; dv=v[:,lag:]-v[:,:-lag]
                long,trans=du,dv
            else:
                du=u[lag:,:]-u[:-lag,:]; dv=v[lag:,:]-v[:-lag,:]
                long,trans=dv,du
            rows.append({"direction":direction,"lag_cells":lag,"separation_m":lag*spacing,
                         "pairs":int(du.size),"longitudinal_m2_s2":float(np.mean(long**2)),
                         "transverse_m2_s2":float(np.mean(trans**2)),
                         "total_m2_s2":float(np.mean(du**2+dv**2))})
    return rows

def frame_report(t,u,v,su,sv,dx,dy):
    # Interior central differences, no periodic wrapping or fabricated edges.
    ux=(u[1:-1,2:]-u[1:-1,:-2])/(2*dx)
    uy=(u[2:,1:-1]-u[:-2,1:-1])/(2*dy)
    vx=(v[1:-1,2:]-v[1:-1,:-2])/(2*dx)
    vy=(v[2:,1:-1]-v[:-2,1:-1])/(2*dy)
    w=vx-uy
    shear=(uy+vx)/2
    # Triangle inequality for standard deviations, without independence assumption.
    wu=sv/dx+su/dy
    divu=su/dx+sv/dy
    return {"time_s":t,"velocity_mean_m_s":[float(u.mean()),float(v.mean())],
            "resolved_specific_kinetic_energy_j_kg":float(.5*np.mean(u*u+v*v)),
            "vorticity_z_s_inv":stats(w),"planar_divergence_s_inv":stats(ux+vy),
            "planar_enstrophy_s_inv2":float(.5*np.mean(w*w)),
            "planar_strain_rate_s_inv":stats(np.sqrt(2*(ux*ux+vy*vy+2*shear*shear))),
            "interior_shape":list(w.shape),
            "vorticity_uncertainty_upper_s_inv":wu,
            "divergence_uncertainty_upper_s_inv":divu,
            "structure_functions":increments(u,v,dx,dy)}

def analyze_measurements(data):
    with np.errstate(over="raise",invalid="raise",divide="raise"):
        x,y,dx,dy,frames=validate(data)
        results=[frame_report(*frame,dx,dy) for frame in frames]
        temporal=None
        if len(frames)>=2:
            u=np.stack([f[1] for f in frames]); v=np.stack([f[2] for f in frames])
            uf=u-u.mean(axis=0); vf=v-v.mean(axis=0)
            temporal={"frame_count":len(frames),"time_weighting":"equal snapshot weights",
                      "resolved_fluctuation_energy_j_kg":float(.5*np.mean(uf*uf+vf*vf))}
    report={"schema_version":1,"source_id":data["source_id"],"method":data["method"],
            "data_kind":data["data_kind"],"grid":{"nx":len(x),"ny":len(y),"dx_m":dx,"dy_m":dy},
            "frames":results,"temporal":temporal,"spectral_flux":None,"fractal_dimension":None,
            "claim_state":"UNVERIFIED","empirical_validation":False,"independent_reproduction":False,
            "environment":{"python":platform.python_version(),"numpy":np.__version__,"package":__version__},
            "limitations":["planar two-component velocities; out-of-plane motion unresolved",
              "input is processed velocity vectors, not raw images or particle tracks",
              "declared uncertainties not authenticated; derivative bounds exclude discretization bias",
              "uncertainty bounds are standard-deviation bounds, not confidence intervals",
              "structure functions are descriptive finite-grid increments, no cascade or fractal exponent inferred",
              "equal-weight temporal statistics are not time-weighted or converged turbulence estimates"]}
    # Refuse nonfinite derived results including Python scalar arithmetic.
    json_bytes(report)
    return report

def bundle(data):
    report=analyze_measurements(data)
    page=('<!doctype html><html lang="en"><meta charset="utf-8"><title>Fluid measurements</title>'
          '<h1>Planar fluid measurement review</h1><p>Declared or synthetic data; empirical validity not established.</p>'
          '<pre style="white-space:pre-wrap">'+html.escape(json_bytes(report).decode())+'</pre></html>').encode()
    canonical=json_bytes(data)
    if len(canonical)>MAX_BYTES:
        raise ValueError("canonical measurement exceeds 8 MiB replay limit")
    files={"measurements.json":canonical,"report.json":json_bytes(report),"review.html":page}
    files["manifest.json"]=json_bytes({"sha256":{k:digest(v) for k,v in files.items()},
                                     "scope":"replay consistency, not source authenticity"})
    return files

def write(data,path):
    files=bundle(data)
    path=Path(path); path.mkdir(exist_ok=False)
    for name,content in files.items():
        (path/name).write_bytes(content)

def verify(path):
    path=Path(path)
    names={"measurements.json","report.json","review.html","manifest.json"}
    if {p.name for p in path.iterdir()}!=names or any((path/n).is_symlink() or not (path/n).is_file() for n in names):
        return False
    expected=bundle(load(path/"measurements.json"))
    return all((path/n).stat().st_size==len(b) and (path/n).read_bytes()==b for n,b in expected.items())

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    run=sub.add_parser("analyze");run.add_argument("input");run.add_argument("--output",required=True)
    check=sub.add_parser("verify");check.add_argument("bundle")
    a=p.parse_args(argv)
    try:
        if a.command=="analyze":
            write(load(a.input),a.output)
            print(json.dumps({"output":a.output,"empirical_validation":False}))
            return 0
        ok=verify(a.bundle);print(json.dumps({"replay_matches":ok,"empirical_validation":False}))
        return 0 if ok else 2
    except (ValueError,OSError,TypeError,ArithmeticError,RecursionError) as e:
        print(str(e),file=sys.stderr);return 2

if __name__=="__main__":
    raise SystemExit(main())
