"""Finite-scale geometry of supplied planar fluid velocities; no cascade inference."""
import argparse
from collections import deque
import html
import json
import math
from pathlib import Path
import platform
import sys
import numpy as np
from . import __version__
from .cli import json_bytes, digest
from .measurements import validate, load, MAX_BYTES

def dyadic_square(shape):
    n,m=shape
    return n==m and n>=2 and n&(n-1)==0

def haar_energy(u,v):
    """Orthonormal 2D Haar decomposition; half mean squared velocity."""
    if not dyadic_square(u.shape):
        return {"status":"UNAVAILABLE","reason":"square dyadic grid required; no cropping"}
    n=u.shape[0]
    original=float(.5*np.mean(u*u+v*v))
    rows=[]
    a,b=u.copy(),v.copy()
    side=1
    while a.shape[0]>1:
        coeff=[]
        for arr in (a,b):
            p,q,r,s=arr[::2,::2],arr[::2,1::2],arr[1::2,::2],arr[1::2,1::2]
            coeff.append(((p+q+r+s)/2,(p-q+r-s)/2,(p+q-r-s)/2,(p-q-r+s)/2))
        side*=2
        details=[float(.5*(np.sum(coeff[0][i]**2)+np.sum(coeff[1][i]**2))/n**2) for i in (1,2,3)]
        rows.append({"support_side_cells":side,"x_detail_j_kg":details[0],
                     "y_detail_j_kg":details[1],"diagonal_detail_j_kg":details[2],
                     "total_detail_j_kg":sum(details)})
        a,b=coeff[0][0],coeff[1][0]
    coarse=float(.5*(a.item()**2+b.item()**2)/n**2)
    reconstructed=coarse+sum(r["total_detail_j_kg"] for r in rows)
    return {"status":"DESCRIPTIVE","scales":rows,"coarse_energy_j_kg":coarse,
            "input_energy_j_kg":original,"reconstructed_energy_j_kg":reconstructed,
            "closure_error_j_kg":abs(original-reconstructed),
            "closure_passed":math.isclose(original,reconstructed,rel_tol=1e-12,abs_tol=1e-15)}

def components(mask,dx,dy):
    """Four-neighbor excursion components; no periodic wrapping."""
    visited=np.zeros_like(mask,dtype=bool)
    rows=[]
    ny,nx=mask.shape
    for y,x in zip(*np.nonzero(mask)):
        if visited[y,x]:continue
        visited[y,x]=True
        queue=deque([(int(y),int(x))])
        count=0; sy=0; sx=0; edge=False
        while queue:
            j,i=queue.popleft();count+=1;sy+=j;sx+=i
            edge |= j==0 or i==0 or j==ny-1 or i==nx-1
            for jj,ii in ((j-1,i),(j+1,i),(j,i-1),(j,i+1)):
                if 0<=jj<ny and 0<=ii<nx and mask[jj,ii] and not visited[jj,ii]:
                    visited[jj,ii]=True;queue.append((jj,ii))
        rows.append({"cells":count,"area_m2":count*dx*dy,
                     "centroid_index_yx":[sy/count,sx/count],"touches_interior_boundary":bool(edge)})
    return sorted(rows,key=lambda a:(-a["cells"],a["centroid_index_yx"]))

def occupancy(mask,dx,dy):
    """Nonoverlapping boxes; partial edge boxes retained and flagged."""
    rows=[]
    side=1
    ny,nx=mask.shape
    while side<=min(ny,nx):
        occupied=0
        for y in range(0,ny,side):
            for x in range(0,nx,side):
                occupied+=bool(mask[y:y+side,x:x+side].any())
        rows.append({"box_side_cells":side,"box_width_m":side*dx,"box_height_m":side*dy,
                     "occupied":occupied,"partial_edge_boxes":bool(nx%side or ny%side)})
        side*=2
    return rows

def partition(mass,dx,dy):
    """Renyi entropy at finite dyadic resolutions, not a dimension estimator."""
    if not dyadic_square(mass.shape) or not math.isclose(dx,dy,rel_tol=1e-8,abs_tol=0):
        return {"status":"UNAVAILABLE","reason":"square dyadic grid with isotropic spacing required"}
    total=float(mass.sum())
    if total==0:
        return {"status":"UNAVAILABLE","reason":"zero vorticity magnitude mass"}
    n=mass.shape[0]; rows=[]; side=1
    while side<=n:
        p=mass.reshape(n//side,side,n//side,side).sum(axis=(1,3)).ravel()/total
        p=p[p>0]
        h={str(q):float(np.log(np.sum(p**q))/(1-q)) for q in (0,2,3)}
        h["1"]=float(-np.sum(p*np.log(p)))
        rows.append({"box_side_cells":side,"box_side_m":side*dx,"occupied":int(p.size),
                     "log_inverse_relative_scale":math.log(n/side),"renyi_entropy":h})
        side*=2
    return {"status":"DESCRIPTIVE","mass_definition":"absolute planar vorticity",
            "scales":rows,"generalized_dimensions":None}

def intermittency(u,v,dx,dy):
    """Absolute increment moments and flatness, no isotropy or scaling fit."""
    rows=[]
    for name,axis,spacing in (("x",1,dx),("y",0,dy)):
        for lag in range(1,min(16,u.shape[axis]-1)+1):
            if axis==1: long=u[:,lag:]-u[:,:-lag]; trans=v[:,lag:]-v[:,:-lag]
            else: long=v[lag:,:]-v[:-lag,:]; trans=u[lag:,:]-u[:-lag,:]
            for component,a in (("longitudinal",long),("transverse",trans)):
                a=abs(a)
                moments={str(q):float(np.mean(a**q)) for q in (1,2,3,4)}
                # Compute dimensionless flatness after normalization to avoid tiny-value division.
                peak=float(a.max())
                if peak:
                    normalized=a/peak
                    flatness=float(np.mean(normalized**4)/np.mean(normalized**2)**2)
                else:flatness=None
                rows.append({"direction":name,"component":component,"lag_cells":lag,
                             "separation_m":lag*spacing,"pairs":int(a.size),
                             "absolute_moments_si":moments,"flatness":flatness})
    return rows

def geometry_frame(frame,dx,dy):
    t,u,v,su,sv=frame
    ux=(u[1:-1,2:]-u[1:-1,:-2])/(2*dx)
    uy=(u[2:,1:-1]-u[:-2,1:-1])/(2*dy)
    vx=(v[1:-1,2:]-v[1:-1,:-2])/(2*dx)
    vy=(v[2:,1:-1]-v[:-2,1:-1])/(2*dy)
    omega=vx-uy
    # Imaginary eigenvalue magnitude of the planar velocity gradient.
    swirl=np.sqrt(np.maximum(0,-((ux-vy)/2)**2-uy*vx))
    peak=float(swirl.max())
    thresholds=[]
    for fraction in (.25,.5,.75):
        level=fraction*peak
        mask=swirl>level
        thresholds.append({"fraction_of_peak":fraction,"threshold_s_inv":level,
                           "occupied_cells":int(mask.sum()),"components":components(mask,dx,dy),
                           "box_occupancy":occupancy(mask,dx,dy)})
    return {"time_s":t,"haar_velocity_energy":haar_energy(u,v),
            "planar_swirl_strength_max_s_inv":peak,
            "swirl_excursions":thresholds,"interior_shape":list(omega.shape),
            "vorticity_partition":partition(abs(omega),dx,dy),
            "increment_intermittency":intermittency(u,v,dx,dy),
            "vorticity_declared_uncertainty_upper_s_inv":sv/dx+su/dy,
            "swirl_uncertainty":None}

def analyze(data):
    with np.errstate(over="raise",divide="raise",invalid="raise"):
        x,y,dx,dy,frames=validate(data)
        results=[geometry_frame(f,dx,dy) for f in frames]
    report={"schema_version":1,"source_id":data["source_id"],"data_kind":data["data_kind"],
            "method":data["method"],"grid":{"nx":len(x),"ny":len(y),"dx_m":dx,"dy_m":dy},
            "frames":results,"claim_state":"UNVERIFIED","empirical_validation":False,
            "independent_reproduction":False,"fractal_dimension":None,"spectral_flux":None,
            "software_checks_passed":all(r["haar_velocity_energy"].get("closure_passed",True) for r in results),
            "environment":{"python":platform.python_version(),"numpy":np.__version__,"package":__version__},
            "limitations":["finite planar two-component data; not three-dimensional vortex identification",
                           "swirl excursions use relative thresholds, not statistical detection or coherent trajectories",
                           "box counts and Renyi entropies do not establish fractal or multifractal scaling",
                           "Haar bands describe energy distribution, not interscale energy transfer",
                           "no noise correction, swirl uncertainty propagation or sampling convergence established"]}
    json_bytes(report)
    return report

def bundle(data):
    report=analyze(data)
    raw=json_bytes(data)
    if len(raw)>MAX_BYTES:raise ValueError("canonical measurement exceeds replay limit")
    page=('<!doctype html><html lang="en"><meta charset="utf-8"><title>Fluid geometry</title>'
          '<h1>Finite-scale fluid geometry</h1><p>Descriptive only. Empirical validation outstanding.</p>'
          '<pre style="white-space:pre-wrap">'+html.escape(json_bytes(report).decode())+'</pre></html>').encode()
    files={"measurements.json":raw,"report.json":json_bytes(report),"review.html":page}
    files["manifest.json"]=json_bytes({"sha256":{k:digest(v) for k,v in files.items()},
                                     "scope":"replay consistency, not source authenticity"})
    return files,report

def write(data,path):
    files,report=bundle(data)
    path=Path(path);path.mkdir(exist_ok=False)
    for name,content in files.items():(path/name).write_bytes(content)
    return report

def verify(path):
    path=Path(path);names={"measurements.json","report.json","review.html","manifest.json"}
    if {p.name for p in path.iterdir()}!=names or any((path/n).is_symlink() or not (path/n).is_file() for n in names):
        return False
    expected,_=bundle(load(path/"measurements.json"))
    return all((path/n).stat().st_size==len(b) and (path/n).read_bytes()==b for n,b in expected.items())

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    run=sub.add_parser("analyze");run.add_argument("input");run.add_argument("--output",required=True)
    check=sub.add_parser("verify");check.add_argument("bundle")
    a=p.parse_args(argv)
    try:
        if a.command=="analyze":
            report=write(load(a.input),a.output)
            print(json.dumps({"software_checks_passed":report["software_checks_passed"],"empirical_validation":False}))
            return 0 if report["software_checks_passed"] else 1
        ok=verify(a.bundle);print(json.dumps({"replay_matches":ok,"empirical_validation":False}))
        return 0 if ok else 2
    except (ValueError,OSError,TypeError,ArithmeticError,RecursionError) as e:
        print(str(e),file=sys.stderr);return 2

if __name__=="__main__":
    raise SystemExit(main())
