"""Bounded regularized vortex filaments in unbounded dimensionless space."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
from .cli import digest, json_bytes, load_config
from .rheology import number

def validate(c):
    if type(c) is not dict or set(c)!={"initial_geometry","nodes","core_radius","circulation","dt","steps","sample_every"}:
        raise ValueError("invalid filament configuration")
    if c["initial_geometry"] not in ("ring","hopf_link","unlinked_rings"):
        raise ValueError("unsupported filament geometry")
    if type(c["nodes"]) is not int or c["nodes"] not in (32,64,128):
        raise ValueError("expected 32, 64 or 128 nodes per loop")
    number(c["core_radius"],"core_radius",.08,.3)
    number(c["circulation"],"circulation",.1,2)
    number(c["dt"],"dt",.0005,.01)
    for k in ("steps","sample_every"):
        if type(c[k]) is not int or not 1<=c[k]<=100:
            raise ValueError("invalid "+k)
    if c["steps"]%c["sample_every"] or c["steps"]//c["sample_every"]>25 or c["dt"]*c["steps"]>.2:
        raise ValueError("bounded duration and sample interval required")
    return dict(c)

def initial(name,n):
    t=2*np.pi*np.arange(n)/n
    a=np.column_stack((np.cos(t),np.sin(t),np.zeros(n)))
    if name=="ring":return a[None,:,:]
    if name=="hopf_link":
        b=np.column_stack((1+np.cos(t),np.zeros(n),np.sin(t)))
    elif name=="unlinked_rings":
        b=a+np.array([3,0,0])
    else:raise ValueError("unknown geometry")
    return np.stack((a,b))

def segments(x):
    nxt=np.roll(x,-1,axis=1)
    return (x+nxt)/2,nxt-x

def velocity(x,core,gamma):
    mid,edge=segments(x)
    r=x.reshape(-1,1,3)-mid.reshape(1,-1,3)
    numerator=np.cross(edge.reshape(1,-1,3),r)
    denom=(np.sum(r*r,axis=-1)+core*core)**1.5
    return (gamma/(4*np.pi)*np.sum(numerator/denom[:,:,None],axis=1)).reshape(x.shape)

def clearance(x):
    # Conservative lower bound on separation of non-neighbor segments
    # from midpoint distances and segment half-lengths. Adjacent segments
    # share endpoints and are deliberately excluded from this diagnostic.
    m,e=segments(x)
    loops,n,_=x.shape
    length=np.linalg.norm(e,axis=-1)
    flat=m.reshape(-1,3);l=length.ravel()
    dist=np.linalg.norm(flat[:,None,:]-flat[None,:,:],axis=-1)-(l[:,None]+l[None,:])/2
    ids=np.arange(loops*n)
    same=ids[:,None]//n==ids[None,:]//n
    delta=abs(ids[:,None]%n-ids[None,:]%n)
    exclude=same&((delta<=1)|(delta==n-1))
    return float(dist[~exclude].min()),float(length.min()),float(length.max())

def guard(x,dt,core,gamma):
    gap,lo,hi=clearance(x)
    if not np.isfinite(x).all() or gap<=1e-4 or lo<.015 or hi/lo>4:
        raise ArithmeticError("filament geometry guard exceeded")
    v=velocity(x,core,gamma)
    if dt*float(np.linalg.norm(v,axis=-1).max())>min(lo,core)*.2:
        raise ArithmeticError("filament displacement guard exceeded")
    return v

def step(x,dt,core,gamma):
    a=guard(x,dt,core,gamma)
    b=guard(x+dt*a/2,dt,core,gamma)
    c=guard(x+dt*b/2,dt,core,gamma)
    d=guard(x+dt*c,dt,core,gamma)
    out=x+dt*(a+2*b+2*c+d)/6
    guard(out,dt,core,gamma)
    return out

def subdivide(x):
    out=np.empty((len(x),2*x.shape[1],3))
    out[:,::2]=x
    out[:,1::2]=(x+np.roll(x,-1,axis=1))/2
    return out

def gauss(a,b,self_pair=False):
    """Midpoint Gauss quadrature of polygonal curves, unregularized."""
    p=(a+np.roll(a,-1,axis=0))/2
    q=(b+np.roll(b,-1,axis=0))/2
    da=np.roll(a,-1,axis=0)-a
    db=np.roll(b,-1,axis=0)-b
    r=p[:,None,:]-q[None,:,:]
    denom=np.linalg.norm(r,axis=-1)**3
    if self_pair:
        np.fill_diagonal(denom,np.inf)
    if np.any(denom==0):raise ArithmeticError("coincident quadrature midpoints")
    return float(np.sum(np.sum(np.cross(da[:,None,:],db[None,:,:])*r,axis=-1)/denom)/(4*np.pi))

def diagnostics(x,time,gamma):
    fine=subdivide(x)
    writhe=[]
    for a,b in zip(x,fine):
        coarse=gauss(a,a,True);refined=gauss(b,b,True)
        writhe.append({"estimate":refined,"coarse_estimate":coarse,"quadrature_change":abs(refined-coarse)})
    links=[]
    for i in range(len(x)):
        for j in range(i+1,len(x)):
            coarse=gauss(x[i],x[j]);refined=gauss(fine[i],fine[j])
            nearest=round(refined)
            links.append({"loops":[i,j],"estimate":refined,"coarse_estimate":coarse,
                          "quadrature_change":abs(refined-coarse),"nearest_integer":nearest,
                          "integer_residual":abs(refined-nearest)})
    mid,edge=segments(x)
    impulse=gamma/2*np.sum(np.cross(mid,edge),axis=(0,1))
    gap,lo,hi=clearance(x)
    return {"time":time,"lengths":np.linalg.norm(edge,axis=-1).sum(axis=1).tolist(),
            "centroids":x.mean(axis=1).tolist(),"writhe":writhe,"links":links,
            "centerline_helicity_proxy":float(gamma**2*(sum(w["estimate"] for w in writhe)+2*sum(l["estimate"] for l in links))),
            "impulse_proxy":impulse.tolist(),"nonadjacent_segment_clearance_lower_bound":gap,
            "minimum_segment_length":lo,"maximum_segment_length":hi,
            "filaments":x.tolist()}

def evolve(config):
    c=validate(config)
    x=initial(c["initial_geometry"],c["nodes"])
    gamma,core,dt=(c[k] for k in ("circulation","core_radius","dt"))
    guard(x,dt,core,gamma)
    rows=[diagnostics(x,0.,gamma)]
    for i in range(1,c["steps"]+1):
        x=step(x,dt,core,gamma)
        if i%c["sample_every"]==0:rows.append(diagnostics(x,i*dt,gamma))
    expected=-1 if c["initial_geometry"]=="hopf_link" else 0
    checks={"positive_sampled_clearance":all(r["nonadjacent_segment_clearance_lower_bound"]>0 for r in rows),
            "link_estimates":all(abs(l["estimate"]-expected)<.03 and l["quadrature_change"]<.05 for r in rows for l in r["links"]),
            "finite_writhe":all(np.isfinite(w["estimate"]) for r in rows for w in r["writhe"])}
    if c["initial_geometry"]=="ring":
        initial_nodes=np.asarray(rows[0]["filaments"])[0]
        final_nodes=np.asarray(rows[-1]["filaments"])[0]
        displacement=final_nodes-initial_nodes
        checks["ring_translation"]=bool(np.max(abs(displacement[:,:2]))<1e-9 and np.ptp(displacement[:,2])<1e-9 and displacement[:,2].mean()>0)
        checks["planar_writhe"]=all(abs(r["writhe"][0]["estimate"])<1e-9 for r in rows)
    checks={k:bool(v) for k,v in checks.items()}
    report={"schema_version":1,"units":"dimensionless","config":c,"snapshots":rows,
            "checks":checks,"software_checks_passed":all(checks.values()),
            "claim_state":"UNVERIFIED","empirical_validation":False,"independent_reproduction":False,
            "limitations":["Unbounded-space regularized midpoint Biot–Savart model with fixed circulation and core parameter",
                           "Polygonal loops with fixed nodes, no reconnection, remeshing, walls or coupled Eulerian solver",
                           "Link and writhe use unregularized midpoint Gauss estimates at two polygon subdivision levels",
                           "Positive sampled nonadjacent clearance is not a proof of continuous-time embeddedness",
                           "Writhe is geometric, not a knot invariant; centerline helicity proxy omits core twist",
                           "No quantum circulation calibration or empirical validation"]}
    json_bytes(report)
    return report

def bundle(c):
    r=evolve(c)
    files={"config.json":json_bytes(c),"report.json":json_bytes(r)}
    files["manifest.json"]=json_bytes({"sha256":{k:digest(v) for k,v in files.items()},"scope":"local replay consistency, not authenticity"})
    return files,r

def write(c,path):
    files,r=bundle(c)
    path=Path(path);path.mkdir(exist_ok=False)
    for k,v in files.items():(path/k).write_bytes(v)
    return r

def verify(path):
    path=Path(path)
    names={"config.json","report.json","manifest.json"}
    if {p.name for p in path.iterdir()}!=names or any((path/k).is_symlink() or not (path/k).is_file() for k in names):
        return False
    files,_=bundle(load_config(path/"config.json"))
    return all((path/k).stat().st_size==len(v) and (path/k).read_bytes()==v for k,v in files.items())

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    run=sub.add_parser("run");run.add_argument("config");run.add_argument("--output",required=True)
    check=sub.add_parser("verify");check.add_argument("bundle")
    a=p.parse_args(argv)
    try:
        if a.command=="verify":
            ok=verify(a.bundle)
            print(json.dumps({"replay_matches":ok,"empirical_validation":False}))
            return 0 if ok else 2
        r=write(load_config(a.config),a.output)
        print(json.dumps({"software_checks_passed":r["software_checks_passed"],"empirical_validation":False}))
        return 0 if r["software_checks_passed"] else 1
    except (ValueError,OSError,TypeError,ArithmeticError,RecursionError) as exc:
        print(str(exc),file=sys.stderr);return 2

if __name__=="__main__":
    raise SystemExit(main())
