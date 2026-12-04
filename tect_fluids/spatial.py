"""Bounded periodic 3D reference fields and voxel topology, not a CFD solver."""
import argparse
from collections import deque
import itertools
import json
from pathlib import Path
import platform
import sys
import numpy as np
from .cli import json_bytes, digest, load_config

def topology(mask):
    """Periodic six-neighbor components and closed cubical-complex Euler count.

    Face components and the Euler complex have different adjacency at corners.
    """
    n = mask.shape[0]
    pending = set(map(tuple, np.argwhere(mask).tolist()))
    sizes = []
    while pending:
        q = deque([pending.pop()])
        count = 0
        while q:
            p = q.popleft()
            count += 1
            for axis in range(3):
                for sign in (-1, 1):
                    v = list(p)
                    v[axis] = (v[axis] + sign) % n
                    v = tuple(v)
                    if v in pending:
                        pending.remove(v)
                        q.append(v)
        sizes.append(count)
    def cells(axes):
        present = np.zeros_like(mask)
        for shifts in itertools.product((0, 1), repeat=len(axes)):
            present |= np.roll(mask, shifts, axis=axes) if axes else mask
        return int(present.sum())
    vertices = cells((0, 1, 2))
    edges = sum(cells(tuple(a for a in range(3) if a != k)) for k in range(3))
    faces = sum(cells((k,)) for k in range(3))
    cubes = int(mask.sum())
    boxes = []
    for s in (1, 2, 4, 8, 16, 32, 64):
        if s > n:
            break
        m = n // s
        boxes.append({"side_cells": s, "occupied_boxes":
                      int(mask.reshape(m,s,m,s,m,s).any(axis=(1,3,5)).sum())})
    return {"occupied_voxels": cubes, "face_components": len(sizes),
            "largest_component_voxels": max(sizes, default=0),
            "euler_characteristic": vertices-edges+faces-cubes,
            "cubical_cells": {"vertices": vertices, "edges": edges,
                              "faces": faces, "cubes": cubes},
            "box_occupancy": boxes}

def analyze(config, *, include_field=False):
    if type(config) is not dict or set(config) != {"model","grid","amplitude","viscosity","time"}:
        raise ValueError("expected model, grid, amplitude, viscosity and time")
    model, n = config["model"], config["grid"]
    if model not in ("abc_decay","taylor_green_snapshot","multiscale_snapshot") or type(n) is not int or n not in (16,32,64):
        raise ValueError("unsupported model or grid")
    for key, lo, hi in (("amplitude",0.01,10),("viscosity",0,1),("time",0,5)):
        val = config[key]
        if type(val) not in (int,float) or not lo <= val <= hi:
            raise ValueError("invalid "+key)
    a, nu, t = (float(config[k]) for k in ("amplitude","viscosity","time"))
    if model != "abc_decay" and t != 0:
        raise ValueError("snapshot models require time=0")
    x,y,z = np.meshgrid(*([2*np.pi*np.arange(n)/n]*3), indexing="ij")
    def abc(k, amp):
        return amp*np.array([np.sin(k*z)+np.cos(k*y),
                             np.sin(k*x)+np.cos(k*z),
                             np.sin(k*y)+np.cos(k*x)])
    if model == "abc_decay":
        b = a*np.exp(-nu*t)
        u = abc(1,b)
        exact_e, exact_z, exact_h = 1.5*b*b, 1.5*b*b, 3*b*b
    elif model == "taylor_green_snapshot":
        u = a*np.array([np.sin(x)*np.cos(y)*np.cos(z),
                       -np.cos(x)*np.sin(y)*np.cos(z),np.zeros_like(x)])
        exact_e, exact_z, exact_h = a*a/8, 3*a*a/8, 0.
    else:
        u = abc(1,a)+abc(3,a/3)
        exact_e, exact_z, exact_h = 1.5*a*a*(1+1/9), 3*a*a, 4*a*a
    axes = (1,2,3)
    coeff = np.fft.fftn(u,axes=axes)/(n**3)
    k = np.meshgrid(*([np.fft.fftfreq(n)*n]*3),indexing="ij",sparse=True)
    grad = np.array([[np.fft.ifftn(1j*k[j]*coeff[i]).real*n**3
                       for j in range(3)] for i in range(3)])
    div = sum(grad[i,i] for i in range(3))
    w = np.array([grad[2,1]-grad[1,2], grad[0,2]-grad[2,0], grad[1,0]-grad[0,1]])
    energy = float(np.mean(np.sum(u*u,axis=0))/2)
    enstrophy = float(np.mean(np.sum(w*w,axis=0))/2)
    helicity = float(np.mean(np.sum(u*w,axis=0)))
    q = -0.5*np.einsum("ijxyz,jixyz->xyz",grad,grad)
    stretching = float(np.mean(np.einsum("ixyz,ijxyz,jxyz->xyz",w,grad,w)))
    mode_energy = np.sum(np.abs(coeff)**2,axis=0)/2
    shell = np.rint(np.sqrt(sum(v*v for v in k))).astype(int)
    bands = np.bincount(shell.ravel(),weights=mode_energy.ravel())
    spectrum = [{"k":i,"energy":float(v)} for i,v in enumerate(bands)]
    peak = float(np.max(q))
    excursions = []
    for fraction in (0.25,0.5,0.75):
        mask = q > fraction*peak if peak > 0 else np.zeros_like(q,dtype=bool)
        excursions.append({"fraction_of_peak":fraction,**topology(mask)})
    checks = {"divergence":float(np.max(np.abs(div))) <= 1e-9*a,
              "energy_reference":bool(np.isclose(energy,exact_e,rtol=1e-10,atol=1e-12)),
              "enstrophy_reference":bool(np.isclose(enstrophy,exact_z,rtol=1e-10,atol=1e-12)),
              "helicity_reference":bool(np.isclose(helicity,exact_h,rtol=1e-10,atol=1e-12)),
              "parseval":bool(np.isclose(bands.sum(),energy,rtol=1e-10,atol=1e-12)),
              "spectral_enstrophy":bool(np.isclose(np.sum(sum(v*v for v in k)*mode_energy),enstrophy,rtol=1e-10,atol=1e-12))}
    if model == "abc_decay":
        checks["beltrami"] = bool(np.max(np.abs(w-u)) <= 1e-9*a)
    report={"schema_version":1,"model":model,"grid":n,"units":"dimensionless",
            "diagnostics":{"energy":energy,"enstrophy":enstrophy,"helicity":helicity,
                           "viscous_dissipation":2*nu*enstrophy,
                           "divergence_max":float(np.max(np.abs(div))),
                           "mean_vortex_stretching":stretching,"q_max":peak,
                           "spectrum":spectrum,"q_excursions":excursions},
            "analytic_reference":{"energy":float(exact_e),"enstrophy":float(exact_z),"helicity":float(exact_h)},
            "checks":checks,"software_checks_passed":all(checks.values()),
            "claim_state":"UNVERIFIED","empirical_validation":False,
            "limitations":["Periodic synthetic reference only; ABC decay is analytic, other models are static snapshots",
                           "Q excursion voxels are not tracked material vortex lines or knot/link invariants",
                           "Cubical Euler count includes corner contacts; face components do not",
                           "Finite grid box occupancy is not a fractal dimension; shell energy is not flux",
                           "No general 3D Navier-Stokes solver, turbulence cascade or experimental validation"]}

    if include_field:
        stride=n//16
        sample=(slice(None,None,stride),)*3
        report["field_preview"]={"shape":[16,16,16],"axis_order":"xyz","stride":stride,
                                 "coordinates":(2*np.pi*np.arange(0,n,stride)/n).tolist(),
                                 "speed":np.linalg.norm(u,axis=0)[sample].ravel().tolist(),
                                 "vorticity":np.linalg.norm(w,axis=0)[sample].ravel().tolist(),
                                 "q":q[sample].ravel().tolist(),
                                 "scope":"subsampled periodic grid; not a resolved isosurface"}
    return report

def bundle(config):
    r = analyze(config)
    r["environment"] = {"python":platform.python_version(),"numpy":np.__version__}
    files = {"config.json":json_bytes(config),"report.json":json_bytes(r)}
    files["manifest.json"] = json_bytes({"sha256":{k:digest(v) for k,v in files.items()},
                                         "scope":"local replay consistency, not authenticity"})
    return files,r

def write(config,path):
    files,r = bundle(config)
    path = Path(path)
    path.mkdir(exist_ok=False)
    for name,data in files.items():
        (path/name).write_bytes(data)
    return r

def verify(path):
    path = Path(path)
    names = {"config.json","report.json","manifest.json"}
    if {p.name for p in path.iterdir()} != names or any((path/n).is_symlink() or not (path/n).is_file() for n in names):
        return False
    files,_ = bundle(load_config(path/"config.json"))
    return all((path/n).stat().st_size == len(b) and (path/n).read_bytes() == b for n,b in files.items())

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command",required=True)
    run = sub.add_parser("run")
    run.add_argument("config")
    run.add_argument("--output",required=True)
    check = sub.add_parser("verify")
    check.add_argument("bundle")
    args = p.parse_args(argv)
    try:
        if args.command == "run":
            r = write(load_config(args.config),args.output)
            print(json.dumps({"software_checks_passed":r["software_checks_passed"],"empirical_validation":False}))
            return 0 if r["software_checks_passed"] else 1
        ok = verify(args.bundle)
        print(json.dumps({"replay_matches":ok,"empirical_validation":False}))
        return 0 if ok else 2
    except (ValueError,OSError,TypeError,ArithmeticError,RecursionError) as exc:
        print(str(exc),file=sys.stderr)
        return 2

if __name__ == "__main__":
    raise SystemExit(main())
