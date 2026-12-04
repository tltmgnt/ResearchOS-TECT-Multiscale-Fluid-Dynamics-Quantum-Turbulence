"""Periodic prescribed shear: exact Oldroyd-B conformation and Carreau response."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
from .cli import digest, json_bytes, load_config
from .rheology import number

def validate(c):
    if type(c) is not dict or set(c)!={"grid","modes","segments","relaxation_time","polymer_viscosity","solvent_viscosity","carreau"}:
        raise ValueError("invalid spatial rheology contract")
    if type(c["grid"]) is not int or c["grid"] not in (32,64,128):
        raise ValueError("unsupported grid")
    modes=c["modes"]
    if type(modes) is not list or not 1<=len(modes)<=4:
        raise ValueError("expected 1–4 modes")
    seen=set()
    parsed=[]
    for m in modes:
        if type(m) is not dict or set(m)!={"k","amplitude"} or type(m["k"]) is not int or not 1<=m["k"]<=4 or m["k"] in seen:
            raise ValueError("invalid or duplicate wavenumber")
        seen.add(m["k"])
        parsed.append((m["k"],number(m["amplitude"],"amplitude",-1,1)))
    if sum(k*abs(a) for k,a in parsed)>2:
        raise ValueError("shear gradient bound exceeded")
    seg=c["segments"]
    if type(seg) is not list or not 1<=len(seg)<=8:
        raise ValueError("expected 1–8 segments")
    segments=[]
    for s in seg:
        if type(s) is not dict or set(s)!={"duration","scale"}:
            raise ValueError("invalid segment")
        segments.append((number(s["duration"],"duration",0.05,2),number(s["scale"],"scale",-1,1)))
    L=number(c["relaxation_time"],"relaxation_time",0.25,4)
    ep=number(c["polymer_viscosity"],"polymer_viscosity",0.01,4)
    es=number(c["solvent_viscosity"],"solvent_viscosity",0,4)
    a=c["carreau"]
    if type(a) is not dict or set(a)!={"eta_zero","eta_infinity","time_scale","index"}:
        raise ValueError("invalid Carreau parameters")
    z=number(a["eta_zero"],"eta_zero",0.01,4)
    inf=number(a["eta_infinity"],"eta_infinity",0.001,z)
    tc=number(a["time_scale"],"time_scale",0.1,4)
    p=number(a["index"],"index",0.2,1.8)
    return parsed,segments,L,ep,es,z,inf,tc,p

def advance(a,b,g,L,t):
    # a=Cxy, b=Cxx-1; Cyy=Czz=1. Material advection vanishes.
    e=np.exp(-t/L)
    d=-np.expm1(-t/L)
    return a*e+L*g*d, b*e+2*g*(L*L*g*d+(a-L*g)*t*e)

def state(a,b,g,L,G,es):
    det=1+b-a*a
    if np.any(det<=0):
        raise ValueError("non-positive conformation determinant")
    free=G/2*(b-np.log(det))
    loss=G/(2*L)*(2+b+(2+b)/det-4)
    work=G*a*g
    solvent=es*g*g
    ad=g-a/L
    bd=2*g*a-b/L
    rate=G/2*(bd-(bd-2*a*ad)/det)
    minimum=2*det/(2+b+np.sqrt(b*b+4*a*a))
    return free,loss,work,solvent,rate,minimum

def integrate(a,b,g,L,G,es,h,n):
    t=np.linspace(0,h,n+1)[:,None]
    aa,bb=advance(a,b,g,L,t)
    free,loss,work,solvent,rate,eig=state(aa,bb,g,L,G,es)
    weights=np.ones(n+1);weights[1:-1:2]=4;weights[2:-1:2]=2
    def simpson(x):
        return h/(3*n)*float(np.dot(weights,np.mean(x,axis=1)))
    # Solvent is constant within a segment, so integrate exactly.
    sw=h*float(np.mean(solvent))
    return {"work":simpson(work)+sw,"dissipation":simpson(loss)+sw,
            "storage_change":float(np.mean(free[-1]-free[0])),
            "min_conformation_eigenvalue":float(np.min(eig)),
            "min_polymer_dissipation":float(np.min(loss)),
            "instantaneous_balance_max":float(np.max(np.abs(rate+loss-work)))}

def analyze(c):
    modes,segments,L,ep,es,z,inf,tc,p=validate(c)
    n=c["grid"]
    y=2*np.pi*np.arange(n)/n
    velocity=sum(a*np.sin(k*y) for k,a in modes)
    gradient=sum(k*a*np.cos(k*y) for k,a in modes)
    G=ep/L
    a=np.zeros(n);b=np.zeros(n)
    rows=[];time=0
    checks={"positive_conformation":True,"nonnegative_dissipation":True,
            "instantaneous_balance":True,"integrated_balance":True,"relaxation":True,
            "positive_viscosity":True,"stress_parseval":True}
    for h,scale in segments:
        g=scale*gradient
        coarse=integrate(a,b,g,L,G,es,h,128)
        fine=integrate(a,b,g,L,G,es,h,256)
        end_a,end_b=advance(a,b,g,L,h)
        eta=inf+(z-inf)*(1+(tc*g)**2)**((p-1)/2)
        stress_xy=G*end_a
        stress_xx=G*end_b
        spectrum=(np.abs(np.fft.fft(stress_xx)/n)**2+2*np.abs(np.fft.fft(stress_xy)/n)**2)
        norm=float(np.mean(stress_xx**2+2*stress_xy**2))
        residual=fine["work"]-fine["dissipation"]-fine["storage_change"]
        scale_energy=max(1,abs(fine["work"]),abs(fine["dissipation"]),abs(fine["storage_change"]))
        checks["positive_conformation"] &= fine["min_conformation_eigenvalue"]>0
        checks["nonnegative_dissipation"] &= fine["min_polymer_dissipation"]>=-1e-10
        checks["instantaneous_balance"] &= fine["instantaneous_balance_max"]<1e-8
        checks["integrated_balance"] &= abs(residual)<1e-6*scale_energy
        checks["positive_viscosity"] &= bool(np.all(eta>0))
        checks["stress_parseval"] &= abs(float(spectrum.sum())-norm)<1e-10*max(1,norm)
        if scale==0:
            checks["relaxation"] &= bool(np.allclose(end_a,a*np.exp(-h/L),rtol=1e-12,atol=1e-12) and np.allclose(end_b,b*np.exp(-h/L),rtol=1e-12,atol=1e-12))
        time+=h
        rows.append({"end_time":time,"scale":scale,**fine,"energy_balance_residual":residual,
                     "coarse_to_fine_balance_change":abs(residual-(coarse["work"]-coarse["dissipation"]-coarse["storage_change"])),
                     "mean_normal_stress_difference":float(np.mean(stress_xx)),
                     "polymer_shear_stress_rms":float(np.sqrt(np.mean(stress_xy**2))),
                     "carreau_viscosity_min":float(eta.min()),"carreau_viscosity_max":float(eta.max()),
                     "carreau_dissipation_mean":float(np.mean(eta*g*g)),
                     "stress_power_spectrum":[{"k":k,"power":float(spectrum[k]+(spectrum[-k] if 0<k<n//2 else 0))} for k in range(n//2+1)],
                     "profile":{"y":y.tolist(),"velocity":(scale*velocity).tolist(),"shear_rate":g.tolist(),
                                "Cxx":(1+end_b).tolist(),"Cxy":end_a.tolist(),"Cyy":np.ones(n).tolist(),
                                "polymer_tau_xx":stress_xx.tolist(),"polymer_tau_xy":stress_xy.tolist(),
                                "total_tau_xy":(stress_xy+es*g).tolist(),"carreau_viscosity":eta.tolist()}})
        a,b=end_a,end_b
    checks={k:bool(v) for k,v in checks.items()}
    r={"schema_version":1,"units":"dimensionless","segments":rows,"checks":checks,
       "software_checks_passed":all(checks.values()),"claim_state":"UNVERIFIED","empirical_validation":False,
       "independent_reproduction":False,
       "limitations":["Prescribed periodic parallel shear; no momentum feedback or general spatial CFD",
                      "Exact conformation evolution on each constant-amplitude segment; numerical Simpson energy integration",
                      "Oldroyd-B and Carreau are separate reference responses, not a coupled constitutive law",
                      "Spatial stress power is not a turbulent energy spectrum or flux",
                      "No calibrated materials, elastic instability or experimental validation"]}
    json_bytes(r)
    return r

def bundle(c):
    r=analyze(c)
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
    except (ValueError,OSError,TypeError,ArithmeticError,RecursionError) as e:
        print(str(e),file=sys.stderr);return 2

if __name__=="__main__":
    raise SystemExit(main())
