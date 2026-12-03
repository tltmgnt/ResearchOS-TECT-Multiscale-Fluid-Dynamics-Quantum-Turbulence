"""Dimensionless periodic two-dimensional reference models and diagnostics."""
import math
import numpy as np

def validate(config):
    if not isinstance(config, dict) or set(config) != {"schema_version", "model", "grid", "viscosity", "time"}:
        raise ValueError("unexpected configuration fields")
    if type(config["schema_version"]) is not int or config["schema_version"] != 1:
        raise ValueError("unsupported schema")
    if config["model"] not in ("taylor_green", "kinematic_multiscale"):
        raise ValueError("unknown model")
    n = config["grid"]
    if type(n) is not int or n not in (32, 64, 128, 256):
        raise ValueError("grid must be 32, 64, 128 or 256")
    for key, lo, hi in (("viscosity", .001, 1.), ("time", 0., 10.)):
        val = config[key]
        if type(val) not in (int, float) or not lo <= val <= hi:
            raise ValueError(f"{key} outside reference range")
    if config["model"] == "kinematic_multiscale" and config["time"] != 0:
        raise ValueError("kinematic field is a snapshot, not a time solver")
    return dict(config)

def velocity(config):
    c = validate(config)
    n = c["grid"]
    x = np.arange(n) * (2 * np.pi / n)
    X, Y = np.meshgrid(x, x, indexing="ij")
    if c["model"] == "taylor_green":
        a = math.exp(-2 * c["viscosity"] * c["time"])
        return a * np.sin(X) * np.cos(Y), -a * np.cos(X) * np.sin(Y)
    # Prescribed divergence-free streamfunction modes, not a dynamic cascade.
    u, v = np.zeros_like(X), np.zeros_like(Y)
    for k in (1, 2, 4, 8):
        a = .25 / k**(4/3)
        u += a*k*np.sin(k*X)*np.cos(k*Y)
        v -= a*k*np.cos(k*X)*np.sin(k*Y)
    return u, v

def diagnostics(u, v, nu):
    if u.ndim != 2 or u.shape != v.shape or u.shape[0] != u.shape[1]:
        raise ValueError("expected square matched velocity grids")
    n = u.shape[0]
    k = np.fft.fftfreq(n, d=1/n)
    kx, ky = np.meshgrid(k, k, indexing="ij")
    U, V = np.fft.fft2(u)/n**2, np.fft.fft2(v)/n**2
    modal = .5*(abs(U)**2+abs(V)**2)
    div = 1j*(kx*U+ky*V)
    curl = 1j*(kx*V-ky*U)
    omega = np.fft.ifft2(curl*n**2).real
    energy = float(.5*np.mean(u*u+v*v))
    enstrophy = float(.5*np.mean(omega*omega))
    spectral = float(modal.sum())
    diss = float(2*nu*np.sum((kx*kx+ky*ky)*modal))
    shells = np.floor(np.hypot(kx,ky)+.5).astype(int)
    spectrum = np.bincount(shells.ravel(), weights=modal.ravel())
    # Descriptive occupied boxes of a vorticity excursion, not a fractal proof.
    threshold = .5*float(np.max(abs(omega)))
    mask = abs(omega)>threshold
    boxes = []
    for side in (1, 2, 4, 8, 16):
        occupied = mask.reshape(n//side,side,n//side,side).any(axis=(1,3))
        boxes.append({"box_side_cells":side,"occupied":int(occupied.sum())})
    return {"energy":energy, "spectral_energy":spectral,
            "parseval_error":abs(energy-spectral),
            "divergence_rms":float(np.sqrt(np.sum(abs(div)**2))),
            "enstrophy":enstrophy, "viscous_dissipation_functional":diss,
            "spectrum":[{"k":i,"energy":float(e)} for i,e in enumerate(spectrum)],
            "vorticity_threshold":threshold,"occupied_boxes":boxes,
            "spectral_flux":None,"fractal_dimension":None}

def rheology_reference():
    # Dimensionless Newtonian and Carreau constitutive illustrations.
    rates = [0., .1, 1., 10.]
    return [{"shear_rate":s,"newtonian_viscosity":1.,
             "carreau_viscosity":.1+.9*(1+s*s)**(-.3)} for s in rates]

def phase_winding(samples):
    phase = np.asarray(samples,dtype=float)
    if phase.ndim != 1 or phase.size < 4 or not np.isfinite(phase).all():
        raise ValueError("invalid closed-loop phase samples")
    z = np.exp(1j*phase)
    increments = np.angle(np.roll(z,-1)*np.conj(z))
    if np.any(np.abs(increments) >= np.pi-1e-9):
        raise ValueError("ambiguous phase sampling")
    winding = float(increments.sum()/(2*np.pi))
    if abs(winding-round(winding))>1e-9:
        raise ValueError("unresolved winding")
    return int(round(winding))

def quantum_reference():
    # Prescribed phase loops. No dynamical quantum fluid or material model.
    theta = np.arange(64)*2*np.pi/64
    return [{"prescribed_winding":n,"measured_winding":phase_winding(n*theta)}
            for n in (-1,0,1,2)]

def fractal_reference():
    # A finite Sierpinski carpet fixture, separate from fluid fields.
    mask = np.ones((1,1),dtype=bool)
    template = np.ones((3,3),dtype=bool)
    template[1,1] = False
    for _ in range(4):
        mask = np.kron(mask,template)
    counts = []
    for side in (1,3,9,27,81):
        n=81//side
        count=int(mask.reshape(n,side,n,side).any(axis=(1,3)).sum())
        counts.append({"box_side_cells":side,"occupied":count})
    return {"counts":counts,"reference_dimension":math.log(8)/math.log(3),
            "scope":"finite synthetic carpet; not a measured fluid dimension"}

def analyze(config):
    c = validate(config)
    u,v = velocity(c)
    d = diagnostics(u,v,c["viscosity"])
    checks = {"parseval":d["parseval_error"]<1e-12,
              "solenoidal":d["divergence_rms"]<1e-10,
              "nonnegative_energy":d["energy"]>=0,
              "spectrum_closure":abs(sum(r["energy"] for r in d["spectrum"])-d["energy"])<1e-12}
    if c["model"] == "taylor_green":
        expected = .25*math.exp(-4*c["viscosity"]*c["time"])
        checks["analytic_energy"] = abs(d["energy"]-expected)<1e-12
        checks["analytic_dissipation"] = abs(d["viscous_dissipation_functional"]-4*c["viscosity"]*expected)<1e-12
    q = quantum_reference()
    f = fractal_reference()
    checks["phase_fixture"] = all(r["prescribed_winding"]==r["measured_winding"] for r in q)
    checks["fractal_fixture"] = [r["occupied"] for r in f["counts"]]==[4096,512,64,8,1]
    return {"schema_version":1,"config":c,"diagnostics":d,"rheology":rheology_reference(),
            "phase_reference":q,"fractal_reference":f,"checks":checks,
            "software_checks_passed":all(checks.values()),
            "evidence":{"kind":"synthetic_reference","claim_state":"UNVERIFIED",
                        "independent_reproduction":False,"empirical_validation":False,
                        "tect_runtime_connected":False},
            "limitations":["dimensionless periodic two-dimensional fields",
                           "kinematic snapshot does not demonstrate energy transfer or turbulence",
                           "phase winding is not a superfluid simulation",
                           "no finite-amplitude compressibility, multiphase or reactive physics",
                           "no experimental or equipment prediction"]}
