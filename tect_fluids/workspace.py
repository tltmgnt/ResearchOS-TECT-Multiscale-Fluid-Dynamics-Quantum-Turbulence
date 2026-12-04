"""Local-only fluid research browser workspace."""
import argparse
import copy
from http.server import BaseHTTPRequestHandler, HTTPServer
from importlib.resources import files
import json
import re
from pathlib import Path
from urllib.parse import urlsplit
from . import models, measurements, geometry, evolution, rheology, quantum, spatial, benchmarks, multifractal, spatial_rheology, two_fluid, navier_stokes3d, filaments, coupled_rheology, thermal_two_fluid, adaptive
from .evidence_view import inspect_bundle
from .visualization import Capture
from .cli import json_bytes, load_config, reject_duplicates, reject_constant, digest

CASES={
    "classical":("Classical vortex","taylor_green.json",models.analyze),
    "multiscale":("Multiscale reference","multiscale.json",models.analyze),
    "measurement":("Planar velocity measurement","planar_velocimetry.json",measurements.analyze_measurements),
    "geometry":("Vortex geometry and wavelets","geometry_rotation.json",geometry.analyze),
    "evolution":("Classical time evolution","evolution_interacting.json",evolution.evolve),
    "rheology":("Non-Newtonian and viscoelastic fluids","rheology_reference.json",rheology.analyze),
    "quantum":("Quantum vortex reference","quantum_vortex_quartet.json",quantum.evolve),
    "plane_wave":("Quantum plane wave","quantum_plane_wave.json",quantum.evolve),
    "spatial":("3D spatial multiscale reference","spatial_multiscale.json",spatial.analyze),
    "benchmark":("Dataset benchmark","benchmark_rotation.json",benchmarks.analyze),
    "multifractal":("Multifractal statistics","multifractal_reference.json",multifractal.analyze),
    "spatial_rheology":("Spatial viscoelastic shear","spatial_rheology_reference.json",spatial_rheology.analyze),
    "two_fluid":("Normal and superfluid reference","two_fluid_reference.json",two_fluid.analyze),
    "navier_stokes3d":("3D Navier–Stokes evolution","navier_stokes3d_reference.json",navier_stokes3d.evolve),
    "filaments":("Vortex filament dynamics","filament_reference.json",filaments.evolve),
    "coupled_rheology":("Momentum-coupled viscoelastic flow","coupled_rheology_reference.json",coupled_rheology.evolve),
    "thermal_two_fluid":("Thermal two-fluid reference","thermal_two_fluid_reference.json",thermal_two_fluid.evolve),
    "adaptive":("Adaptive 3D Fourier evolution","adaptive_reference.json",adaptive.evolve)}

def catalog(root):
    root=Path(root)
    return {key:(measurements.load(root/name) if key in ("measurement","geometry","benchmark","multifractal") else load_config(root/name))
            for key,(_,name,_) in CASES.items()}

def series(label,rows,x,y):
    return {"label":label,"points":[[r[x],r[y]] for r in rows if r.get(y) is not None]}

def charts(key,r):
    if key in ("classical","multiscale"):
        return [{"title":"Shell energy distribution","x":"Wavenumber","y":"Dimensionless energy",
                 "series":[series("Energy",r["diagnostics"]["spectrum"],"k","energy")]}]
    if key=="spatial":
        d=r["diagnostics"]
        return [{"title":"3D shell energy distribution","x":"Wavenumber","y":"Dimensionless energy",
                 "series":[series("Energy",d["spectrum"],"k","energy")]},
                {"title":"Q excursion topology","x":"Fraction of peak","y":"Face components",
                 "series":[series("Components",d["q_excursions"],"fraction_of_peak","face_components")]}]
    if key=="benchmark":
        return [{"title":"Declared reference comparison","x":"Time (s)","y":"Vector error (m/s)",
                 "series":[series("RMSE",r["benchmark"]["frames"],"time_s","vector_rmse_m_s"),
                           series("MAE",r["benchmark"]["frames"],"time_s","vector_mae_m_s")]}]
    if key=="multifractal":
        d=r["cascade"]["dimensions"]
        return [{"title":"Synthetic mass generalized dimensions","x":"Moment order","y":"Dimension",
                 "series":[series("Exact",d,"q","exact_generalized_dimension"),series("Estimated",d,"q","estimated_generalized_dimension")]}]
    if key=="spatial_rheology":
        return [{"title":"Spatial polymer stress history","x":"Dimensionless time","y":"Dimensionless stress",
                 "series":[series("Normal difference",r["segments"],"end_time","mean_normal_stress_difference"),series("Shear RMS",r["segments"],"end_time","polymer_shear_stress_rms")]},
                {"title":"Last segment stress power","x":"Wavenumber","y":"Squared stress",
                 "series":[series("Power",r["segments"][-1]["stress_power_spectrum"],"k","power")]}]
    if key=="adaptive":
        rows=r["snapshots"]
        return [{"title":"Adaptive grid resolution","x":"Dimensionless time","y":"Grid points per axis","series":[series("Grid",rows,"time","grid")]},
                {"title":"Accepted timestep","x":"Dimensionless time","y":"Timestep","series":[series("Step",rows,"time","accepted_dt")]},
                {"title":"Local temporal error estimate and limit","x":"Dimensionless time","y":"Coefficient norm","series":[series("Estimate",rows,"time","estimated_local_error"),series("Limit",rows,"time","local_error_limit")]},
                {"title":"Outer-band enstrophy fraction","x":"Dimensionless time","y":"Fraction","series":[series("Tail",rows,"time","tail_fraction")]},
                {"title":"Adaptive kinetic energy","x":"Dimensionless time","y":"Energy","series":[series("Energy",rows,"time","energy")]}]
    if key=="thermal_two_fluid":
        rows=r["snapshots"]
        return [{"title":"Reduced temperature","x":"Dimensionless time","y":"Temperature","series":[series("T",rows,"time","temperature")]},
                {"title":"Density fractions","x":"Dimensionless time","y":"Fraction","series":[series(label,rows,"time",field) for label,field in (("Normal","normal_fraction"),("Superfluid","superfluid_fraction"))]},
                {"title":"Kinetic and thermal energy","x":"Dimensionless time","y":"Energy relative to thermal baseline","series":[series(label,rows,"time",field) for label,field in (("Kinetic","kinetic_energy"),("Heat","thermal_energy_increase"),("Total","total_energy_relative_thermal_baseline"))]},
                {"title":"Entropy production","x":"Dimensionless time","y":"Entropy increase","series":[series("Entropy",rows,"time","entropy_increase")]}]
    if key=="coupled_rheology":
        rows=r["snapshots"]
        return [{"title":"Kinetic and elastic energies","x":"Dimensionless time","y":"Energy","series":[series(label,rows,"time",field) for label,field in (("Kinetic","kinetic_energy"),("Elastic","elastic_free_energy"),("Total","total_energy"))]},
                {"title":"Energy exchange and dissipation","x":"Dimensionless time","y":"Energy rate","series":[series(label,rows,"time",field) for label,field in (("Elastic exchange","elastic_exchange_rate"),("Solvent loss","solvent_dissipation_rate"),("Polymer loss","polymer_relaxation_rate"))]},
                {"title":"Conformation positivity","x":"Dimensionless time","y":"Minimum eigenvalue","series":[series("Minimum",rows,"time","minimum_conformation_eigenvalue")]}]
    if key=="filaments":
        rows=r["snapshots"]
        return [{"title":"Filament length","x":"Dimensionless time","y":"Length","series":[{"label":"Loop "+str(i+1),"points":[[s["time"],s["lengths"][i]] for s in rows]} for i in range(len(rows[0]["lengths"]))]},
                {"title":"Gauss writhe estimates","x":"Dimensionless time","y":"Writhe","series":[{"label":"Loop "+str(i+1),"points":[[s["time"],s["writhe"][i]["estimate"]] for s in rows]} for i in range(len(rows[0]["writhe"]))]},
                {"title":"Signed Gauss link estimates","x":"Dimensionless time","y":"Link estimate","series":[{"label":"Pair "+str(i+1),"points":[[s["time"],s["links"][i]["estimate"]] for s in rows]} for i in range(len(rows[0]["links"]))]}]
    if key=="navier_stokes3d":
        return [{"title":"3D kinetic energy","x":"Dimensionless time","y":"Energy","series":[series("Energy",r["snapshots"],"time","energy")]},
                {"title":"Enstrophy and vortex stretching","x":"Dimensionless time","y":"Enstrophy","series":[series("Enstrophy",r["snapshots"],"time","enstrophy")]},
                {"title":"Vortex stretching rate","x":"Dimensionless time","y":"Enstrophy production rate","series":[series("Stretching",r["snapshots"],"time","vortex_stretching")]},
                {"title":"Final instantaneous shell transfer and flux","x":"Wavenumber","y":"Energy transfer rate","series":[series("Transfer",r["snapshots"][-1]["shells"],"k","nonlinear_transfer"),series("Outward flux",r["snapshots"][-1]["shells"],"k","outward_flux")]}]
    if key=="two_fluid":
        return [{"title":"Two-fluid kinetic energy","x":"Dimensionless time","y":"Dimensionless energy",
                 "series":[series(label,r["snapshots"],"time",field) for label,field in (("Normal","normal_energy"),("Superfluid","superfluid_energy"),("Total","total_kinetic_energy"))]},
                {"title":"Integrated losses","x":"Dimensionless time","y":"Dimensionless energy",
                 "series":[series("Viscous",r["snapshots"],"time","cumulative_viscous_loss"),series("Drag",r["snapshots"],"time","cumulative_friction_loss")]}]
    if key=="measurement":
        return [{"title":"Directional velocity structure functions — first snapshot","x":"Separation (m)","y":"Squared speed (m²/s²)",
                 "series":[series(d,[x for x in r["frames"][0]["structure_functions"] if x["direction"]==d],"separation_m","total_m2_s2") for d in ("x","y")]}]
    if key=="geometry":
        f=r["frames"][0];h=f["haar_velocity_energy"]
        out=[]
        if h["status"]=="DESCRIPTIVE":
            out.append({"title":"Haar detail energy — first snapshot","x":"Support side (cells)","y":"Resolved energy (J/kg)",
                        "series":[series("Detail energy",h["scales"],"support_side_cells","total_detail_j_kg")]})
        out.append({"title":"Swirl excursion sensitivity — first snapshot","x":"Fraction of observed peak","y":"Occupied cells",
                    "series":[series("Cells",f["swirl_excursions"],"fraction_of_peak","occupied_cells")]})
        return out
    if key=="evolution":
        return [{"title":"Classical fluid energy","x":"Dimensionless time","y":"Dimensionless energy","series":[series("Kinetic",r["snapshots"],"time","energy")]},
                {"title":"Vorticity pattern evolution","x":"Dimensionless time","y":"Correlation","series":[series("Initial pattern correlation",r["snapshots"],"time","vorticity_pattern_correlation")]}]
    if key=="rheology":
        return [{"title":"Constitutive viscosity","x":"Dimensionless shear rate","y":"Dimensionless viscosity",
                 "series":[series("Newtonian",r["constitutive"],"shear_rate","newtonian_viscosity"),series("Carreau-form",r["constitutive"],"shear_rate","carreau_viscosity")]},
                {"title":"Viscoelastic stress history","x":"Dimensionless time","y":"Dimensionless stress","series":[series("Polymer stress",r["history"],"end_time","polymer_stress_end")]}]
    return [{"title":"Quantum-fluid energy","x":"Dimensionless time","y":"Dimensionless energy",
             "series":[series(k,r["snapshots"],"time",v) for k,v in (("Kinetic","kinetic_energy"),("Interaction","interaction_energy"),("Total","total_energy"))]},
            {"title":"Sampled vortex charge","x":"Dimensionless time","y":"Integer winding",
             "series":[{"label":k,"points":[[s["time"],s["plaquette_winding"][v]] for s in r["snapshots"]]} for k,v in (("Positive","positive_charge"),("Negative","negative_charge"))]}]

def analyze_request(request,fixtures):
    if type(request) is not dict or set(request) not in ({"case"},{"case","measurement"}):
        raise ValueError("expected case and optional measurement")
    key=request["case"]
    if type(key) is not str or key not in CASES:raise ValueError("unknown case")
    if "measurement" in request and key not in ("measurement","geometry"):
        raise ValueError("measurement upload only supported for measurement or geometry")
    config=copy.deepcopy(request["measurement"] if "measurement" in request else fixtures[key])
    preview=None
    if key in ("navier_stokes3d","adaptive"):
        duration=config["duration"] if key=="adaptive" else config["steps"]*config["dt"]
        capture=Capture(duration)
        solver=adaptive.solve if key=="adaptive" else navier_stokes3d.solve
        report,_=solver(config,observer=capture)
        preview=capture.report()
    else:
        report=spatial.analyze(config,include_field=True) if key=="spatial" else CASES[key][2](config)
    passed=report.get("software_checks_passed")
    return {"schema_version":2,"case":key,"title":CASES[key][0],
            "software_status":"PASS" if passed is True else "FAIL" if passed is False else "NOT_ASSESSED",
            "claim_state":"UNVERIFIED","empirical_validation":False,
            "input":config,"input_sha256":digest(json_bytes(config)),
            "report":report,"report_sha256":digest(json_bytes(report)),
            "charts":charts(key,report),
            **({"visualization":preview,"visualization_sha256":digest(json_bytes(preview))} if preview is not None else {})}

def handler(fixtures,evidence=None):
    assets=files("tect_fluids").joinpath("workspace_assets")
    routes={"/":("index.html","text/html; charset=utf-8"),
            "/app.js":("app.js","text/javascript; charset=utf-8"),
            "/volume.js":("volume.js","text/javascript; charset=utf-8"),
            "/style.css":("style.css","text/css; charset=utf-8")}
    class Handler(BaseHTTPRequestHandler):
        server_version="TECT-Fluid-Lab"
        sys_version=""
        def setup(self):
            super().setup();self.connection.settimeout(10)
        def log_message(self,*args):pass
        def send(self,status,body,mime="application/json; charset=utf-8"):
            self.send_response(status)
            self.send_header("Content-Type",mime)
            self.send_header("Content-Length",str(len(body)))
            self.send_header("Cache-Control","no-store")
            self.send_header("Connection","close")
            self.close_connection=True
            self.send_header("X-Content-Type-Options","nosniff")
            self.send_header("Referrer-Policy","no-referrer")
            self.send_header("Content-Security-Policy","default-src 'none'; script-src 'self'; style-src 'self'; connect-src 'self'; img-src 'self'; base-uri 'none'; frame-ancestors 'none'; form-action 'none'")
            self.end_headers();self.wfile.write(body)
        def allowed(self):
            port=self.server.server_port
            return self.headers.get_all("Host")==["127.0.0.1:"+str(port)] and self.client_address[0]=="127.0.0.1"
        def do_GET(self):
            if not self.allowed():self.send(403,b'{"error":"local host required"}');return
            if self.path in routes:
                name,mime=routes[self.path];self.send(200,assets.joinpath(name).read_bytes(),mime)
            elif self.path=="/api/cases":
                self.send(200,json_bytes([{"id":k,"title":v[0]} for k,v in CASES.items()]))
            elif self.path=="/api/evidence":
                self.send(200,json_bytes(evidence) if evidence is not None else b'{"available":false}')
            else:self.send(404,b'{"error":"not found"}')
        def do_POST(self):
            if not self.allowed() or self.headers.get_all("Origin")!=["http://127.0.0.1:"+str(self.server.server_port)]:
                self.send(403,b'{"error":"same origin required"}');return
            if self.path!="/api/analyze":self.send(404,b'{"error":"not found"}');return
            if self.headers.get_all("Content-Type")!=["application/json"] or self.headers.get_all("Transfer-Encoding") or self.headers.get_all("Expect") or len(self.headers.get_all("Content-Length") or [])!=1:
                self.send(415,b'{"error":"JSON with content length required"}');return
            try:
                length=self.headers["Content-Length"]
                if not re.fullmatch(r"[0-9]{1,10}",length):raise ValueError("invalid content length")
                n=int(length)
                if not 0<n<=measurements.MAX_BYTES:raise ValueError("request size outside limit")
                raw=self.rfile.read(n)
                if len(raw)!=n:raise ValueError("truncated request")
                request=json.loads(raw,object_pairs_hook=reject_duplicates,parse_constant=reject_constant)
                result=analyze_request(request,fixtures)
                self.send(200,json_bytes(result))
            except (ValueError,TypeError,ArithmeticError,RecursionError,UnicodeError) as exc:
                self.send(400,json_bytes({"error":str(exc)[:300]}))
    return Handler

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--examples",default="examples")
    p.add_argument("--port",type=int,default=8765)
    p.add_argument("--study-bundle",help="optional trusted local unified bundle for read-only inspection")
    a=p.parse_args(argv)
    if not 1024<=a.port<=65535:p.error("port must be 1024–65535")
    try:
        evidence=inspect_bundle(a.study_bundle) if a.study_bundle else None
    except (ValueError,OSError,TypeError,KeyError,RecursionError) as exc:
        p.error("invalid study bundle: "+str(exc))
    with HTTPServer(("127.0.0.1",a.port),handler(catalog(a.examples),evidence)) as server:
        print("Fluid workspace: http://127.0.0.1:"+str(a.port),flush=True)
        try:server.serve_forever()
        except KeyboardInterrupt:pass

if __name__=="__main__":
    main()
