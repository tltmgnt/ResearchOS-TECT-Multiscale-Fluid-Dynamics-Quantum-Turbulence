import json
import math
import tempfile
from pathlib import Path
import unittest
import numpy as np
from tect_fluids.models import analyze, phase_winding, validate, rheology_reference
from tect_fluids.cli import main, load_config, verify_bundle

def config(**kwargs):
    return {"schema_version":1,"model":"taylor_green","grid":64,"viscosity":.05,"time":1.,**kwargs}

class ReferenceTests(unittest.TestCase):
    def test_taylor_green(self):
        for n in (32,64,128):
            r=analyze(config(grid=n))
            self.assertTrue(r["software_checks_passed"])
            self.assertAlmostEqual(r["diagnostics"]["energy"],.25*math.exp(-.2),places=12)
            self.assertAlmostEqual(r["diagnostics"]["enstrophy"],2*r["diagnostics"]["energy"],places=12)
            self.assertFalse(r["evidence"]["empirical_validation"])
    def test_multiscale(self):
        r=analyze(config(model="kinematic_multiscale",time=0))
        self.assertTrue(r["software_checks_passed"])
        d=r["diagnostics"]
        self.assertIsNone(d["spectral_flux"])
        self.assertIsNone(d["fractal_dimension"])
        self.assertEqual([row["k"] for row in d["spectrum"] if row["energy"]>1e-12],[1,3,6,11])
        self.assertEqual([row["occupied"] for row in r["fractal_reference"]["counts"]],[4096,512,64,8,1])
    def test_viscous_decay(self):
        a=analyze(config(time=0))["diagnostics"]["energy"]
        b=analyze(config(time=2))["diagnostics"]["energy"]
        self.assertLess(b,a)
    def test_phase_and_rheology(self):
        theta=np.arange(64)*2*np.pi/64
        self.assertEqual(phase_winding(-2*theta),-2)
        self.assertEqual(phase_winding(theta+.7),1)
        with self.assertRaises(ValueError): phase_winding([0,np.pi,0,np.pi])
        rows=rheology_reference()
        self.assertEqual(rows[0]["carreau_viscosity"],1.)
        self.assertLess(rows[-1]["carreau_viscosity"],rows[0]["carreau_viscosity"])
    def test_invalid(self):
        for bad in (config(grid=True),config(grid=48),config(viscosity=float("nan")),config(time=float("inf")),config(model="kinematic_multiscale"),config(extra=1),config(schema_version=True)):
            with self.subTest(bad=bad),self.assertRaises(ValueError): validate(bad)
    def test_bundle_and_tampering(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); inp=root/"input.json"; out=root/"bundle"
            inp.write_text(json.dumps(config()))
            self.assertEqual(main(["run",str(inp),"--output",str(out)]),0)
            self.assertTrue(verify_bundle(out))
            self.assertEqual(main(["run",str(inp),"--output",str(out)]),2)
            (out/"review.html").write_text("tampered")
            self.assertEqual(main(["verify",str(out)]),2)
            inp.write_text('{"x":1,"x":2}')
            with self.assertRaises(ValueError): load_config(inp)

if __name__=="__main__":
    unittest.main()
