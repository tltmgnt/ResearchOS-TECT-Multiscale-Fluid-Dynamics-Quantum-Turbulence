import copy
import tempfile
import unittest
from pathlib import Path
import numpy as np
from tect_fluids import filaments as f
from tect_fluids.cli import load_config

FIXTURE=Path(__file__).resolve().parents[1]/"examples"/"filament_reference.json"

class FilamentTests(unittest.TestCase):
    def test_signed_linking(self):
        for n in (32,64,128):
            a,b=f.initial("hopf_link",n)
            self.assertAlmostEqual(f.gauss(a,b),-1,delta=.03)
            self.assertAlmostEqual(f.gauss(a,b[::-1]),1,delta=.03)
            self.assertAlmostEqual(f.gauss(b,a),f.gauss(a,b),places=12)
            self.assertAlmostEqual(f.gauss(a,a,True),0,places=12)
            a,b=f.initial("unlinked_rings",n)
            self.assertAlmostEqual(f.gauss(a,b),0,places=12)

    def test_evolution(self):
        c=load_config(FIXTURE)
        for name in ("ring","hopf_link","unlinked_rings"):
            r=f.evolve(dict(c,initial_geometry=name))
            self.assertTrue(r["software_checks_passed"],r["checks"])
            self.assertFalse(r["empirical_validation"])
            self.assertEqual(r["claim_state"],"UNVERIFIED")
            self.assertGreater(r["snapshots"][-1]["nonadjacent_segment_clearance_lower_bound"],0)

    def test_refinement(self):
        c=load_config(FIXTURE)
        speeds=[]
        for n in (32,64,128):
            x=f.initial("ring",n)
            v=f.velocity(x,c["core_radius"],c["circulation"])
            speeds.append(float(v[:,:,2].mean()))
            np.testing.assert_allclose(v[:,:,:2],0,atol=1e-12)
        self.assertLess(abs(speeds[1]-speeds[2]),abs(speeds[0]-speeds[1]))
        x=f.initial("hopf_link",32)
        results=[]
        for dt,steps in ((.01,6),(.005,12),(.0025,24)):
            y=x.copy()
            for _ in range(steps):y=f.step(y,dt,c["core_radius"],c["circulation"])
            results.append(y)
        coarse=np.linalg.norm(results[0]-results[1])
        fine=np.linalg.norm(results[1]-results[2])
        self.assertLess(fine,coarse)
        self.assertLess(fine,1e-7)

    def test_guard_and_replay(self):
        c=load_config(FIXTURE)
        x=f.initial("hopf_link",32)
        x[1]=x[0]
        with self.assertRaises(ArithmeticError):f.guard(x,.005,.15,1)
        for key,value in (("nodes",16),("core_radius",0),("steps",101)):
            with self.assertRaises(ValueError):f.evolve(dict(c,**{key:value}))
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"bundle"
            f.write(c,path)
            self.assertTrue(f.verify(path))
            (path/"report.json").write_text("{}")
            self.assertFalse(f.verify(path))
