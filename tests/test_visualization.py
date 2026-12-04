import unittest
import numpy as np
from tect_fluids import navier_stokes3d as ns
from tect_fluids.visualization import Capture,sample,QUANTITIES
from tect_fluids.cli import json_bytes

class VisualizationTests(unittest.TestCase):
    def test_abc_sample_and_derivative(self):
        for n in (16,24,32):
            model=ns.Periodic3D(n,.05,.01)
            u=model.initial("abc")
            frame=sample(model,u,0)
            m=frame["shape"][0]
            self.assertIn(m,(12,16))
            self.assertEqual(frame["source_grid"],n)
            for k in QUANTITIES:
                self.assertEqual(len(frame[k]),m**3)
                self.assertTrue(np.isfinite(frame[k]).all())
            x,y,z=np.meshgrid(frame["coordinates"],frame["coordinates"],frame["coordinates"],indexing="ij")
            exact=np.sqrt((np.sin(z)+np.cos(y))**2+(np.sin(x)+np.cos(z))**2+(np.sin(y)+np.cos(x))**2)
            np.testing.assert_allclose(frame["speed"],exact.ravel(),atol=1e-12)
            np.testing.assert_allclose(frame["vorticity"],exact.ravel(),atol=1e-12)
            np.testing.assert_allclose(frame["q"],(np.sin(y)*np.cos(x)+np.cos(z)*np.sin(x)+np.sin(z)*np.cos(y)).ravel(),atol=1e-12)

    def test_capture_preserves_report(self):
        c={"initial_field":"taylor_green","grid":16,"viscosity":.05,"dt":.01,"steps":10,"sample_every":5}
        a,u=ns.solve(c)
        cap=Capture(.1)
        b,v=ns.solve(c,observer=cap)
        self.assertEqual(json_bytes(a),json_bytes(b))
        np.testing.assert_array_equal(u,v)
        r=cap.report()
        self.assertLessEqual(len(r["frames"]),9)
        self.assertEqual(r["frames"][0]["time"],0)
        self.assertAlmostEqual(r["frames"][-1]["time"],.1)
        self.assertEqual(r["frames"][-1],sample(ns.Periodic3D(16,.05,.01),v,.1))
        for k in QUANTITIES:
            self.assertEqual(r["global_ranges"][k],[min(min(f[k]) for f in r["frames"]),max(max(f[k]) for f in r["frames"])])

    def test_mixed_grids_and_sparse_times(self):
        cap=Capture(.2)
        for n,t in ((16,0.),(24,.1),(32,.2)):
            model=ns.Periodic3D(n,.05,.01)
            cap(model,model.initial("abc"),t)
        self.assertEqual([f["source_grid"] for f in cap.report()["frames"]],[16,24,32])
        self.assertEqual([f["shape"][0] for f in cap.frames],[16,12,16])
