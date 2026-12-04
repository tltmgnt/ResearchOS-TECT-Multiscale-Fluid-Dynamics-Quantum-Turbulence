import tempfile
import unittest
from pathlib import Path
import numpy as np
from tect_fluids import adaptive, navier_stokes3d as ns
from tect_fluids.cli import load_config

FIXTURE=Path(__file__).resolve().parents[1]/"examples"/"adaptive_reference.json"

class AdaptiveTests(unittest.TestCase):
    def test_prolongation(self):
        a=ns.Periodic3D(16,.05,.01);b=ns.Periodic3D(24,.05,.01)
        u=a.initial("taylor_green")
        v=adaptive.prolong(a,b,u)
        np.testing.assert_allclose(a.quantities(u),b.quantities(v),atol=1e-12)
        np.testing.assert_allclose(v,b.initial("taylor_green"),atol=1e-14)
        self.assertEqual(float(abs(v[:,~b.keep]).max()),0)
        self.assertLess(float(abs(np.sum(b.k*v,axis=0)).max()),1e-13)

    def test_dynamic_refinement_and_fixed_reference(self):
        c=load_config(FIXTURE)
        r,u=adaptive.solve(c)
        self.assertTrue(r["software_checks_passed"],r["checks"])
        self.assertGreater(len(r["grid_promotions"]),0)
        self.assertAlmostEqual(r["snapshots"][-1]["time"],c["duration"])
        self.assertEqual(r["accepted_steps"]+r["rejected_steps"],len(r["attempts"]))
        self.assertLess(r["attempted_rhs_grid_point_upper_bound"],r["same_trial_sequence_max_grid_work_proxy"])
        n=r["snapshots"][-1]["grid"]
        ref,v=ns.solve({"initial_field":c["initial_field"],"grid":n,"viscosity":c["viscosity"],
                        "dt":.005,"steps":40,"sample_every":40})
        self.assertTrue(ref["software_checks_passed"],ref["checks"])
        self.assertLess(float(np.linalg.norm(u-v)),1e-5)

    def test_error_rejection_and_analytic_limit(self):
        c=load_config(FIXTURE)
        r=adaptive.evolve(dict(c,max_grid=16,relative_tolerance=1e-12,absolute_tolerance=1e-13))
        self.assertTrue(r["software_checks_passed"],r["checks"])
        self.assertTrue(any(a["status"]=="ERROR_REJECTED" for a in r["attempts"]))
        self.assertFalse(r["spatial_threshold_met_at_all_snapshots"])
        r=adaptive.evolve(dict(c,initial_field="abc"))
        self.assertTrue(r["software_checks_passed"],r["checks"])
        self.assertTrue(r["checks"]["analytic_energy"])
        self.assertEqual(r["grid_promotions"],[])
        self.assertFalse(r["empirical_validation"])

    def test_replay_and_invalid(self):
        c=load_config(FIXTURE)
        for k,v in (("max_grid",8),("initial_dt",0),("tail_threshold",0)):
            with self.assertRaises(ValueError):adaptive.evolve(dict(c,**{k:v}))
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"bundle"
            adaptive.write(dict(c,initial_field="abc",duration=.05),path)
            self.assertTrue(adaptive.verify(path))
            (path/"report.json").write_text("{}")
            self.assertFalse(adaptive.verify(path))
