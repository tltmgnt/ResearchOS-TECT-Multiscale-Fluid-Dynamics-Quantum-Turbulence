import tempfile
from pathlib import Path
import unittest
import numpy as np
from tect_fluids.evolution import evolve,validate,write,verify,PeriodicModel

def config(**updates):
    return {"schema_version":1,"initial_field":"taylor_green","grid":32,
            "viscosity":.05,"dt":.005,"steps":40,"sample_every":10,**updates}

class EvolutionTests(unittest.TestCase):
    def test_analytic_decay(self):
        r=evolve(config())
        self.assertTrue(r["software_checks_passed"],r["checks"])
        a,b=r["snapshots"][0],r["snapshots"][-1]
        self.assertAlmostEqual(a["energy"],.25)
        self.assertLess(b["energy"],a["energy"])
        self.assertAlmostEqual(b["vorticity_pattern_correlation"],1)
        self.assertTrue(r["checks"]["analytic_final_field"])
        self.assertFalse(r["empirical_validation"])
    def test_interaction_and_cancellation(self):
        r=evolve(config(initial_field="interacting_modes"))
        self.assertTrue(r["software_checks_passed"],r["checks"])
        self.assertTrue(r["checks"]["nonzero_mode_interaction"])
        for s in r["snapshots"]:
            self.assertAlmostEqual(s["shells"][-1]["outward_flux"],0,places=10)
    def test_refinement(self):
        c=config(initial_field="interacting_modes")
        a=evolve(c)["snapshots"][-1]["energy"]
        b=evolve(config(initial_field="interacting_modes",dt=.0025,steps=80,sample_every=20))["snapshots"][-1]["energy"]
        self.assertLess(abs(a-b),1e-8)
        fine=evolve(config(initial_field="interacting_modes",grid=64))["snapshots"][-1]["energy"]
        self.assertLess(abs(a-fine),1e-7)
    def test_invalid(self):
        for kwargs in ({"grid":True},{"viscosity":0},{"dt":.1},{"steps":41},{"sample_every":0},{"initial_field":"unknown"}):
            with self.subTest(kwargs=kwargs),self.assertRaises(ValueError):validate(config(**kwargs))
    def test_bundle(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"bundle"
            write(config(steps=4,sample_every=2),p)
            self.assertTrue(verify(p))
            (p/"report.json").write_text("{}")
            self.assertFalse(verify(p))
