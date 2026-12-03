import tempfile
from pathlib import Path
import unittest
import numpy as np
from tect_fluids.quantum import evolve, validate, write, verify, winding_cells, QuantumReference

def config(**updates):
    return {"schema_version":1,"initial_field":"plane_wave","grid":32,
            "coupling":.5,"dt":.0025,"steps":40,"sample_every":10,**updates}

class QuantumTests(unittest.TestCase):
    def test_plane_wave(self):
        r=evolve(config())
        self.assertTrue(r["software_checks_passed"],r["checks"])
        self.assertAlmostEqual(r["snapshots"][0]["total_energy"],.75)
        self.assertAlmostEqual(r["snapshots"][-1]["mean_current_xy"][0],1)
        self.assertFalse(r["empirical_validation"])
    def test_quartet(self):
        r=evolve(config(initial_field="vortex_quartet"))
        self.assertTrue(r["software_checks_passed"],r["checks"])
        q=r["snapshots"][0]["plaquette_winding"]
        self.assertEqual(q["positive_charge"],2)
        self.assertEqual(q["negative_charge"],-2)
        self.assertEqual(q["net_resolved_charge"],0)
    def test_reversal_and_refinement(self):
        a=QuantumReference(32,.5,.0025); b=QuantumReference(32,.5,.00125)
        initial=a.initial("vortex_quartet");p=initial.copy();q=initial.copy()
        for _ in range(40):p=a.step(p)
        for _ in range(80):q=b.step(q)
        self.assertLess(float(np.max(abs(p-q))),1e-5)
        back=QuantumReference(32,.5,-.0025)
        for _ in range(40):p=back.step(p)
        self.assertLess(float(np.max(abs(p-initial))),1e-10)
    def test_unresolved(self):
        psi=np.ones((8,8),complex);psi[0,0]=0
        self.assertEqual(winding_cells(psi)["unresolved_cells"],4)
        psi[0,0]=-1
        self.assertGreater(winding_cells(psi)["unresolved_cells"],0)
    def test_invalid(self):
        for updates in ({"grid":True},{"coupling":0},{"dt":.2},{"steps":41},{"sample_every":0},{"initial_field":"unknown"}):
            with self.subTest(updates=updates),self.assertRaises(ValueError):validate(config(**updates))
    def test_bundle(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"bundle"
            write(config(steps=4,sample_every=2),p);self.assertTrue(verify(p))
            (p/"report.json").write_text("{}");self.assertFalse(verify(p))
