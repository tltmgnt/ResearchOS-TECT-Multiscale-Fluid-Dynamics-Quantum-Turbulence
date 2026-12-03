import math
import tempfile
from pathlib import Path
import unittest
import numpy as np
from tect_fluids.geometry import analyze,haar_energy,components,occupancy,partition,intermittency,write,verify
from tect_fluids.measurements import load

def fixture():
    return load(Path(__file__).resolve().parents[1]/"examples"/"geometry_rotation.json")

class GeometryTests(unittest.TestCase):
    def test_haar_closure(self):
        rng=np.random.default_rng(7)
        u=rng.normal(size=(8,8));v=rng.normal(size=(8,8))
        r=haar_energy(u,v)
        self.assertTrue(r["closure_passed"])
        self.assertEqual([s["support_side_cells"] for s in r["scales"]],[2,4,8])
        constant=haar_energy(np.ones((8,8)),np.zeros((8,8)))
        self.assertAlmostEqual(constant["coarse_energy_j_kg"],.5)
        self.assertEqual(sum(s["total_detail_j_kg"] for s in constant["scales"]),0)
        self.assertEqual(haar_energy(np.ones((5,5)),np.zeros((5,5)))["status"],"UNAVAILABLE")
    def test_geometry_and_partition(self):
        mask=np.eye(4,dtype=bool)
        self.assertEqual(len(components(mask,1,1)),4)
        self.assertEqual([s["occupied"] for s in occupancy(mask,1,1)],[4,2,1])
        r=partition(np.ones((8,8)),1,1)
        for s in r["scales"]:
            for h in s["renyi_entropy"].values():
                self.assertAlmostEqual(h,2*s["log_inverse_relative_scale"])
        self.assertIsNone(r["generalized_dimensions"])
        self.assertEqual(partition(np.zeros((8,8)),1,1)["status"],"UNAVAILABLE")
        self.assertEqual(partition(np.ones((8,8)),1,2)["status"],"UNAVAILABLE")
    def test_rotation_and_increments(self):
        r=analyze(fixture());f=r["frames"][0]
        self.assertTrue(r["software_checks_passed"])
        self.assertAlmostEqual(f["planar_swirl_strength_max_s_inv"],1)
        self.assertEqual(f["swirl_excursions"][0]["occupied_cells"],36)
        self.assertEqual(len(f["swirl_excursions"][0]["components"]),1)
        self.assertEqual(f["vorticity_partition"]["status"],"UNAVAILABLE")
        rows=f["increment_intermittency"]
        self.assertIsNone(rows[0]["flatness"])
        self.assertAlmostEqual(rows[1]["flatness"],1)
        self.assertFalse(r["empirical_validation"])
        self.assertIsNone(r["fractal_dimension"])
    def test_no_rotation(self):
        d=fixture()
        for key in ("u_m_s","v_m_s"):d["frames"][0][key]=[[0]*8 for _ in range(8)]
        f=analyze(d)["frames"][0]
        self.assertEqual(f["planar_swirl_strength_max_s_inv"],0)
        self.assertEqual(f["swirl_excursions"][0]["components"],[])
        self.assertIsNone(f["increment_intermittency"][0]["flatness"])
    def test_bundle(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"bundle"
            write(fixture(),p);self.assertTrue(verify(p))
            (p/"report.json").write_text("{}")
            self.assertFalse(verify(p))
