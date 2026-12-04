import copy
from pathlib import Path
import tempfile
import unittest
from tect_fluids import multifractal, measurements

FIXTURE=Path(__file__).resolve().parents[1]/"examples"/"multifractal_reference.json"

class MultifractalTests(unittest.TestCase):
    def test_uniform_cascade(self):
        r=multifractal.cascade([0.25]*4,5)
        self.assertTrue(r["software_checks_passed"])
        for d in r["dimensions"]:
            self.assertAlmostEqual(d["estimated_generalized_dimension"],2)
            self.assertAlmostEqual(d["fitted_tau"],2*(d["q"]-1))

    def test_unequal_and_affine(self):
        r=multifractal.analyze(measurements.load(FIXTURE))
        self.assertTrue(r["software_checks_passed"])
        d=r["cascade"]["dimensions"]
        self.assertAlmostEqual(d[0]["estimated_generalized_dimension"],2)
        self.assertLess(d[2]["estimated_generalized_dimension"],d[1]["estimated_generalized_dimension"])
        for frame in r["velocity_moments"]["frames"]:
            for f in frame["fits"]:
                for key in ("full_window","omit_first","omit_last"):
                    self.assertAlmostEqual(f[key]["slope"],f["q"])
        self.assertFalse(r["empirical_validation"])

    def test_zero_and_invalid(self):
        p=measurements.load(FIXTURE)
        for f in p["measurement"]["frames"]:
            for key in ("u_m_s","v_m_s"):
                f[key]=[[0 for v in row] for row in f[key]]
        r=multifractal.analyze(p)
        self.assertTrue(all(s["mean_slope"] is None for s in r["velocity_moments"]["frame_slope_summary"]))
        for w,l in (([1,0,0,0],5),([0.3]*4,5),([0.25]*4,8),([True,0.25,0.25,0.25],4)):
            with self.assertRaises(ValueError):
                multifractal.cascade(w,l)

    def test_replay(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"bundle"
            multifractal.write(measurements.load(FIXTURE),path)
            self.assertTrue(multifractal.verify(path))
            (path/"report.json").write_text("{}")
            self.assertFalse(multifractal.verify(path))
