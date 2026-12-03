import copy
import tempfile
from pathlib import Path
import unittest
from tect_fluids.measurements import analyze_measurements, write, verify, load, main

def fixture():
    return load(Path(__file__).resolve().parents[1]/"examples"/"planar_velocimetry.json")

class MeasurementTests(unittest.TestCase):
    def test_rotation_and_uncertainty(self):
        r=analyze_measurements(fixture())
        a,b=r["frames"]
        self.assertAlmostEqual(a["vorticity_z_s_inv"]["mean"],2)
        self.assertAlmostEqual(b["vorticity_z_s_inv"]["mean"],4)
        self.assertAlmostEqual(a["planar_divergence_s_inv"]["rms"],0)
        self.assertAlmostEqual(a["planar_strain_rate_s_inv"]["rms"],0)
        self.assertAlmostEqual(a["planar_enstrophy_s_inv2"],2)
        self.assertAlmostEqual(a["vorticity_uncertainty_upper_s_inv"],.3)
        self.assertAlmostEqual(a["structure_functions"][0]["total_m2_s2"],.01)
        self.assertEqual(a["structure_functions"][0]["pairs"],20)
        self.assertAlmostEqual(r["temporal"]["resolved_fluctuation_energy_j_kg"],.005)
        self.assertFalse(r["empirical_validation"])
        self.assertIsNone(r["spectral_flux"])
    def test_invalid(self):
        for mutation in ("axis","shape","boolean","uncertainty","time","kind","nonfinite"):
            d=fixture()
            if mutation=="axis":d["x_m"][1]+=.001
            elif mutation=="shape":d["frames"][0]["u_m_s"].pop()
            elif mutation=="boolean":d["frames"][0]["v_m_s"][0][0]=True
            elif mutation=="uncertainty":d["frames"][0]["sigma_u_m_s"]=0
            elif mutation=="time":d["frames"][1]["time_s"]=0
            elif mutation=="kind":d["data_kind"]="unknown"
            else:d["frames"][0]["u_m_s"][0][0]=float("nan")
            with self.subTest(mutation=mutation),self.assertRaises(ValueError):
                analyze_measurements(d)
    def test_replay_and_tampering(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/"report"
            write(fixture(),out);self.assertTrue(verify(out))
            with self.assertRaises(FileExistsError):write(fixture(),out)
            (out/"report.json").write_text("{}")
            self.assertFalse(verify(out))
            self.assertEqual(main(["verify",str(out)]),2)
    def test_single_snapshot(self):
        d=fixture();d["frames"]=d["frames"][:1]
        self.assertIsNone(analyze_measurements(d)["temporal"])
