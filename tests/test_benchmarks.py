import copy
from pathlib import Path
import tempfile
import unittest
from tect_fluids import benchmarks, measurements
from tect_fluids.cli import digest

FIXTURE=Path(__file__).resolve().parents[1]/"examples"/"benchmark_rotation.json"

class BenchmarkTests(unittest.TestCase):
    def setUp(self):
        self.p=measurements.load(FIXTURE)

    def test_reference(self):
        r=benchmarks.analyze(self.p)
        self.assertEqual(r["benchmark"]["samples"],9)
        self.assertAlmostEqual(r["benchmark"]["vector_rmse_m_s"],0)
        self.assertEqual(r["benchmark"]["comparison_status"],"WITHIN_DECLARED_LIMIT")
        self.assertFalse(r["empirical_validation"])
        self.assertFalse(r["provenance"]["source_authenticated"])
        self.assertEqual(r["claim_state"],"UNVERIFIED")
        self.p["manifest"]["benchmark"]["offset_m_s"]=[0.3,0.4]
        r=benchmarks.analyze(self.p)
        self.assertAlmostEqual(r["benchmark"]["vector_rmse_m_s"],0.5)
        self.assertEqual(r["benchmark"]["comparison_status"],"OUTSIDE_DECLARED_LIMIT")

    def test_provenance(self):
        self.p["csv_utf8"]+="\n"
        with self.assertRaisesRegex(ValueError,"fingerprint"):
            benchmarks.analyze(self.p)

    def test_malformed_grid(self):
        for transform in (lambda s:s+s.splitlines(True)[-1],
                          lambda s:"".join(s.splitlines(True)[:-1]),
                          lambda s:s.replace("0.1,0.1","0,0.1",1),
                          lambda s:s.replace("0.1,0.1","0.2,0.1",1),
                          lambda s:s.replace("u_m_s","u_cm_s",1)):
            p=copy.deepcopy(self.p)
            p["csv_utf8"]=transform(p["csv_utf8"])
            p["manifest"]["csv_sha256"]=digest(p["csv_utf8"].encode())
            with self.assertRaises(ValueError):
                benchmarks.analyze(p)

    def test_declared_data_never_promoted(self):
        self.p["manifest"]["data_kind"]="declared_measurement"
        self.p["manifest"]["dataset_id"]="declared:example"
        r=benchmarks.analyze(self.p)
        self.assertFalse(r["empirical_validation"])
        self.assertEqual(r["claim_state"],"UNVERIFIED")

    def test_replay(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"bundle"
            benchmarks.write(self.p,p)
            self.assertTrue(benchmarks.verify(p))
            (p/"report.json").write_text("{}")
            self.assertFalse(benchmarks.verify(p))
