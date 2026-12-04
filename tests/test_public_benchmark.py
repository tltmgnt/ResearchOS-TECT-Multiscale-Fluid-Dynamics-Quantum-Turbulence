import copy
import math
import tempfile
import unittest
from pathlib import Path
from tect_fluids import public_benchmark as pb
from tect_fluids.cli import digest

def fixture():
    # Fabricated regression rows, never represented as published measurements.
    exp="geometry,width,spacing,C,phi,Re,Q,Qin,sdQ,sdQin\n5x5,10,2,0.5,0.6,1,100,40,5,3\n5x5,10,2,0.5,0.6,2,200,100,10,4\n5x5,12,2,0.4,0.6,1,100,40,5,3\n3x3,10,2,0.5,0.6,1,100,99,1,1\n"
    sim="geometry,width,spacing,C,phi,Re,Q,Qin\n5x5,10.0,2,0.50,0.60,1.0,100,45\n5x5,10,2,0.5,0.6,2,200,90\n5x5,14,2,0.3,0.6,1,100,20\n"
    columns=dict(zip(pb.KEYS,("width","spacing","C","phi","Re")))
    columns.update(total="Q",entering="Qin")
    def entry(kind,raw):
        m=dict(columns)
        if kind=="experiment":m.update(spread_total="sdQ",spread_entering="sdQin")
        return {"filename":pb.FILES[kind],"sha256":digest(raw.encode()),
                "groups":[{"columns":m,"selectors":{"geometry":"5x5"}}]}
    return {"manifest":{"schema_version":1,"source_doi":pb.DOI,"data_kind":"synthetic_fixture",
                        "geometry":"5x5","flow_rate_unit_note":"synthetic common flow units",
                        "experiment":entry("experiment",exp),"simulation":entry("simulation",sim)},
            "experiment_csv":exp,"simulation_csv":sim}

class PublicBenchmarkTests(unittest.TestCase):
    def test_exact_join_and_metrics(self):
        r=pb.analyze(fixture())
        self.assertEqual(r["matched_conditions"],2)
        self.assertEqual(r["experiment_selected_conditions"],3)
        self.assertEqual(r["simulation_selected_conditions"],3)
        self.assertEqual(len(r["unmatched_experiment"]),1)
        self.assertEqual(len(r["unmatched_simulation"]),1)
        self.assertAlmostEqual(r["ratio_rmse"],.05)
        self.assertAlmostEqual(r["ratio_mae"],.05)
        self.assertAlmostEqual(r["ratio_bias"],0)
        s=r["rows"][0]["measurement_spread_sensitivity"]
        self.assertAlmostEqual(s["rho_minus_one"],.05)
        self.assertAlmostEqual(s["rho_zero"],math.hypot(.03,.02))
        self.assertAlmostEqual(s["rho_plus_one"],.01)
        self.assertEqual(r["comparison_status"],"DESCRIPTIVE_ONLY")
        self.assertFalse(r["empirical_validation"])
        self.assertFalse(r["source_authenticated"])
        self.assertEqual(r["data_kind"],"synthetic_fixture")

    def test_reject_tamper_and_duplicates(self):
        p=fixture()
        p["experiment_csv"]+="5x5,10,2,0.5,0.6,1,100,40,5,3\n"
        with self.assertRaises(ValueError):pb.analyze(p)
        p["manifest"]["experiment"]["sha256"]=digest(p["experiment_csv"].encode())
        with self.assertRaises(ValueError):pb.analyze(p)

    def test_reject_missing_mapping_and_unmatched(self):
        p=fixture()
        p["manifest"]["simulation"]["groups"][0]["columns"]["total"]="not a header"
        with self.assertRaises(ValueError):pb.analyze(p)
        p=fixture()
        p["simulation_csv"]=p["simulation_csv"].replace("5x5,10","5x5,11")
        p["manifest"]["simulation"]["sha256"]=digest(p["simulation_csv"].encode())
        with self.assertRaises(ValueError):pb.analyze(p)

    def test_replay(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"bundle"
            pb.write(fixture(),path)
            self.assertTrue(pb.verify(path))
            (path/"report.json").write_text("{}")
            self.assertFalse(pb.verify(path))
