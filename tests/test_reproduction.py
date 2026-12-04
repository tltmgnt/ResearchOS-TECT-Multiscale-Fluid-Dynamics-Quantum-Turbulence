import copy
import unittest
from tect_fluids.reproduction import metric_rows, protocol, compare, PROTOCOL
from tect_fluids import spatial, multifractal, benchmarks, two_fluid, measurements
from pathlib import Path
from tect_fluids.cli import load_config

ROOT=Path(__file__).resolve().parents[1]/"examples"

class ReproductionTests(unittest.TestCase):
    def test_selected_metrics(self):
        inputs={"spatial":load_config(ROOT/"spatial_multiscale.json"),
                "multifractal":measurements.load(ROOT/"multifractal_reference.json"),
                "benchmark":measurements.load(ROOT/"benchmark_rotation.json"),
                "two_fluid":load_config(ROOT/"two_fluid_reference.json")}
        reports={"spatial":spatial.analyze(inputs["spatial"]),
                 "multifractal":multifractal.analyze(inputs["multifractal"]),
                 "benchmark":benchmarks.analyze(inputs["benchmark"]),
                 "two_fluid":two_fluid.analyze(inputs["two_fluid"])}
        rows=metric_rows(inputs,reports)
        self.assertEqual(len(rows),19)
        self.assertTrue(all(r["matches"] for r in rows),rows)
        reports["spatial"]["diagnostics"]["energy"]+=1
        self.assertFalse(all(r["matches"] for r in metric_rows(inputs,reports)))

    def test_external_comparison(self):
        a={"baseline_manifest_sha256":"a"*64,"all_selected_metrics_match":True,
           "metrics":[{"id":"demo/energy","expected":1.0,"limit":1e-8}]}
        s={"schema_version":1,"protocol":PROTOCOL,"baseline_manifest_sha256":"a"*64,
           "reviewer_id":"synthetic reviewer fixture","implementation_sha256":"b"*64,
           "environment":"fixture","method":"fixture","metrics":{"demo/energy":1.0}}
        r=compare(a,s)
        self.assertTrue(r["all_selected_metrics_match"])
        self.assertFalse(r["independent_reproduction"])
        self.assertFalse(r["empirical_validation"])
        self.assertEqual(r["review_status"],"HUMAN_REVIEW_REQUIRED")
        self.assertEqual(protocol(a)["required_metrics"],["demo/energy"])
        s["metrics"]["demo/energy"]=2
        self.assertFalse(compare(a,s)["all_selected_metrics_match"])
        s["baseline_manifest_sha256"]="c"*64
        with self.assertRaises(ValueError):compare(a,s)
