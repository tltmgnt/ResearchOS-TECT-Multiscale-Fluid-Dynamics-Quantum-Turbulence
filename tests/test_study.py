import os
from pathlib import Path
import tempfile
import unittest
from tect_fluids.study import load_inputs, execute, write, verify, CASES
from tect_fluids.evidence_view import inspect_bundle
from tect_fluids.reproduction import audit
from tect_fluids import campaign

EXAMPLES=Path(__file__).resolve().parents[1]/"examples"

class StudyTests(unittest.TestCase):
    def test_input_inventory(self):
        d=load_inputs(EXAMPLES)
        self.assertEqual(set(d),set(CASES))
        self.assertEqual(d["geometry"]["data_kind"],"synthetic")
        d["geometry"]["data_kind"]="declared_measurement"
        with self.assertRaises(ValueError):execute(d,None,None)
    @unittest.skipUnless(os.environ.get("REMETHEON_CHECKOUT") and os.environ.get("RESEARCHOS_CHECKOUT"),"optional dual upstream integration")
    def test_actual_upstreams(self):
        r=os.environ["REMETHEON_CHECKOUT"];c=os.environ["RESEARCHOS_CHECKOUT"]
        with tempfile.TemporaryDirectory() as d:
            out=Path(d)/"bundle"
            s=write(load_inputs(EXAMPLES),r,c,out)
            self.assertTrue(s["all_available_software_checks_passed"])
            self.assertTrue(s["tect_runtime_connected"])
            self.assertTrue(s["tect_replay_matches"])
            self.assertEqual(len(s["cases"]),18)
            self.assertEqual(s["cases"]["measurement"]["software_status"],"NOT_ASSESSED")
            self.assertEqual(s["cases"]["spatial"]["software_status"],"PASS")
            self.assertEqual(s["cases"]["benchmark"]["software_status"],"NOT_ASSESSED")
            self.assertEqual(s["cases"]["multifractal"]["software_status"],"PASS")
            self.assertEqual(s["cases"]["spatial_rheology"]["software_status"],"PASS")
            self.assertEqual(s["cases"]["two_fluid"]["software_status"],"PASS")
            self.assertEqual(s["cases"]["navier_stokes3d"]["software_status"],"PASS")
            self.assertEqual(s["cases"]["filaments"]["software_status"],"PASS")
            self.assertEqual(s["cases"]["coupled_rheology"]["software_status"],"PASS")
            self.assertEqual(s["cases"]["thermal_two_fluid"]["software_status"],"PASS")
            self.assertEqual(s["cases"]["adaptive"]["software_status"],"PASS")
            self.assertFalse(s["empirical_validation"])
            import json
            g=json.loads((out/"tect.json").read_text())
            self.assertEqual(len(g["report"]["state"]["claims"]),18)
            self.assertTrue(all(v["state"]=="UNVERIFIED" for v in g["report"]["state"]["claims"].values()))
            self.assertTrue(all(v["result"]=="UNCERTAIN" and v["weight"]==0 for v in g["report"]["state"]["evidence"].values()))
            self.assertTrue(verify(out,r,c))
            inspected=inspect_bundle(out)
            self.assertEqual(len(inspected["cases"]),18)
            self.assertFalse(inspected["replay_performed"])
            self.assertTrue(inspected["recorded_replay_matches"])
            reproduction=audit(out)
            self.assertTrue(reproduction["all_selected_metrics_match"],reproduction["metrics"])
            self.assertEqual(len(reproduction["metrics"]),19)
            self.assertEqual(len(reproduction["not_assessed_cases"]),14)
            self.assertFalse(reproduction["independent_reproduction"])
            result=campaign.audit(out)
            self.assertTrue(result["all_selected_metrics_match"],result["metrics"])
            self.assertEqual(len(result["metrics"]),47)
            self.assertEqual(sum(c["selected_audit_status"]=="PASS" for c in result["cases"]),11)
            self.assertEqual(sum(c["selected_audit_status"]=="NOT_ASSESSED" for c in result["cases"]),7)
            self.assertEqual(len(campaign.protocol(result)["metric_requirements"]),39)
            self.assertFalse(result["independent_reproduction"])
            self.assertFalse(result["empirical_validation"])
            (out/"summary.json").write_text("{}")
            with self.assertRaises(ValueError):campaign.audit(out)
            self.assertFalse(verify(out,r,c))
