import os
import tempfile
from pathlib import Path
import unittest
from tect_fluids.remetheon_bridge import crosscheck, measurement_input, checked_checkout

FIXTURE={"source_id":"synthetic:test","observed_at":"2026-01-01T00:00:00Z",
         "recorded_at":"2026-01-01T00:01:00Z","method":"PIV","value":.12,
         "unit":"m/s","standard_uncertainty":.01}

class BridgeTests(unittest.TestCase):
    def test_measurement_contract(self):
        self.assertEqual(measurement_input(FIXTURE),FIXTURE)
        for update in ({"unit":"cm/s"},{"value":True},{"value":float("nan")},
                       {"standard_uncertainty":0},{"method":"unknown"},{"extra":1}):
            with self.subTest(update=update),self.assertRaises(ValueError):
                measurement_input({**FIXTURE,**update})
    def test_missing_checkout(self):
        with tempfile.TemporaryDirectory() as directory:
            import subprocess
            with self.assertRaises((ValueError,subprocess.SubprocessError)):
                checked_checkout(directory)
    @unittest.skipUnless(os.environ.get("REMETHEON_CHECKOUT"),"optional pinned upstream integration")
    def test_real_upstream(self):
        result=crosscheck(os.environ["REMETHEON_CHECKOUT"],FIXTURE)
        self.assertTrue(result["software_checks_passed"])
        self.assertFalse(result["empirical_validation"])
        self.assertFalse(result["independent_reproduction"])
        self.assertEqual(result["exact_reference"]["exact_scalars"]["energy"],"1/4")
        efo=result["exact_reference"]["efo_observation"]
        self.assertEqual(len(efo["payload"]["records"]),1)
        self.assertEqual(efo["payload"]["records"][0]["source_id"],FIXTURE["source_id"])
        self.assertEqual(efo["payload"]["tests"],[])
        self.assertEqual(efo["payload"]["outcomes"],[])
        self.assertIsNone(crosscheck(os.environ["REMETHEON_CHECKOUT"])["exact_reference"]["efo_observation"])
