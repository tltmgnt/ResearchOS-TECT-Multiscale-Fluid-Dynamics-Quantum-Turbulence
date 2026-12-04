import copy
import tempfile
import unittest
from pathlib import Path
from tect_fluids import ensemble
from tect_fluids.cli import load_config

FIXTURE=Path(__file__).resolve().parents[1]/"examples"/"ensemble_reference.json"

class EnsembleTests(unittest.TestCase):
    def small(self):
        c=load_config(FIXTURE)
        c["jobs"]=c["jobs"][:2]
        c["repeats"]=1
        for j in c["jobs"]:
            j["config"].update(steps=4,sample_every=4)
        return c

    def test_parallel_and_serial_replay(self):
        c=self.small()
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"ensemble"
            n,p=ensemble.write(c,path)
            self.assertTrue(n["software_checks_passed"],n["checks"])
            self.assertEqual([j["id"] for j in n["jobs"]],[j["id"] for j in c["jobs"]])
            self.assertEqual(p["final_coefficient_payload_bytes_avoided"],2*3*16**3*16)
            self.assertGreater(p["median_serial_seconds"],0)
            self.assertGreater(p["median_parallel_seconds"],0)
            self.assertFalse(n["empirical_validation"])
            check=ensemble.verify(path)
            self.assertTrue(check["fingerprints_match"])
            self.assertTrue(check["serial_replay_matches"])
            self.assertFalse(check["timing_replayed"])
            self.assertFalse(check["parallel_rerun_performed"])
            (path/"performance.json").write_text("{}")
            self.assertFalse(ensemble.verify(path)["fingerprints_match"])

    def test_reject_invalid_jobs(self):
        c=self.small()
        for key,value in (("workers",5),("repeats",0),("jobs",[])):
            with self.assertRaises(ValueError):ensemble.validate(dict(c,**{key:value}))
        bad=copy.deepcopy(c)
        bad["jobs"][1]["id"]=bad["jobs"][0]["id"]
        with self.assertRaises(ValueError):ensemble.validate(bad)
        bad=copy.deepcopy(c)
        bad["jobs"][0]["config"].update(steps=50,sample_every=10)
        with self.assertRaises(ValueError):ensemble.validate(bad)

    def test_value_comparison(self):
        self.assertTrue(ensemble.numerical_match({"a":[1.,True]},{"a":[1.+1e-10,True]}))
        self.assertFalse(ensemble.numerical_match({"a":[1.,True]},{"a":[1.01,True]}))
        self.assertFalse(ensemble.numerical_match(True,1))
        self.assertFalse(ensemble.numerical_match(float("nan"),float("nan")))
