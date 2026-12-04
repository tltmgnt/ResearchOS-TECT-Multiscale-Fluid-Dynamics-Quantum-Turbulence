import tempfile
import unittest
from pathlib import Path
import numpy as np
from tect_fluids.spatial import analyze, topology, write, verify

def config(model="abc_decay", n=16, t=0):
    return {"model":model,"grid":n,"amplitude":1,"viscosity":0.1,"time":t}

class SpatialTests(unittest.TestCase):
    def test_references(self):
        for model in ("abc_decay","taylor_green_snapshot","multiscale_snapshot"):
            for n in (16,32):
                with self.subTest(model=model,n=n):
                    r=analyze(config(model,n))
                    self.assertTrue(r["software_checks_passed"],r["checks"])
                    self.assertFalse(r["empirical_validation"])
                    self.assertEqual(r["claim_state"],"UNVERIFIED")
        r=analyze(config("abc_decay",16,2))
        self.assertAlmostEqual(r["diagnostics"]["energy"],1.5*np.exp(-0.4))
        self.assertAlmostEqual(r["diagnostics"]["helicity"],3*np.exp(-0.4))
        r=analyze(config("multiscale_snapshot"))
        self.assertAlmostEqual(r["diagnostics"]["spectrum"][1]["energy"],1.5)
        self.assertAlmostEqual(r["diagnostics"]["spectrum"][3]["energy"],1/6)

    def test_topology(self):
        m=np.zeros((16,16,16),dtype=bool)
        self.assertEqual(topology(m)["euler_characteristic"],0)
        m[0,0,0]=True
        self.assertEqual(topology(m)["euler_characteristic"],1)
        m[-1,0,0]=True
        r=topology(m)
        self.assertEqual(r["face_components"],1)
        self.assertEqual(r["euler_characteristic"],1)
        m[8,8,8]=True
        self.assertEqual(topology(m)["face_components"],2)
        self.assertEqual(topology(m)["euler_characteristic"],2)
        m[:]=True
        self.assertEqual(topology(m)["euler_characteristic"],0)
        self.assertEqual(topology(m)["face_components"],1)
        m[:]=False
        m[:,0,0]=True
        self.assertEqual(topology(m)["euler_characteristic"],0)
        self.assertEqual(topology(m)["face_components"],1)

    def test_replay_and_reject(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"run"
            write(config(),path)
            self.assertTrue(verify(path))
            (path/"report.json").write_text("{}")
            self.assertFalse(verify(path))
        for c in (config(n=128),config("multiscale_snapshot",16,1),
                  {**config(),"amplitude":float("nan")}, {**config(),"grid":True}):
            with self.assertRaises(ValueError):
                analyze(c)
