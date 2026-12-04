import copy
import tempfile
import unittest
from pathlib import Path
import numpy as np
from tect_fluids import spatial_rheology as sr
from tect_fluids.cli import load_config

FIXTURE=Path(__file__).resolve().parents[1]/"examples"/"spatial_rheology_reference.json"

class SpatialRheologyTests(unittest.TestCase):
    def test_exact_startup(self):
        c=load_config(FIXTURE)
        c["modes"]=[{"k":1,"amplitude":0.5}]
        c["segments"]=[{"duration":1,"scale":1}]
        r=sr.analyze(c)
        self.assertTrue(r["software_checks_passed"],r["checks"])
        p=r["segments"][0]["profile"]
        L=c["relaxation_time"]
        g=np.asarray(p["shear_rate"])
        e=np.exp(-1/L)
        np.testing.assert_allclose(p["Cxy"],L*g*(1-e),atol=1e-12)
        np.testing.assert_allclose(np.asarray(p["Cxx"])-1,2*(L*g)**2*(1-(1+1/L)*e),atol=1e-12)
        self.assertFalse(r["empirical_validation"])

    def test_reversal_and_relaxation(self):
        c=load_config(FIXTURE)
        for n in (32,64,128):
            c["grid"]=n
            r=sr.analyze(c)
            self.assertTrue(r["software_checks_passed"],r["checks"])
            pre,post=r["segments"][-2:]
            decay=np.exp(-1/c["relaxation_time"])
            np.testing.assert_allclose(post["profile"]["Cxy"],np.asarray(pre["profile"]["Cxy"])*decay)
            self.assertLess(post["mean_normal_stress_difference"],pre["mean_normal_stress_difference"])
            self.assertAlmostEqual(post["work"],0)
            self.assertLess(post["storage_change"],0)
            self.assertEqual(r["claim_state"],"UNVERIFIED")

    def test_invalid_and_replay(self):
        c=load_config(FIXTURE)
        for key,value in (("grid",256),("relaxation_time",0),("modes",[{"k":4,"amplitude":1}]),("segments",[])):
            bad=copy.deepcopy(c)
            bad[key]=value
            with self.assertRaises(ValueError):sr.analyze(bad)
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"bundle"
            sr.write(c,path)
            self.assertTrue(sr.verify(path))
            (path/"report.json").write_text("{}")
            self.assertFalse(sr.verify(path))
