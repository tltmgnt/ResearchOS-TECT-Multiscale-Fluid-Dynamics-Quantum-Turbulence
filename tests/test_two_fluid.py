import copy
import math
import tempfile
import unittest
from pathlib import Path
from tect_fluids import two_fluid
from tect_fluids.cli import load_config

FIXTURE=Path(__file__).resolve().parents[1]/"examples"/"two_fluid_reference.json"

class TwoFluidTests(unittest.TestCase):
    def test_uniform_counterflow(self):
        c=load_config(FIXTURE)
        c["modes"]=[{"k":0,"normal":1,"superfluid":-0.5}]
        r=two_fluid.analyze(c)
        self.assertTrue(r["software_checks_passed"],r["checks"])
        f=c["normal_fraction"]
        mean=f-(1-f)*0.5
        for row in r["snapshots"]:
            d=1.5*math.exp(-c["drag"]*row["time"]/(f*(1-f)))
            self.assertAlmostEqual(row["mean_momentum"],mean)
            self.assertAlmostEqual(row["modes"][0]["normal_amplitude"],mean+(1-f)*d)
            self.assertAlmostEqual(row["modes"][0]["superfluid_amplitude"],mean-f*d)
            self.assertAlmostEqual(row["relative_velocity_rms"],d)
        self.assertFalse(r["empirical_validation"])

    def test_uncoupled_viscosity(self):
        c=load_config(FIXTURE)
        c["drag"]=0
        c["modes"]=[{"k":2,"normal":0.8,"superfluid":0.6}]
        r=two_fluid.analyze(c)
        self.assertTrue(r["software_checks_passed"],r["checks"])
        for row in r["snapshots"]:
            self.assertAlmostEqual(row["modes"][0]["normal_amplitude"],0.8*math.exp(-4*c["normal_kinematic_viscosity"]*row["time"]))
            self.assertAlmostEqual(row["modes"][0]["superfluid_amplitude"],0.6)
            self.assertAlmostEqual(row["cumulative_friction_loss"],0)

    def test_multiscale_and_conservative_limit(self):
        c=load_config(FIXTURE)
        r=two_fluid.analyze(c)
        self.assertTrue(r["software_checks_passed"],r["checks"])
        self.assertGreater(r["snapshots"][-1]["cumulative_friction_loss"],0)
        self.assertGreater(r["snapshots"][-1]["cumulative_viscous_loss"],0)
        c["drag"]=c["normal_kinematic_viscosity"]=0
        r=two_fluid.analyze(c)
        self.assertTrue(r["software_checks_passed"])
        self.assertAlmostEqual(r["snapshots"][0]["total_kinetic_energy"],r["snapshots"][-1]["total_kinetic_energy"])

    def test_replay_and_rejection(self):
        c=load_config(FIXTURE)
        for key,v in (("normal_fraction",0),("drag",-1),("steps",101),("modes",[])):
            bad=copy.deepcopy(c);bad[key]=v
            with self.assertRaises(ValueError):two_fluid.analyze(bad)
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"bundle"
            two_fluid.write(c,p)
            self.assertTrue(two_fluid.verify(p))
            (p/"report.json").write_text("{}")
            self.assertFalse(two_fluid.verify(p))
