import math
import tempfile
import unittest
from pathlib import Path
import numpy as np
from tect_fluids import thermal_two_fluid as tf
from tect_fluids.cli import load_config

FIXTURE=Path(__file__).resolve().parents[1]/"examples"/"thermal_two_fluid_reference.json"

class ThermalTwoFluidTests(unittest.TestCase):
    def test_heating_and_entropy(self):
        c=load_config(FIXTURE)
        r=tf.evolve(c)
        self.assertTrue(r["software_checks_passed"],r["checks"])
        a,b=r["snapshots"][0],r["snapshots"][-1]
        self.assertGreater(b["temperature"],a["temperature"])
        self.assertGreater(b["normal_fraction"],a["normal_fraction"])
        self.assertGreater(b["entropy_increase"],0)
        self.assertGreater(b["integrated_viscous_heating"],0)
        self.assertGreater(b["integrated_friction_heating"],0)
        self.assertAlmostEqual(b["entropy_increase"],c["heat_capacity"]*math.log(b["temperature"]/a["temperature"]))
        self.assertAlmostEqual(b["mean_momentum"],a["mean_momentum"],places=12)
        self.assertFalse(r["empirical_validation"])

    def test_nondissipative_limit(self):
        c=load_config(FIXTURE)
        r=tf.evolve(dict(c,drag=0,normal_kinematic_viscosity=0))
        self.assertTrue(r["software_checks_passed"],r["checks"])
        a,b=r["snapshots"][0],r["snapshots"][-1]
        self.assertEqual(a["temperature"],b["temperature"])
        self.assertEqual(b["entropy_increase"],0)
        self.assertEqual(a["modes"],b["modes"])

    def test_uniform_counterflow_analytic_time_relation(self):
        # p=1 gives f=T; for one zero mode q²=q0²-2cv(T-T0).
        # Integrate dt/dT=cv*T*(1-T)/(drag*q²) analytically.
        c=load_config(FIXTURE)
        c.update(fraction_exponent=1,normal_kinematic_viscosity=0,
                 modes=[{"k":0,"normal":.5,"superfluid":-.3}])
        r=tf.evolve(c)
        self.assertTrue(r["software_checks_passed"],r["checks"])
        a,b=r["snapshots"][0],r["snapshots"][-1]
        cv=c["heat_capacity"];T0=a["temperature"];T=b["temperature"]
        q0=a["modes"][0]["mass_weighted_relative_amplitude"]
        H=T0+q0*q0/(2*cv)
        # T(1-T)/(H-T) = T+H-1+H(1-H)/(H-T)
        elapsed=((T*T-T0*T0)/2+(H-1)*(T-T0)+H*(1-H)*math.log((H-T0)/(H-T)))/(2*c["drag"])
        self.assertAlmostEqual(elapsed,b["time"],places=7)
        self.assertAlmostEqual(b["modes"][0]["mass_weighted_relative_amplitude"]**2,
                               q0*q0-2*cv*(T-T0),places=9)

    def test_refinement(self):
        c=load_config(FIXTURE)
        ys=[]
        for dt,steps in ((.02,20),(.01,40),(.005,80)):
            r,y=tf.solve(dict(c,dt=dt,steps=steps,sample_every=steps))
            self.assertTrue(r["software_checks_passed"],r["checks"])
            ys.append(y)
        self.assertLess(np.linalg.norm(ys[1]-ys[2]),np.linalg.norm(ys[0]-ys[1])/8)
        self.assertLess(np.linalg.norm(ys[1]-ys[2]),1e-7)

    def test_rejection_and_replay(self):
        c=load_config(FIXTURE)
        for k,v in (("initial_temperature",1),("heat_capacity",0),("drag",-1),("steps",101)):
            with self.assertRaises(ValueError):tf.evolve(dict(c,**{k:v}))
        model=tf.ThermalModel(c)
        y=model.y0.copy();y[0]=.99
        with self.assertRaises(ArithmeticError):model.fields(y)
        with tempfile.TemporaryDirectory() as d:
            out=Path(d)/"bundle"
            tf.write(c,out)
            self.assertTrue(tf.verify(out))
            (out/"report.json").write_text("{}")
            self.assertFalse(tf.verify(out))
