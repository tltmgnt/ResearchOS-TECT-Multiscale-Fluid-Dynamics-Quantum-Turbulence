import copy
import tempfile
import unittest
from pathlib import Path
import numpy as np
from tect_fluids import navier_stokes3d as ns
from tect_fluids.cli import load_config

FIXTURE=Path(__file__).resolve().parents[1]/"examples"/"navier_stokes3d_reference.json"

class NavierStokes3DTests(unittest.TestCase):
    def test_abc_decay(self):
        c=load_config(FIXTURE)
        c["initial_field"]="abc"
        r,u=ns.solve(c)
        self.assertTrue(r["software_checks_passed"],r["checks"])
        self.assertAlmostEqual(r["snapshots"][-1]["energy"],1.5*np.exp(-2*c["viscosity"]*0.2),places=8)
        self.assertFalse(r["empirical_validation"])

    def test_taylor_green_transfer(self):
        c=load_config(FIXTURE)
        r=ns.evolve(c)
        self.assertTrue(r["software_checks_passed"],r["checks"])
        last=r["snapshots"][-1]
        self.assertGreater(abs(last["vortex_stretching"]),1e-9)
        self.assertGreater(max(abs(s["nonlinear_transfer"]) for s in last["shells"]),1e-9)
        self.assertAlmostEqual(last["shells"][-1]["outward_flux"],0,places=10)
        self.assertEqual(r["claim_state"],"UNVERIFIED")

    def test_temporal_refinement(self):
        c=load_config(FIXTURE)
        solutions=[]
        for dt,steps in ((.02,6),(.01,12),(.005,24)):
            r,u=ns.solve(dict(c,dt=dt,steps=steps,sample_every=steps))
            self.assertTrue(r["software_checks_passed"],r["checks"])
            solutions.append(u)
        coarse=np.linalg.norm(solutions[0]-solutions[1])
        fine=np.linalg.norm(solutions[1]-solutions[2])
        self.assertGreater(coarse,8*fine)
        self.assertLess(fine,1e-7)

    def test_spatial_refinement(self):
        c=load_config(FIXTURE)
        r,a=ns.solve(dict(c,grid=16,steps=8,sample_every=8))
        s,b=ns.solve(dict(c,grid=32,steps=8,sample_every=8))
        self.assertTrue(r["software_checks_passed"],r["checks"])
        self.assertTrue(s["software_checks_passed"],s["checks"])
        v16=np.fft.ifftn(a,axes=(-3,-2,-1),norm="forward").real
        v32=np.fft.ifftn(b,axes=(-3,-2,-1),norm="forward").real[:,::2,::2,::2]
        self.assertLess(float(np.sqrt(np.mean((v16-v32)**2))),1e-4)

    def test_invalid_and_replay(self):
        c=load_config(FIXTURE)
        for key,val in (("grid",64),("dt",0),("steps",101),("initial_field","arbitrary")):
            bad=copy.deepcopy(c);bad[key]=val
            with self.assertRaises(ValueError):ns.evolve(bad)
        with tempfile.TemporaryDirectory() as d:
            out=Path(d)/"bundle"
            ns.write(c,out)
            self.assertTrue(ns.verify(out))
            (out/"report.json").write_text("{}")
            self.assertFalse(ns.verify(out))
