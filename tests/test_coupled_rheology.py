import tempfile
import unittest
from pathlib import Path
import numpy as np
from tect_fluids import coupled_rheology as cr
from tect_fluids.cli import load_config

FIXTURE=Path(__file__).resolve().parents[1]/"examples"/"coupled_rheology_reference.json"

class CoupledRheologyTests(unittest.TestCase):
    def test_coupled_energy_and_feedback(self):
        c=load_config(FIXTURE)
        r,u,b=cr.solve(c)
        self.assertTrue(r["software_checks_passed"],r["checks"])
        last=r["snapshots"][-1]
        self.assertGreater(last["elastic_free_energy"],0)
        self.assertGreater(last["stress_feedback_rms"],0)
        self.assertGreater(last["integrated_elastic_exchange"],0)
        self.assertFalse(r["empirical_validation"])
        self.assertEqual(r["claim_state"],"UNVERIFIED")
        np.testing.assert_allclose(b,b.swapaxes(0,1),atol=1e-14)
        uncoupled=cr.evolve(dict(c,polymer_viscosity=0))
        self.assertGreater(uncoupled["snapshots"][-1]["kinetic_energy"],last["kinetic_energy"])

    def test_shear_linear_subsystem(self):
        c=load_config(FIXTURE)
        c["initial_field"]="shear"
        r,u,b=cr.solve(c)
        self.assertTrue(r["software_checks_passed"],r["checks"])
        # Shear amplitude and Cxy amplitude form a closed linear subsystem.
        L=c["relaxation_time"]
        A=np.array([[-c["solvent_viscosity"],-c["polymer_viscosity"]/L],[1,-1/L]])
        w,Q=np.linalg.eig(A)
        exact=(Q@(np.exp(w*c["dt"]*c["steps"])*np.linalg.solve(Q,[.25,0]))).real
        self.assertAlmostEqual(float(-2*u[0,0,1].imag),exact[0],places=8)
        self.assertAlmostEqual(float(2*b[0,1,0,1].real),exact[1],places=8)

    def test_newtonian_limit(self):
        c=load_config(FIXTURE)
        for field in ("shear","taylor_green"):
            r=cr.evolve(dict(c,polymer_viscosity=0,initial_field=field))
            self.assertTrue(r["software_checks_passed"],r["checks"])
            self.assertTrue(r["checks"]["newtonian_limit"])
            self.assertEqual(r["snapshots"][-1]["elastic_free_energy"],0)

    def test_refinement(self):
        c=load_config(FIXTURE)
        fields=[]
        for dt,steps in ((.02,10),(.01,20),(.005,40)):
            r,u,b=cr.solve(dict(c,dt=dt,steps=steps,sample_every=steps))
            self.assertTrue(r["software_checks_passed"],r["checks"])
            fields.append(np.concatenate([u.ravel(),b.ravel()]))
        coarse=np.linalg.norm(fields[0]-fields[1])
        fine=np.linalg.norm(fields[1]-fields[2])
        self.assertLess(fine,coarse/4)
        self.assertLess(fine,1e-7)
        r,u,b=cr.solve(dict(c,grid=32))
        self.assertTrue(r["software_checks_passed"],r["checks"])
        _,v,d=cr.solve(c)
        for low,high in ((v,u),(d,b)):
            a=np.fft.ifft2(low,axes=(-2,-1),norm="forward").real
            z=np.fft.ifft2(high,axes=(-2,-1),norm="forward").real[...,::2,::2]
            self.assertLess(float(np.sqrt(np.mean((a-z)**2))),1e-5)

    def test_rejection_and_replay(self):
        c=load_config(FIXTURE)
        for k,v in (("grid",64),("dt",0),("polymer_viscosity",-1),("relaxation_time",0)):
            with self.assertRaises(ValueError):cr.evolve(dict(c,**{k:v}))
        m=cr.Model(c)
        u,b=m.initial(c["initial_field"])
        b[0,0,0,0]=-2
        with self.assertRaises(ArithmeticError):m.fields(u,b)
        with tempfile.TemporaryDirectory() as d:
            out=Path(d)/"bundle"
            cr.write(c,out)
            self.assertTrue(cr.verify(out))
            (out/"report.json").write_text("{}")
            self.assertFalse(cr.verify(out))
