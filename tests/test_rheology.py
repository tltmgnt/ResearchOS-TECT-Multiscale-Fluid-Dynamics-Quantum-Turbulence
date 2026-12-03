import math
import tempfile
from pathlib import Path
import unittest
from tect_fluids.rheology import analyze,validate,write,verify
from tect_fluids.cli import load_config

def fixture():
    return load_config(Path(__file__).resolve().parents[1]/"examples"/"rheology_reference.json")

class RheologyTests(unittest.TestCase):
    def test_reference_and_relaxation(self):
        r=analyze(fixture());self.assertTrue(r["software_checks_passed"],r["checks"])
        rows=r["history"];m=r["config"]["maxwell"]
        first=rows[0];second=rows[1]
        self.assertAlmostEqual(first["polymer_stress_end"],m["polymer_viscosity"]*first["shear_rate"]*(1-math.exp(-first["duration"]/m["relaxation_time"])))
        self.assertAlmostEqual(second["polymer_stress_end"],first["polymer_stress_end"]*math.exp(-second["duration"]/m["relaxation_time"]))
        self.assertEqual(second["segment_work"],0)
        self.assertLess(second["storage_change"],0)
        self.assertAlmostEqual(second["segment_dissipation"],-second["storage_change"])
        self.assertFalse(r["empirical_validation"])
    def test_thinning_thickening(self):
        c=fixture()
        c["shear_rates"]=[0,.1,.5,-.5]
        a=analyze(c)["constitutive"]
        self.assertGreater(a[0]["carreau_viscosity"],a[2]["carreau_viscosity"])
        self.assertAlmostEqual(a[2]["carreau_stress"],-a[3]["carreau_stress"])
        c["carreau"]["index"]=1.5
        b=analyze(c)["constitutive"]
        self.assertLess(b[0]["carreau_viscosity"],b[2]["carreau_viscosity"])
        c["carreau"]["index"]=1
        self.assertTrue(all(x["carreau_viscosity"]==c["carreau"]["eta_zero"] for x in analyze(c)["constitutive"]))
    def test_oscillatory(self):
        c=fixture();c["frequencies"]=[1/c["maxwell"]["relaxation_time"]]
        r=analyze(c)["oscillatory"][0];m=c["maxwell"]
        G=m["polymer_viscosity"]/m["relaxation_time"]
        self.assertAlmostEqual(r["storage_modulus"],G/2)
        self.assertAlmostEqual(r["loss_modulus"],G/2+m["solvent_viscosity"]/m["relaxation_time"])
    def test_reversal_balance(self):
        c=fixture();c["segments"]=[{"duration":.2,"shear_rate":.5},{"duration":.2,"shear_rate":-.5},{"duration":1,"shear_rate":0}]
        r=analyze(c);self.assertTrue(r["software_checks_passed"],r["checks"])
        self.assertLess(r["history"][1]["polymer_stress_end"],0)
    def test_invalid(self):
        for name,value in (("newtonian_viscosity",True),("shear_rates",[float("nan")]),("frequencies",[0]),("segments",[{"duration":5,"shear_rate":.5}])):
            c=fixture();c[name]=value
            with self.subTest(name=name),self.assertRaises(ValueError):validate(c)
    def test_bundle(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/"r"
            write(fixture(),out);self.assertTrue(verify(out))
            (out/"report.json").write_text("{}")
            self.assertFalse(verify(out))
