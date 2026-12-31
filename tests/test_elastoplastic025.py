import copy,unittest,tempfile,json,hashlib
from pathlib import Path
import numpy as np
from eda.simulation_project import DEFAULT
from eda.elastoplastic_project import solve,return_map
from eda.engineering_project import execute
from eda.spec import ValidationError
def fixture():
    p=copy.deepcopy(DEFAULT);p["mesh"]=[2,2,3];p["analytic_reference"]=False;p["layers"][0].update(young_pa=1e8,poisson=.25)
    d={"yield_pa":{"Conductive solid":2e5},"hardening_pa":{"Conductive solid":1e7},"prescribed_displacement_m":{"x_min":[0.,None,None],"x_max":[0.,None,None],"y_min":[None,0.,None],"y_max":[None,0.,None],"z_max":[None,None,2e-5]},"load_factors":[0.,.1,.5,1.,.5,0.,-.5,-1.,0.],"max_iterations":30,"relative_tolerance":1e-8,"analytic_confined_reference":True}
    return p,d
class Elastoplastic(unittest.TestCase):
    def test_consistent_tangent(self):
        e=np.array([[.01,-.002,.001,.002,0.,.001]]);ep=np.zeros_like(e);k=np.zeros(1);args=(ep,k,np.array([4e7]),np.array([1e8]),np.array([2e5]),np.array([1e7]))
        _,D,_,_,_=return_map(e,*args);h=1e-8
        for j in range(6):
            delta=np.eye(6)[j][None,:]*h
            ds=(return_map(e+delta,*args)[0]-return_map(e-delta,*args)[0])/(2*h)
            np.testing.assert_allclose(ds[0],D[0,:,j],rtol=1e-6,atol=.1)
    def test_cyclic_reference(self):
        p,d=fixture();s=solve(p,d);h=s["history"]
        self.assertGreater(min(x["reference_grade"] for x in h),99.99)
        self.assertEqual(h[1]["max_equivalent_plastic_strain"],0.)
        self.assertGreater(h[3]["max_equivalent_plastic_strain"],0.)
        self.assertGreater(h[-1]["plastic_dissipation_j"],h[3]["plastic_dissipation_j"])
        self.assertTrue(all(a["max_equivalent_plastic_strain"]<=b["max_equivalent_plastic_strain"]+1e-12 for a,b in zip(h,h[1:])))
    def test_invalid_and_export(self):
        p,d=fixture()
        with self.assertRaises(ValidationError):solve(p,{**d,"hardening_pa":{"Conductive solid":-1}})
        with tempfile.TemporaryDirectory() as tmp:
            dest=Path(tmp)/"run";execute({"geometry":{"kind":"embedded"},"project":p,"analysis":"elastoplastic","controls":d},dest)
            for f,h in json.loads((dest/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((dest/f).read_bytes()).hexdigest(),h)
