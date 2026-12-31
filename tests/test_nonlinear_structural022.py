import copy,hashlib,json,tempfile,unittest
from pathlib import Path
from xml.etree import ElementTree as ET
import numpy as np
from eda.simulation_project import DEFAULT
from eda.nonlinear_structural_project import constitutive,solve_nonlinear,write_project
from eda.project_benchmark020 import GEOMETRY,parameters
from eda.orthogonal_mesh import build
from eda.spec import ValidationError

def fixture(pressure=2e7):
    p=copy.deepcopy(DEFAULT);p.update(mesh=[2,2,2],analytic_reference=False,traction_pa={"z_max":[0.,0.,pressure]});p["layers"][0].update(young_pa=1e8,poisson=0.)
    d={"load_steps":5,"max_iterations":20,"relative_force_tolerance":1e-8,"prescribed_displacement_m":{},"analytic_uniaxial_reference":True}
    return p,d
class NonlinearStructural(unittest.TestCase):
    def test_constitutive_tangent(self):
        F=np.array([[[1.12,.05,.02],[.01,.91,.04],[.03,-.01,1.06]]]);mu=np.array([2.3]);lam=np.array([4.1])
        J,W,P,A=constitutive(F,mu,lam,True)
        for k in range(3):
            for L in range(3):
                x=F.copy();y=F.copy();h=1e-6;x[0,k,L]+=h;y[0,k,L]-=h
                _,Wx,Px,_=constitutive(x,mu,lam);_,Wy,Py,_=constitutive(y,mu,lam)
                np.testing.assert_allclose((Px-Py)/(2*h),A[:,:,:,k,L],rtol=1e-7,atol=1e-8)
                self.assertAlmostEqual(float((Wx-Wy)[0]/(2*h)),float(P[0,k,L]),places=7)
    def test_tension_compression(self):
        for force in (2e7,-2e7):
            with self.subTest(force=force):
                p,d=fixture(force);s=solve_nonlinear(p,d)
                self.assertGreater(min(x["grade"] for x in s["analytic_references"].values()),99.99)
                self.assertAlmostEqual(s["metrics"]["max_von_mises_pa"],abs(force),delta=.01)
                self.assertLess(s["metrics"]["force_imbalance_n"],1e-7)
                self.assertTrue(all(x["min_jacobian"]>0 for x in s["history"]))
    def test_zero(self):
        p,d=fixture(0.);s=solve_nonlinear(p,d)
        self.assertTrue(s["analytic_references"]["displacement"]["zero_gate_pass"])
        self.assertEqual(s["metrics"]["max_displacement_m"],0.)
    def test_displacement(self):
        p,d=fixture();p["traction_pa"]={};d["analytic_uniaxial_reference"]=False;d["prescribed_displacement_m"]={"z_max":[None,None,.0004]}
        s=solve_nonlinear(p,d);self.assertAlmostEqual(s["metrics"]["max_displacement_m"],.0004,places=10)
        self.assertAlmostEqual(s["metrics"]["minimum_deformation_jacobian"],1.2,places=8)
        self.assertAlmostEqual(s["metrics"]["max_von_mises_pa"],5e7*(1.2-1/1.2),delta=.01)
    def test_heterogeneous_import(self):
        g=copy.deepcopy(GEOMETRY);g["max_cell_m"]=.001;g["boxes"][1]["material"]="other"
        p=parameters(build(g));p["materials"][0].update(young_pa=1e8,poisson=.2);p["materials"].append({**p["materials"][0],"name":"other","young_pa":2e8})
        p["traction_pa"]={"z_max":[0.,0.,1e6]};_,d=fixture();d["analytic_uniaxial_reference"]=False
        s=solve_nonlinear(p,d);self.assertEqual(set(s["material_ids"]),{0,1});self.assertGreater(s["metrics"]["max_displacement_m"],0.)
    def test_invalid(self):
        p,d=fixture()
        for bad in ({"load_steps":0},{"max_iterations":2,"relative_force_tolerance":1e-10},{"prescribed_displacement_m":{"z_max":[0,0,1]}}):
            with self.subTest(bad=bad),self.assertRaises(ValidationError):solve_nonlinear(p,{**d,**bad})
        q=copy.deepcopy(p);q["layers"][0]["poisson"]=-.1
        with self.assertRaises(ValidationError):solve_nonlinear(q,d)
        F=np.array([np.diag([1.,1.,-1.])])
        with self.assertRaises(ValidationError):constitutive(F,np.ones(1),np.zeros(1))
    def test_export(self):
        p,d=fixture()
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/"out";s=write_project(p,d,out)
            for name,h in json.loads((out/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((out/name).read_bytes()).hexdigest(),h)
            node=ET.parse(out/"deformed.vtu").find(".//Piece");self.assertEqual(int(node.attrib["NumberOfCells"]),s["metrics"]["tetrahedra"])
            self.assertIn("Deformed",(out/"viewer.html").read_text())
if __name__=="__main__":unittest.main()
