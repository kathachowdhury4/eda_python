import math,unittest,tempfile,hashlib,json
from pathlib import Path
from eda.cylindrical_mesh import build,reference_geometry,fixture,benchmark,demo
from eda.simulation_project import solve_project
from eda.spec import ValidationError
class Cylinder(unittest.TestCase):
    def test_geometry(self):
        for n in (3,8,16,32,64):
            for r in (0.,.0005):
                for nr in (1,2):
                    with self.subTest(n=n,r=r,nr=nr):
                        R=.002;H=.004;g=build(R,H,n,nr,3,["a","b","a"],r);s=reference_geometry(g,R,H,r)
                        A=n*(R*R-r*r)*math.sin(2*math.pi/n)/2
                        self.assertAlmostEqual(s["mesh_volume_m3"]/ (A*H),1.,places=12)
                        self.assertAlmostEqual(s["boundary_area_m2"]["z_min"]/A,1.,places=12)
                        self.assertAlmostEqual(s["boundary_area_m2"]["outer"]/(2*n*R*math.sin(math.pi/n)*H),1.,places=12)
                        if r:self.assertAlmostEqual(s["boundary_area_m2"]["inner"]/(2*n*r*math.sin(math.pi/n)*H),1.,places=12)
    def test_independent_multiphysics(self):
        for n in (16,32):
            for r in (0.,.0005):
                p=fixture(n=n,r=r);s=solve_project(p);self.assertGreaterEqual(min(x["grade"] for x in benchmark(p,s,.002,.004,r).values()),95.)
    def test_multilayer(self):
        p=fixture(n=16,axial=3);p["imported_mesh"]=build(.002,.004,16,2,3,["solid","other","solid"])
        p["materials"].append({**p["materials"][0],"name":"other","sigma_s_m":40000.})
        s=solve_project(p);A=16*.002**2*math.sin(2*math.pi/16)/2
        expected=.1**2*A/((.004/3)*(2/20000+1/40000))
        self.assertAlmostEqual(s["metrics"]["joule_power_w"]/expected,1.,places=9)
    def test_bad(self):
        for args in ((1.,1.,2,1,1,["a"]),(1.,1.,64,100,100,["a"]*100),(1.,1.,16,1,1,["a"],1.)):
            with self.assertRaises(ValidationError):build(*args)
    def test_step_demo(self):
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)/"demo";r=demo(d,n=16);self.assertGreaterEqual(r["power"]["grade"],95)
            for f,h in json.loads((d/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((d/f).read_bytes()).hexdigest(),h)
