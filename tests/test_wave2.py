"""Additional manufactured-solution, negative, and connected workflow verification."""
import unittest,tempfile,pathlib,copy,math
import numpy as np
from eda.models import MODELS
from eda.spec import ValidationError,UnsupportedError
from eda.projects import Projects,DEFAULT,placement_and_route
from eda.service import Service
from eda.catalog import hash_value
from eda.web import create_app
from fastapi.testclient import TestClient
class AdvancedNumerics(unittest.TestCase):
    def test_nonlinear_homotopies_agree(self):
        v=[MODELS[f].run()["metrics"]["probe_v"] for f in ["D04-F03","D04-F04","D04-F05"]]
        np.testing.assert_allclose(v,[.025*math.log(2)]*3,atol=1e-8)
    def test_nonlinear_zero_bias(self):
        p=copy.deepcopy(MODELS["D04-F03"].defaults["elements"]);p[0]["value"]=0.
        self.assertAlmostEqual(MODELS["D04-F03"].run({"elements":p})["metrics"]["probe_v"],0.)
    def test_drift_zero_field_linear(self):
        r=MODELS["D01-F03"].run({"velocity":0.,"left":1e16,"right":2e16})
        np.testing.assert_allclose(r["series"]["density_m3"],np.linspace(1e16,2e16,31),rtol=1e-10)
    def test_diffusion_pos_conservation(self):
        m=MODELS["D02-F02"];r=m.run();self.assertEqual(r["metrics"]["total_dose"],6.)
        self.assertGreaterEqual(r["metrics"]["min_concentration"],1.)
        with self.assertRaises(ValidationError):m.run({"dt":100.})
    def test_field_transfer_integral(self):
        r=MODELS["D15-F20"].run();np.testing.assert_allclose(r["target_values"],[2,3,4])
    def test_transient_heating(self):
        r=MODELS["D15-F02"].run({"heat":1e8,"steps":10});self.assertGreater(r["metrics"]["final_max_k"],300);self.assertLess(r["metrics"]["max_balance_error_w"],1e-6)
    def test_thermoelastic_free_expansion(self):
        r=MODELS["D15-F14"].run({"boundary_strain":[.0001,.0001,.0001]})
        self.assertLess(abs(r["metrics"]["mean_stress_x_pa"]),1e-4);self.assertGreater(r["metrics"]["max_displacement_m"],0.)
    def test_fdtd_cfl(self):
        r=MODELS["D14-F02"].run({"courant":.7,"steps":13});self.assertLess(r["metrics"]["relative_error"],1e-10)
        with self.assertRaises(ValidationError):MODELS["D14-F02"].run({"courant":1.01})
    def test_four_state(self):
        m=MODELS["D05-F10"];self.assertEqual(m.run({"op":"OR","values":["1","X"]})["metrics"]["output"],"1");self.assertEqual(m.run({"op":"XOR","values":["0","Z"]})["metrics"]["output"],"X")
    def test_sequential_counterexample(self):
        m=MODELS["D16-F11"];r=m.run({"right":{"q0":{"x":["q1",1]},"q1":{"x":["q0",1]}}});self.assertFalse(r["metrics"]["equivalent"]);self.assertEqual(r["counterexample"],["x"])
    def test_csg_difference(self):
        r=MODELS["D18-F04"].run({"operation":"difference"});self.assertAlmostEqual(r["metrics"]["volume_m3"],4e-9,places=14)
    def test_packing_no_overlap(self):
        r=MODELS["D09-F17"].run();a,b=r["positions"]["a"],r["positions"]["b"];self.assertGreaterEqual(abs(a[0]-b[0]),2)
    def test_fpga_pin_no_assignment(self):
        with self.assertRaises(ValidationError):MODELS["D08-F09"].run({"signals":{"a":["P1"],"b":["P1"]}})
    def test_polygon_boolean_area(self):
        self.assertAlmostEqual(MODELS["D18-F02"].run({"operation":"intersection"})["metrics"]["area"],1.)
    def test_route_node_conflicts(self):
        p=placement_and_route(DEFAULT["net"]);nodes={}
        for r in p["routes"]:
            for node in r["points"]:
                if tuple(node) in nodes:self.assertEqual(nodes[tuple(node)],r["source"])
                nodes[tuple(node)]=r["source"]
class ProjectIntegration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory();cls.app=create_app(pathlib.Path(cls.tmp.name)/"p.db");cls.s=cls.app.state.service;cls.pro=Projects(cls.s);cls.client=TestClient(cls.app);cls.auth={"X-EDA-Token":cls.app.state.local_token}
    @classmethod
    def tearDownClass(cls):cls.tmp.cleanup()
    def test_project_revision_and_build(self):
        p=self.pro.create(copy.deepcopy(DEFAULT));d=copy.deepcopy(DEFAULT);d["name"]="Changed design";p2=self.pro.revise(p["project_id"],d,1)
        self.assertEqual(p2["revision"],2);self.assertEqual(self.pro.get(p["project_id"],1)["design"],DEFAULT)
        with self.assertRaises(ValidationError):self.pro.revise(p["project_id"],d,1)
        b=self.pro.build(p["project_id"],2)
        self.assertEqual(b["status"],"completed",b["error"]);e=b["evidence"];s=e["summary"]
        self.assertEqual(len(e["stages"]),8);self.assertAlmostEqual(s["dynamic_power_w"],s["heat_generated_w"],places=10);self.assertEqual(hash_value(e),b["report_hash"])
        for i,x in enumerate(e["stages"]):
            r=self.s.get_run(x["run_id"]);self.assertEqual(r["context"]["upstream_runs"],[y["run_id"] for y in e["stages"][:i]])
            self.assertEqual(hash_value(r["result"]),x["output_hash"])
        self.assertEqual(self.client.get("/build/"+b["id"]).status_code,200)
    def test_api_projects(self):
        self.assertEqual(self.client.get("/projects").status_code,200)
        self.assertEqual(self.client.post("/api/projects",json={"design":DEFAULT}).status_code,403)
        c=self.client.post("/api/projects",headers=self.auth,json={"design":DEFAULT});self.assertEqual(c.status_code,201,c.text);p=c.json()
        self.assertEqual(self.client.get("/api/projects/"+p["project_id"]).status_code,200)
    def test_binding_and_batch(self):
        # EDA-000002 belongs to Poisson nominal-reference allocation slot 2; this is explicit distinct research configuration.
        r=self.s.bind_configuration("EDA-000002",{"rho":0.,"v1":2.},"Alternative zero-space-charge nominal reference with 2 V terminal bias")
        self.assertEqual(r["runtime"]["status"],"bound_exploratory");self.assertIsNone(r["parameter_values"])
        with self.assertRaises(ValidationError):self.s.bind_configuration("EDA-000003",{"rho":0.,"v1":2.},"Duplicate parameters must not create another model")
        r=self.s.run("EDA-000002");self.assertEqual(r["status"],"succeeded");self.assertAlmostEqual(r["result"]["metrics"]["midpoint_v"],1.)
        with self.assertRaises(ValidationError):self.s.run("EDA-000002",{"v1":8.})
        b=self.s.run_batch(["EDA-000002","EDA-000003",self.s.catalog.fixture_id("D04-F01")],2);self.assertEqual(b["succeeded"],2)
        self.assertEqual(self.s.catalog.counts()["bound_exploratory"],1)
        self.assertGreaterEqual(self.s.catalog.search(domain="D01",runnable=True)["total"],2)
if __name__=="__main__":unittest.main(verbosity=2)
