"""Reference, numerical, failure-path, provenance, and HTTP integration tests."""
import unittest,tempfile,pathlib,json,hashlib,struct,os
import numpy as np
from eda.models import MODELS
from eda.catalog import Catalog,DATA,hash_value,read
from eda.spec import ValidationError,UnsupportedError
from eda.service import Service
from eda.digital import NET
from eda.geometry import mesh,thermal
from eda.visuals import render,stl
from eda.ai import local_generate
from eda.web import create_app
from fastapi.testclient import TestClient

class FamilyReferenceTests(unittest.TestCase):pass
def make_case(fid):
    def test(self):
        r=MODELS[fid].check();self.assertTrue(r["passed"],r["errors"])
    return test
for fid in sorted(MODELS):setattr(FamilyReferenceTests,"test_"+fid.replace("-","_"),make_case(fid))

class ScientificTests(unittest.TestCase):
    def test_poisson_uniform_linear(self):
        r=MODELS["D01-F01"].run({"rho":0.,"v1":2.});np.testing.assert_allclose(r["series"]["potential_v"],np.linspace(0,2,51),rtol=1e-10,atol=1e-12)
    def test_poisson_negative_permittivity(self):
        with self.assertRaises(ValidationError):MODELS["D01-F01"].run({"epsilon":-1.})
    def test_nonlinear_mos_cutoff(self):
        self.assertEqual(MODELS["D03-F08"].run({"vgs":.1})["metrics"]["drain_a"],0)
    def test_mna_floating_rejected(self):
        with self.assertRaises(ValidationError):MODELS["D04-F01"].run({"elements":[{"type":"R","a":"a","b":"b","value":100.},{"type":"I","a":"0","b":"a","value":1.}],"probe":"a"})
    def test_rc_convergence(self):
        exact=1-np.exp(-1)
        coarse=MODELS["D04-F06"].run({"dt":.0001,"steps":10})["metrics"]["final_v"]
        fine=MODELS["D04-F06"].run({"dt":.00001,"steps":100})["metrics"]["final_v"]
        self.assertLess(abs(fine-exact),abs(coarse-exact));self.assertLess(abs(fine-exact),.002)
    def test_rtl_reset_priority(self):
        r=MODELS["D05-F15"].run({"initial":8,"inputs":[3],"enables":[True],"resets":[True]});self.assertEqual(r["metrics"]["final"],0)
    def test_cycle_rejected(self):
        n={"inputs":["a"],"gates":[{"id":"y","op":"NOT","args":["y"]}],"outputs":["y"]}
        with self.assertRaises(ValidationError):MODELS["D05-F11"].run({"net":n,"values":{"a":1}})
    def test_combinational_counterexample(self):
        other={"inputs":["a","b","c"],"gates":[{"id":"y","op":"AND","args":["a","b","c"]}],"outputs":["y"]}
        self.assertFalse(MODELS["D16-F10"].run({"right":other})["metrics"]["equivalent"])
    def test_queue_unstable_rejected(self):
        with self.assertRaises(ValidationError):MODELS["D06-F02"].run({"arrival":6.})
    def test_routing_unreachable(self):
        with self.assertRaises(ValidationError):MODELS["D10-F02"].run({"rows":3,"cols":3,"start":[0,0],"goal":[2,2],"blocked":[[1,0],[1,1],[1,2]]})
    def test_routing_algorithms_agree(self):
        self.assertEqual(MODELS["D10-F02"].run()["metrics"]["length"],MODELS["D10-F01"].run()["metrics"]["length"])
    def test_setup_failure(self):self.assertFalse(MODELS["D11-F02"].run({"arrival":12.})["metrics"]["passes"])
    def test_nldm_extrapolation_rejected(self):
        with self.assertRaises(ValidationError):MODELS["D11-F08"].run({"query":[99.,3.]})
    def test_thermal_uniform_linear_field(self):
        m=MODELS["D15-F01"];r=m.run({"layers":[{"name":"L","thickness":.002,"conductivity":10.}]})
        v=np.array(r["geometry"]["vertices_m"]);T=np.array(r["field"]["nodal_values"])
        np.testing.assert_allclose(T,300+40*v[:,2]/.002,atol=1e-8);self.assertLess(r["metrics"]["balance_error_w"],1e-8)
    def test_thermal_nonzero_heat_energy(self):
        r=MODELS["D15-F01"].run({"heat":1e8,"hot":300.});m=r["metrics"]
        self.assertGreater(m["max_temperature_k"],300);self.assertAlmostEqual(m["generated_w"],20,places=8)
        self.assertAlmostEqual(m["hot_face_input_w"]+m["cold_face_input_w"]+m["generated_w"],0,places=7)
    def test_thermal_mesh_refine_reference(self):
        r=MODELS["D15-F01"].run({"nx":5,"ny":5,"nz_per_layer":3})
        self.assertAlmostEqual(r["metrics"]["interface_temperature_k"],326.6666666667,places=7)
    def test_electrothermal_instability_rejected(self):
        with self.assertRaises(ValidationError):MODELS["D15-F19"].run({"i":10.})
    def test_geometry_volume_and_surface(self):
        r=MODELS["D18-F07"].run();g=r["geometry"];data=stl(r);self.assertEqual(len(data),84+50*len(g["surface_triangles"]))
        self.assertAlmostEqual(r["metrics"]["volume_m3"],2e-7,places=13);self.assertEqual(struct.unpack("<I",data[80:84])[0],len(g["surface_triangles"]))
    def test_ml_group_overlap_rejected(self):
        with self.assertRaises(ValidationError):MODELS["D19-F01"].run({"groups":["a"]*6})
    def test_unknown_parameters_rejected(self):
        with self.assertRaises(ValidationError):MODELS["D04-F01"].run({"fabricate":1})
    def test_nan_rejected(self):
        with self.assertRaises(ValidationError):MODELS["D01-F01"].run({"rho":float("nan")})
    def test_llm_citation_gate(self):
        src=[{"id":"FR-D15-01","text":"Proposed thermal design"}]
        def good(endpoint,body):return b'{"response":"Proposed design [FR-D15-01]"}'
        def bad(endpoint,body):return b'{"response":"Unsupported [FR-FAKE-01]"}'
        out=local_generate("what",src,"http://127.0.0.1:11434/api/generate","mock-model",good)
        self.assertEqual(out["status"],"generated_unverified")
        with self.assertRaises(ValidationError):local_generate("what",src,"http://127.0.0.1:11434/api/generate","mock-model",bad)
        with self.assertRaises(ValidationError):local_generate("what",src,"http://example.com/api/generate","mock-model",good)

class IntegrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp=tempfile.TemporaryDirectory();cls.app=create_app(pathlib.Path(cls.temp.name)/"test.db");cls.s=cls.app.state.service;cls.client=TestClient(cls.app);cls.auth={"X-EDA-Token":cls.app.state.local_token}
    @classmethod
    def tearDownClass(cls):cls.temp.cleanup()
    def test_baseline_registry(self):
        c=self.s.catalog.counts();self.assertEqual(c["allocations"],80000);self.assertEqual(c["families"],400);self.assertEqual(c["runnable_fixtures"],len(MODELS));self.assertEqual(c["qualified"],0)
        self.assertEqual(len(self.s.catalog.requirements()),340);self.assertEqual(len(c["by_domain"]),20)
        with self.s.catalog.conn() as db:
            self.assertEqual(db.execute("SELECT count(DISTINCT id) FROM models").fetchone()[0],80000)
            self.assertEqual(db.execute("SELECT count(*) FROM fixtures f JOIN models m USING(id) WHERE m.profile='P01' AND m.slot=1").fetchone()[0],len(MODELS))
    def test_source_brd_integrity(self):
        m=read("manifest.json")
        for name,expected in m["files"].items():
            if (DATA/name).exists():
                h=hashlib.sha256()
                with (DATA/name).open("rb") as f:
                    for chunk in iter(lambda:f.read(1024*1024),b""):h.update(chunk)
                self.assertEqual(h.hexdigest(),expected,name)
    def test_unbound_never_runs(self):
        self.assertEqual(self.s.catalog.get("EDA-000002")["runtime"]["status"],"allocated_not_runnable")
        with self.assertRaises(UnsupportedError):self.s.run("EDA-000002")
    def test_run_audit_and_hash(self):
        id=self.s.catalog.fixture_id("D04-F01");r=self.s.run(id)
        self.assertEqual(r["status"],"succeeded",r["error"]);self.assertEqual(r["output_hash"],hash_value(r["result"]))
        self.assertEqual(r["kind"],"reference_fixture")
        with self.s.catalog.conn() as db:self.assertEqual(db.execute("SELECT count(*) FROM audit WHERE object_id=?",(r["id"],)).fetchone()[0],2)
    def test_run_exploratory(self):
        r=self.s.run(self.s.catalog.fixture_id("D03-F01"),{"v":0.})
        self.assertEqual(r["kind"],"exploratory_parameters");self.assertEqual(r["result"]["metrics"]["current_a"],0.);self.assertEqual(self.s.catalog.get(r["allocation_id"])["parameter_values"],None)
    def test_failure_stored(self):
        r=self.s.run(self.s.catalog.fixture_id("D01-F01"),{"epsilon":-1.});self.assertEqual(r["status"],"failed");self.assertIsNone(r["result"])
    def test_approval_required_replay_rejected(self):
        p=self.s.make_plan("dc circuit")
        with self.assertRaises(ValidationError):self.s.approve_execute(p["id"],p["plan_hash"],False)
        with self.assertRaises(ValidationError):self.s.approve_execute(p["id"],"tampered",True)
        r=self.s.approve_execute(p["id"],p["plan_hash"],True);self.assertEqual(r["status"],"completed")
        run=self.s.get_run(r["run_id"]);self.assertEqual(run["context"]["agent_plan"],p["id"])
        with self.assertRaises(ValidationError):self.s.approve_execute(p["id"],p["plan_hash"],True)
    def test_retrieval(self):
        r=self.s.ask("tetrahedral thermal simulation");self.assertEqual(r["status"],"retrieved_only");self.assertGreater(len(r["sources"]),0)
    def test_http_pages_and_auth(self):
        for url in ["/","/catalog?runnable=1","/trace?q=thermal","/assistant","/api/health","/api/summary","/openapi.json"]:
            self.assertEqual(self.client.get(url).status_code,200,url)
        id=self.s.catalog.fixture_id("D15-F01");self.assertEqual(self.client.post("/api/runs",json={"allocation_id":id}).status_code,403)
        response=self.client.post("/api/runs",headers=self.auth,json={"allocation_id":id});self.assertEqual(response.status_code,201)
        run=response.json();self.assertEqual(run["status"],"succeeded",run.get("error"));rid=run["id"]
        self.assertEqual(self.client.get("/run/"+rid).status_code,200)
        png=self.client.get(f"/run/{rid}/plot.png");self.assertEqual(png.status_code,200);self.assertEqual(png.content[:8],b"\x89PNG\r\n\x1a\n")
        self.assertEqual(self.client.get(f"/run/{rid}/mesh.stl").status_code,200)
        self.assertEqual(self.client.get("/").headers["content-type"].split(";")[0],"text/html")
    def test_http_plan_and_form(self):
        p=self.client.post("/api/plans",headers=self.auth,json={"task":"dc circuit"});self.assertEqual(p.status_code,201)
        pid=p.json()["id"]
        self.assertEqual(self.client.post(f"/api/plans/{pid}/approve",headers=self.auth,json={"plan_hash":"tampered","confirm":True}).status_code,422)
        r=self.client.post(f"/api/plans/{pid}/approve",headers=self.auth,json={"plan_hash":p.json()["plan_hash"],"confirm":True})
        self.assertEqual(r.json()["status"],"completed")
        id=self.s.catalog.fixture_id("D03-F01")
        response=self.client.post("/simulate/"+id,data={"token":self.app.state.local_token,"params":"{}"},follow_redirects=False);self.assertEqual(response.status_code,303)
    def test_http_host_rejected(self):
        self.assertEqual(self.client.get("/",headers={"Host":"malicious.example"}).status_code,400)
if __name__=="__main__":unittest.main(verbosity=2)
