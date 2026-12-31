import unittest,json,tempfile,pathlib,copy
from eda.models import MODELS
from eda.catalog import DATA,Catalog,read
from eda.contracts import contract,validate_record,validate_all,geometry_stub,DEFAULT_3D,dispatch
from eda.campaign import CASES,run_case,RANGES
from eda.spec import ValidationError
from eda.viewer import scene,html_viewer
from eda.service import Service
from fastapi.testclient import TestClient
from eda.web import create_app

class ContractTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.nominals={};cls.sample={}
        with (DATA/"model_configuration_design_trace.jsonl").open() as f:
            for line in f:
                r=json.loads(line)
                if r["profile_id"]=="P01" and r["configuration_slot"]==1:cls.nominals[r["family_id"]]=r
                if r["family_id"] in CASES and r["profile_id"] in RANGES and r["configuration_slot"]==10:cls.sample[(r["family_id"],r["profile_id"])]=r
    def test_all_family_routes(self):
        self.assertEqual(len(self.nominals),400);stubs=0
        for fid,r in self.nominals.items():
            c=contract(r);self.assertEqual(c["contract_validation"],"passed")
            if fid in MODELS:self.assertEqual(c["route_status"],"reference_fixture")
            else:self.assertEqual(c["route_status"],"blocked_missing_solver");stubs+=1
            self.assertEqual(c["qualification"],"not_qualified")
        self.assertEqual(stubs,400-len(MODELS))
    def test_bad_record(self):
        r=copy.deepcopy(next(iter(self.nominals.values())));r["route_label"]="tampered"
        with self.assertRaises(ValidationError):validate_record(r)
    def test_stub_geometry(self):
        p=geometry_stub(DEFAULT_3D);self.assertIsNone(p["scientific_result"]);self.assertIsNone(p["field"]);self.assertEqual(len(p["geometry"]["vertices_m"]),8)
        self.assertEqual(len(p["geometry"]["surface_triangles"]),12);self.assertFalse(p["mesh_plan"]["generated_volume_mesh"])
    def test_bad_mesh_inputs(self):
        for bad in ({"dimensions_m":[-1,1,1]},{"cells":[256,256,256]},{"physics":"unknown"},{"boundary_conditions":[{"face":"zmin","type":"temperature","value":300,"unit":"V"}]}):
            p={**DEFAULT_3D,**bad}
            with self.assertRaises(ValidationError):geometry_stub(p)
    def test_thermal_boundary(self):
        p={**DEFAULT_3D,"physics":"thermal","boundary_conditions":[{"face":"zmin","type":"temperature","value":300,"unit":"K"}]}
        self.assertEqual(geometry_stub(p)["physics"],"thermal")
    def test_parameter_campaign_sample(self):
        self.assertEqual(len(self.sample),len(RANGES)*len(CASES))
        for r in self.sample.values():self.assertTrue(run_case(r)["passed"],r["model_allocation_id"])
    def test_viewer_payload(self):
        r=MODELS["D15-F01"].run();s=scene("Thermal","D15-F01",r,MODELS["D15-F01"].scope);self.assertEqual(len(s["fields"][0]["values"]),len(s["geometry"]["vertices_m"]))
        h=html_viewer([s]);self.assertIn("SECTION",h);self.assertNotIn("/* SCENE_JSON */",h)
        p=scene("preview","stub",geometry_stub(DEFAULT_3D),"no solution",preview=True);self.assertEqual(p["fields"],[]);self.assertEqual(p["metrics"],{})
    def test_allocation_evidence(self):
        with tempfile.TemporaryDirectory() as d:
            p=pathlib.Path(d)/"evidence.jsonl";s=validate_all(p)
            self.assertEqual(s["allocation_contract_passed"],80000);self.assertEqual(s["families_routed"],400)
            self.assertEqual(sum(s["route_counts"].values()),80000)
class DispatchTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory();cls.app=create_app(pathlib.Path(cls.tmp.name)/"test.db");cls.s=cls.app.state.service;cls.client=TestClient(cls.app);cls.auth={"X-EDA-Token":cls.app.state.local_token}
    @classmethod
    def tearDownClass(cls):cls.tmp.cleanup()
    def test_stub_and_preview_endpoint(self):
        stub=next(f for f in read("family_detailed_design.json") if f["family_id"] not in MODELS)
        aid=self.s.catalog.search(query=stub["family_id"],limit=1)["items"][0]["id"]
        r=dispatch(self.s,aid);self.assertEqual(r["status"],"blocked_missing_solver");self.assertIsNone(r["solver_run"])
        self.assertEqual(self.client.get("/api/contracts/"+aid).status_code,200)
        self.assertEqual(self.client.post("/api/contracts/"+aid+"/dispatch",json={"preview":DEFAULT_3D}).status_code,403)
        r=self.client.post("/api/contracts/"+aid+"/dispatch",json={"preview":DEFAULT_3D},headers=self.auth);self.assertEqual(r.status_code,200);self.assertEqual(r.json()["preview"]["status"],"geometry_preview_only")
    def test_linked_viewer_endpoint(self):
        r=self.s.run(self.s.catalog.fixture_id("D15-F01"));self.assertEqual(r["status"],"succeeded")
        h=self.client.get("/run/"+r["id"]+"/viewer");self.assertEqual(h.status_code,200);self.assertIn("3D Simulation Explorer",h.text)
        self.assertIn("Interactive 3D",self.client.get("/run/"+r["id"]).text)
