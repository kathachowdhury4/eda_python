from pathlib import Path
import tempfile,unittest
from fastapi.testclient import TestClient
from eda.web import create_app
class CompactResearchWeb(unittest.TestCase):
    def test_explicit_authorized_routes(self):
        with tempfile.TemporaryDirectory() as d:
            app=create_app(Path(d)/"research.db");client=TestClient(app);auth={"X-EDA-Token":app.state.local_token}
            self.assertEqual(client.get("/api/compact-research/inventory").json()["research_cases"],180000)
            self.assertEqual(client.get("/api/compact-research/D03-F04/1").status_code,200)
            self.assertEqual(client.post("/api/compact-research/D03-F04/1/solve").status_code,403)
            self.assertTrue(client.post("/api/compact-research/D03-F04/1/validate",headers=auth).json()["passed"])
            req={"supply_v":1.,"load_ohm":1000.}
            self.assertEqual(client.post("/api/compact-research/D03-F11/load-line",json=req).status_code,403)
            res=client.post("/api/compact-research/D03-F11/load-line",headers=auth,json=req)
            self.assertEqual(res.status_code,200,res.text)
            self.assertEqual(client.get("/api/family-grid/summary").json()["missing_exact_solver_families"],18)
