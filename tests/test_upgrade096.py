"""U096 numerical references, failure gates and integrated transport."""
from __future__ import annotations
import json
from pathlib import Path
import tempfile
import unittest
import numpy as np
from scipy.sparse import diags,kron,eye
from scipy.sparse.linalg import spsolve
from eda.upgrade096 import circuit,timing,routing,maxwell,electrothermal,hpc,qualification,workflow,cad
from eda.errors import ValidationError

class Test096(unittest.TestCase):
    def test_rc_second_order(self: Test096) -> None:
        self.assertTrue(qualification.rc_benchmark()["passed"])

    def test_rc_breakpoint_rejection(self: Test096) -> None:
        spec=qualification.rc_spec();spec["elements"][0]["waveform"].insert(1,[.123,.2])
        with self.assertRaises(ValidationError):
            circuit.bdf2(spec,1.,20)

    def test_timing(self: Test096) -> None:
        self.assertTrue(qualification.timing_benchmark()["passed"])

    def test_timing_cycle(self: Test096) -> None:
        f=qualification.timing_fixture()
        f["edges"].append(dict(source="t",target="s",delay={"fast":[1.,1.],"slow":[2.,2.]}))
        with self.assertRaises(ValidationError):
            timing.multicorner(**f)

    def test_timing_violation(self: Test096) -> None:
        f=qualification.timing_fixture();f["endpoints"]["t"]["period"]=1.
        self.assertEqual(timing.multicorner(**f)["status"],"VIOLATIONS")

    def test_route(self: Test096) -> None:
        self.assertTrue(qualification.routing_benchmark()["passed"])

    def test_routing_blocked(self: Test096) -> None:
        f=qualification.routing_fixture();f["shape"][0]=1
        r=routing.route(**f)
        self.assertEqual(r["status"],"BLOCKED");self.assertEqual(r["routes"],{})

    def test_drc_corruption(self: Test096) -> None:
        rules={"a":((0,0,0),(0,0,2))}
        errors=routing.verify((1,3,3),{(0,0,1)},rules,{"a":[(0,0,0),(0,0,1),(0,0,2)]},1)
        self.assertTrue(errors)

    def test_maxwell_refinement(self: Test096) -> None:
        self.assertTrue(qualification.maxwell_benchmark()["passed"])

    def test_maxwell_conductive_loss(self: Test096) -> None:
        r=maxwell.cavity([12,12,12],[.01]*3,200,sigma=.1)
        self.assertLess(r["energy_j"][-1],r["energy_j"][0]*.2)

    def test_maxwell_cfl_guard(self: Test096) -> None:
        with self.assertRaises(ValidationError):
            maxwell.cavity([8]*3,[1.]*3,cfl=1.1)

    def test_transient_fem(self: Test096) -> None:
        self.assertTrue(qualification.thermal_benchmark()["passed"])

    def test_thermal_material_array(self: Test096) -> None:
        f=qualification.thermal_fixture();n=len(f["tetrahedra"])
        f["sigma"]=[2.]*n;f["capacity"]=[4.]*n
        f["conductivity"]=[1.]*n;f["alpha"]=[.01]*n
        result=electrothermal.transient(**f)
        self.assertLess(result["history"][-1]["energy_relative_error"],1e-6)

    def test_thermal_unanchored(self: Test096) -> None:
        f=qualification.thermal_fixture();f["thermal_bc"]=[]
        with self.assertRaises(ValidationError):
            electrothermal.transient(**f)

    def test_native_cad_pipeline(self: Test096) -> None:
        geo={"size":[1.]*3,"regions":[{"material":1,"solid":{"kind":"box","center":[.5]*3,
             "rotation":np.eye(3).tolist(),"half_size":[.5]*3}}],"mesh_size":.4}
        result=cad.electrothermal_cad(geo,{"1":{"sigma":2.,"conductivity":1.,"capacity":4.,"alpha":0.}},
            [{"axis":0,"coordinate":0.,"value":0.},{"axis":0,"coordinate":1.,"value":1.}],
            [{"axis":2,"coordinate":0.,"value":300.}],{"steps":2})
        self.assertGreater(result["cells"],20)
        self.assertAlmostEqual(result["history"][-1]["joule_power_w"],2.,places=7)
        self.assertLess(result["history"][-1]["energy_relative_error"],1e-6)

    def test_matrixfree(self: Test096) -> None:
        self.assertTrue(qualification.hpc_benchmark()["passed"])

    def test_matrixfree_sparse_reference(self: Test096) -> None:
        n=7;rhs=np.random.default_rng(96).normal(size=(n,n,n))
        d=diags([-np.ones(n-1),2*np.ones(n),-np.ones(n-1)],[-1,0,1])
        i=eye(n);k=(n+1)**2
        matrix=k*(kron(kron(d,i),i)+2*kron(kron(i,d),i)+3*kron(kron(i,i),d))
        expected=spsolve(matrix.tocsr(),rhs.ravel()).reshape(rhs.shape)
        result=hpc.poisson([n]*3,[1.,2.,3.],rhs=rhs.tolist(),return_field=True)
        self.assertEqual(result["status"],"PASS")
        self.assertLess(np.linalg.norm(np.array(result["field"])-expected)/np.linalg.norm(expected),1e-8)

    def test_hpc_memory_guard(self: Test096) -> None:
        with self.assertRaises(ValidationError):
            hpc.poisson([128]*3,[1.]*3,memory_budget_mb=1)

    def test_cuda_optional(self: Test096) -> None:
        try:
            import cupy
            if cupy.cuda.runtime.getDeviceCount()==0:
                self.skipTest("CUDA device unavailable")
        except ImportError:
            self.skipTest("CuPy not installed")
        result=hpc.poisson([20]*3,[1.,2.,3.],backend="cuda")
        self.assertEqual(result["backend"],"cuda");self.assertLess(result["relative_residual"],1e-8)

    def test_workflow_fail_closed(self: Test096) -> None:
        self.assertTrue(qualification.workflow_benchmark()["passed"])

    def test_workflow_unknown(self: Test096) -> None:
        with self.assertRaises(ValidationError):
            workflow.execute("nonexistent",{})

    def test_workflow_comparator_path(self: Test096) -> None:
        with self.assertRaises(ValidationError):
            workflow.compare({"x":[1]},workflow.Reference(("x",2),1.,.01,0.,"Fixture"))

    def test_qualification_all_areas(self: Test096) -> None:
        r=qualification.run()
        self.assertEqual(r["passed_areas"],8,r)
        self.assertFalse(r["industry_qualification"])
        json.dumps(r,allow_nan=False)

    def test_web_api(self: Test096) -> None:
        from fastapi.testclient import TestClient
        from eda.web import create_app
        with tempfile.TemporaryDirectory() as d:
            app=create_app(Path(d)/"catalog.db",configure_logs=False)
            client=TestClient(app)
            body={"domain":"digital","parameters":qualification.timing_fixture()}
            self.assertEqual(client.post("/api/u096/project",json=body).status_code,403)
            response=client.post("/api/u096/project",json=body,headers={"X-EDA-Token":app.state.local_token})
            self.assertEqual(response.status_code,200,response.text)
            self.assertEqual(response.json()["status"],"EXECUTED_UNQUALIFIED")
            self.assertIn("electrothermal",client.get("/api/u096/operations").json())
