"""U097 deeper capability, numerical reference and failure cases."""
from __future__ import annotations
import json
from pathlib import Path
import tempfile
import unittest
import numpy as np
from eda.errors import ValidationError
from eda.upgrade097 import circuit,timing,pcb,em,field,multiphysics,qualification,workflow
from eda.upgrade096.qualification import rc_spec,routing_fixture

class Test097(unittest.TestCase):
    def test_adaptive_circuit(self: Test097) -> None:
        self.assertTrue(qualification.circuit_case()["passed"])

    def test_adaptive_breakpoints(self: Test097) -> None:
        spec=rc_spec();spec["elements"][0]["waveform"].insert(1,[.123,.3])
        r=circuit.adaptive(spec,1.,.2)
        self.assertIn(.123,[row["time_s"] for row in r["rows"]])
        self.assertEqual(r["rows"][-1]["time_s"],1.)

    def test_adaptive_budget(self: Test097) -> None:
        with self.assertRaises(ValidationError):
            circuit.adaptive(rc_spec(),1.,.2,rtol=1e-8,max_steps=2)

    def test_clock_domain_constraints(self: Test097) -> None:
        self.assertTrue(qualification.timing_case()["passed"])

    def test_false_path_explicit(self: Test097) -> None:
        f=qualification.timing_fixture();f["exceptions"]=[{"launch":"s","endpoint":"t","kind":"false_path"}]
        r=timing.clocked(**f)
        self.assertEqual(r["status"],"NO_TIMED_PATHS");self.assertEqual(len(r["explicit_false_paths"]),2)

    def test_routing_optimization(self: Test097) -> None:
        self.assertTrue(qualification.pcb_case()["passed"])

    def test_routing_blocked(self: Test097) -> None:
        f=routing_fixture();f["shape"][0]=1
        r=pcb.optimize(**f)
        self.assertEqual(r["status"],"BLOCKED");self.assertFalse(r["routes"])

    def test_driven_em_conservation(self: Test097) -> None:
        self.assertTrue(qualification.em_case()["passed"])

    def test_em_material_guard(self: Test097) -> None:
        f=qualification.em_fixture();f["epsilon_r"]=.1
        with self.assertRaises(ValidationError):
            em.driven(**f)

    def test_em_probe_bounds(self: Test097) -> None:
        f=qualification.em_fixture();f["probes"][0]["index"]=[99,0,0]
        with self.assertRaises(ValidationError):
            em.driven(**f)

    def test_variable_coefficient_sparse_reference(self: Test097) -> None:
        self.assertTrue(qualification.field_case()["passed"])

    def test_variable_field_nonconvergence(self: Test097) -> None:
        rng=np.random.default_rng(1);r=field.solve([8]*3,rng.uniform(1,100,(8,8,8)).tolist(),rng.random((8,8,8)).tolist(),max_iterations=1)
        self.assertEqual(r["status"],"NOT_CONVERGED")

    def test_variable_field_conductivity_guard(self: Test097) -> None:
        with self.assertRaises(ValidationError):
            field.solve([8]*3,0.,np.ones((8,8,8)).tolist())

    def test_variable_field_cuda(self: Test097) -> None:
        try:
            import cupy
            if cupy.cuda.runtime.getDeviceCount()==0:
                self.skipTest("CUDA device unavailable")
        except ImportError:
            self.skipTest("CuPy unavailable")
        shape=[8]*3
        r=field.solve(shape,2.,np.ones(shape).tolist(),backend="cuda")
        self.assertEqual(r["status"],"PASS");self.assertEqual(r["backend"],"cuda")

    def test_thermomechanical_expansion(self: Test097) -> None:
        self.assertTrue(qualification.multiphysics_case()["passed"])

    def test_thermomechanical_rigid_motion_guard(self: Test097) -> None:
        f=qualification.multiphysics_fixture();f["mechanical"]["dirichlet"]=[]
        with self.assertRaises(ValidationError):
            multiphysics.solve(**f)

    def test_workflow_reference_rejection(self: Test097) -> None:
        self.assertTrue(qualification.workflow_case()["passed"])

    def test_qualification(self: Test097) -> None:
        r=qualification.run()
        self.assertEqual(r["passed_areas"],8,r)
        json.dumps(r,allow_nan=False)

    def test_web_api(self: Test097) -> None:
        from fastapi.testclient import TestClient
        from eda.web import create_app
        with tempfile.TemporaryDirectory() as d:
            app=create_app(Path(d)/"eda.sqlite",configure_logs=False);client=TestClient(app)
            f=qualification.timing_fixture()
            r=client.post("/api/u097/project",json={"domain":"digital","parameters":f},headers={"X-EDA-Token":app.state.local_token})
            self.assertEqual(r.status_code,200,r.text)
            self.assertEqual(r.json()["status"],"REJECTED")
            self.assertIn("multiphysics",client.get("/api/u097/operations").json())

    def test_3d_viewer_payload(self: Test097) -> None:
        from eda.viewer import html_viewer
        result=multiphysics.solve(**qualification.multiphysics_fixture())
        scenes=multiphysics.scenes(result)
        self.assertEqual(len(scenes),3)
        self.assertEqual(scenes[0]["fields"][0]["values"],result["electrothermal"]["voltage_v"])
        self.assertIn("Transient temperature",html_viewer(scenes))
