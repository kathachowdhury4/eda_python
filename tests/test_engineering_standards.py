"""Regression tests for production-oriented architectural standards."""
import io,json,logging,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
from fastapi.testclient import TestClient
from eda.errors import ValidationError,UnsupportedError,WorkerError,SolverTimeout,public_error
from eda.observability import LOGGER,JsonFormatter,context,emit,instrument
from eda.patterns import FunctionExecutor,SolverRegistry,ValidationPipeline
from eda.service import Service,execute_worker
from eda.models import MODELS
from eda.web import create_app
class PatternTests(unittest.TestCase):
    def test_registry_strategy(self):
        self.assertIs(SolverRegistry(MODELS).create("D12-F01"),MODELS["D12-F01"])
        with self.assertRaises(UnsupportedError):SolverRegistry({}).create("x")
    def test_pipeline_fail_fast(self):
        calls=[]
        def fail(p):calls.append(1);raise ValidationError("private value")
        def next_(p):calls.append(2)
        with self.assertRaises(ValidationError):ValidationPipeline((fail,next_)).validate({})
        self.assertEqual(calls,[1])
    def test_typed_errors(self):
        self.assertEqual(public_error(SolverTimeout("secret"))["http_status"],504)
        self.assertNotIn("secret",json.dumps(public_error(WorkerError("secret"))))
        self.assertEqual(public_error(RuntimeError())["http_status"],500)
    def test_worker_timeout(self):
        import subprocess
        with patch("eda.service.subprocess.run",side_effect=subprocess.TimeoutExpired("solver",60)):
            with self.assertRaises(SolverTimeout):execute_worker("D12-F01",{})
    def test_worker_invalid_response(self):
        import subprocess
        with patch("eda.service.subprocess.run",return_value=subprocess.CompletedProcess("worker",0,stdout="broken",stderr="")):
            with self.assertRaises(WorkerError):execute_worker("D12-F01",{})
    def test_structured_log_no_secret(self):
        output=io.StringIO();handler=logging.StreamHandler(output);handler.setFormatter(JsonFormatter());old=LOGGER.level;LOGGER.setLevel(logging.DEBUG);LOGGER.addHandler(handler)
        try:
            with context("CORRELATION-123"):
                emit(logging.INFO,"sample",operation="testing",token="secret",allocation_id="EDA-000001")
                @instrument("test_exception")
                def fail():raise RuntimeError("password=SENSITIVE")
                with self.assertRaises(RuntimeError):fail()
            rows=[json.loads(x) for x in output.getvalue().splitlines()]
            self.assertTrue(all(r["correlation_id"]=="CORRELATION-123" for r in rows))
            self.assertNotIn("SENSITIVE",output.getvalue());self.assertNotIn("secret",output.getvalue());self.assertIn("INTERNAL_ERROR",output.getvalue())
        finally:LOGGER.removeHandler(handler);LOGGER.setLevel(old)
class IntegrationStandards(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory();cls.app=create_app(Path(cls.tmp.name)/"standards.db");cls.client=TestClient(cls.app);cls.service=cls.app.state.service
    @classmethod
    def tearDownClass(cls):cls.tmp.cleanup()
    def test_http_correlation_and_schema(self):
        r=self.client.get("/api/health",headers={"X-Correlation-ID":"EDA-TEST-ID"})
        self.assertEqual(r.headers["X-Correlation-ID"],"EDA-TEST-ID")
        r=self.client.post("/api/runs",json={"allocation_id":{"secret":"PRIVATE"}},headers={"X-EDA-Token":self.app.state.local_token})
        self.assertEqual(r.status_code,422);self.assertEqual(r.json()["code"],"INVALID_REQUEST");self.assertNotIn("PRIVATE",r.text)
    def test_injected_executor_and_audit(self):
        executor=FunctionExecutor(lambda f,p:MODELS[f].run(p));s=Service(repository=self.service.catalog,executor=executor)
        with context("AUDIT-TEST"):
            run=s.run(s.catalog.fixture_id("D12-F01"))
        self.assertEqual(run["status"],"succeeded");self.assertEqual(run["context"]["correlation_id"],"AUDIT-TEST")
    def test_failed_run_audit(self):
        def fail(f,p):raise WorkerError("private-db-path")
        s=Service(repository=self.service.catalog,executor=FunctionExecutor(fail));run=s.run(s.catalog.fixture_id("D12-F01"))
        self.assertEqual(run["status"],"failed");self.assertIn("SOLVER_WORKER_FAILED",run["error"]);self.assertNotIn("private-db-path",run["error"])
if __name__=="__main__":unittest.main()
