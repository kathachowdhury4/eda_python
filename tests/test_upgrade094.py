"""U094 enterprise architecture conformance and fault-injection checks."""
import asyncio
import io
import inspect
import json
import logging
import os
import subprocess
import sys
import tempfile
import threading
import unittest
from pathlib import Path
from unittest.mock import patch
from eda.architecture import OperationRegistry,PublicOperationPolicy,run_cli
from eda.artifacts import LocalArtifactStore,staged_directory,digest
from eda.errors import ValidationError,UnsupportedError,IntegrityError,PersistenceError,public_error
from eda.observability import (LOGGER,JsonFormatter,context,emit,instrument,contextual_target,
                                correlation_id,configure_logging)
from eda.patterns import SolverRegistry,FunctionExecutor,ValidationPipeline
from eda.quality_gate import audit,compare
from eda.upgrade083.project import dispatch
from eda.upgrade081.runtime import Journal,RuntimeEngine
from eda.upgrade093.workflow import run as conformal
from eda.upgrade093.distributed import collective
from eda.repositories import SQLiteRunLedger,RunStart

class Capture:
    def __enter__(self):
        self.level=LOGGER.level;LOGGER.setLevel(logging.DEBUG)
        self.out=io.StringIO();self.handler=logging.StreamHandler(self.out);self.handler.setFormatter(JsonFormatter());LOGGER.addHandler(self.handler);return self
    def __exit__(self,*args):
        LOGGER.removeHandler(self.handler);LOGGER.setLevel(self.level)
    def rows(self):return [json.loads(x) for x in self.out.getvalue().splitlines()]

class Test094(unittest.TestCase):
    def test_registry_immutable_strategy(self):
        source={'x':lambda n: n+1}
        reg=OperationRegistry(source);source['x']=lambda n:n-1
        self.assertEqual(reg.execute('x',{'n':7}),8)
        with self.assertRaises(TypeError):reg.operations['x']=lambda:0
        with self.assertRaises(UnsupportedError):reg.execute('bad',{})
        with self.assertRaises(ValidationError):reg.execute('x',{'missing':2})
        def faulty(n):raise TypeError("internal numerical fault")
        with self.assertRaises(TypeError):OperationRegistry({'y':faulty}).execute('y',{'n':2})
    def test_custom_policy_and_project_injection(self):
        reg=OperationRegistry({'fake':lambda value: {'value':value}})
        self.assertEqual(dispatch({'kind':'fake','parameters':{'value':7}},registry=reg),{'value':7})
        with self.assertRaises(ValidationError):reg.execute('fake',{'_secret':2})
        r=OperationRegistry({'x':lambda _value:_value},PublicOperationPolicy(allow_private=True))
        self.assertEqual(r.execute('x',{'_value':3}),3)
    def test_nested_spans_and_signature(self):
        @instrument("child")
        def child(x:int)->int:return x+1
        @instrument("parent")
        def parent(x):return child(x)*2
        self.assertEqual(str(inspect.signature(child)),"(x: int) -> int")
        with Capture() as cap:
            with context("TRACE-094","RUN-094"):
                self.assertEqual(parent(3),8)
        rows=cap.rows();self.assertTrue(all(x['correlation_id']=="TRACE-094" for x in rows))
        starts={r['operation']:r for r in rows if r['event']=='operation_started'}
        self.assertEqual(starts['child']['parent_span_id'],starts['parent']['span_id'])
        self.assertNotEqual(starts['child']['span_id'],starts['parent']['span_id'])
        self.assertEqual(correlation_id(),"")
    def test_async_exception_and_redaction(self):
        @instrument("async_test")
        async def fn():raise RuntimeError("PRIVATE-CAD-PATH")
        with Capture() as cap:
            with self.assertRaises(RuntimeError):asyncio.run(fn())
            emit(logging.INFO,"sample",duration_ms=float('nan'),token="PRIVATE-TOKEN",status="arbitrary-secret")
        raw=cap.out.getvalue();self.assertNotIn("PRIVATE",raw);self.assertNotIn("arbitrary-secret",raw)
        self.assertTrue(any(x['event']=="operation_failed" for x in cap.rows()))
    def test_context_thread(self):
        values=[]
        with context("THREAD-094","RUN-094"):
            t=threading.Thread(target=contextual_target(lambda:values.append(correlation_id())))
            t.start();t.join()
        self.assertEqual(values,["THREAD-094"])
    def test_logging_sink_failure_isolated(self):
        class Bad(logging.Handler):
            def emit(self,record):raise OSError("private sink failure")
        h=Bad();LOGGER.addHandler(h);old=LOGGER.level;LOGGER.setLevel(logging.INFO)
        try:
            @instrument("test_sink")
            def f():return 5
            self.assertEqual(f(),5)
        finally:LOGGER.removeHandler(h);LOGGER.setLevel(old)
    def test_mpi_rank_sink_separate(self):
        with tempfile.TemporaryDirectory() as d,patch.dict(os.environ,{"OMPI_COMM_WORLD_RANK":"3"}):
            path=Path(d)/"eda.log";old=LOGGER.level
            try:
                configure_logging("INFO",path)
                emit(logging.INFO,"rank_event",count=5)
                f=Path(str(path)+".rank00003")
                self.assertTrue(f.exists());self.assertEqual(json.loads(f.read_text().splitlines()[-1])['rank'],3)
            finally:
                for h in list(LOGGER.handlers):
                    if getattr(h,'eda_managed',False):LOGGER.removeHandler(h);h.close()
                LOGGER.setLevel(old)
    def test_cli_error_and_exit(self):
        def f():raise ValidationError("SECRET_INPUT")
        p=subprocess.run([sys.executable,"-m","eda.upgrade093.cli","project","/missing-private-file","/tmp/never-produced-u094"],
                         capture_output=True,text=True)
        self.assertNotEqual(p.returncode,0);self.assertNotIn("Traceback",p.stderr);self.assertNotIn("missing-private-file",p.stderr)
        result=json.loads(p.stderr.strip().splitlines()[-1]);self.assertIn("code",result)
    def test_atomic_artifacts_and_rollback(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);dest=root/'run'
            with self.assertRaises(ValueError):
                with staged_directory(dest) as stage:
                    LocalArtifactStore(stage).write_json('a.json',{'a':1})
                    raise ValueError("fault")
            self.assertFalse(dest.exists());self.assertEqual(list(root.iterdir()),[])
            with staged_directory(dest) as stage:
                store=LocalArtifactStore(stage);store.write_bytes('field.bin',b'123')
                with self.assertRaises(ValidationError):store.write_bytes('../escape',b'x')
                with self.assertRaises(IntegrityError):store.verify('field.bin','wrong')
                store.verify('field.bin',digest(stage/'field.bin'))
            self.assertEqual((dest/'field.bin').read_bytes(),b'123')
            with self.assertRaises(FileExistsError):
                with staged_directory(dest):pass
            self.assertEqual((dest/'field.bin').read_bytes(),b'123')
    def test_pipeline_dependency_and_rollback(self):
        def fail(**kw):raise RuntimeError("private geometry")
        with tempfile.TemporaryDirectory() as d:
            dest=Path(d)/"result"
            with self.assertRaises(RuntimeError):conformal({'geometry':{},'physics':{}},dest,mesher=fail)
            self.assertFalse(dest.exists())
    def test_runtime_failure_no_leak(self):
        def fail(p,emit,check):raise RuntimeError("CREDENTIAL-123")
        with tempfile.TemporaryDirectory() as d,Capture() as cap:
            journal=Journal(Path(d)/'run',{'engine':'fake','parameters':{}},registry={'fake':RuntimeEngine(lambda p:None,fail)})
            out=journal.run()
            self.assertEqual(out['status'],'failed');self.assertIn('INTERNAL_ERROR',out['error'])
            self.assertNotIn('CREDENTIAL',json.dumps(out));self.assertNotIn('CREDENTIAL',cap.out.getvalue())
    def test_distributed_failure_safe_phases(self):
        class FakeComm:
            rank=0
            def allgather(self,x):return [x]
        def fail():raise RuntimeError("secret-location")
        with Capture() as cap:
            with self.assertRaises(Exception) as loc:collective(FakeComm(),fail)
            self.assertNotIn("secret-location",str(loc.exception))
            self.assertNotIn("secret-location",cap.out.getvalue())
    def test_ledger_state_machine(self):
        import sqlite3
        from contextlib import contextmanager
        class DB:
            def __init__(self,p):self.p=p
            @contextmanager
            def conn(self):
                c=sqlite3.connect(self.p)
                try:
                    with c:yield c
                finally:c.close()
        with tempfile.TemporaryDirectory() as d:
            db=DB(Path(d)/'runs.db')
            with db.conn() as conn:
                conn.executescript("CREATE TABLE runs(id TEXT PRIMARY KEY, allocation_id TEXT, family TEXT, status TEXT, params TEXT, input_hash TEXT, created TEXT, solver_revision TEXT, kind TEXT, context TEXT, finished TEXT, result TEXT, output_hash TEXT, error TEXT); CREATE TABLE audit(at TEXT,event TEXT,object_id TEXT,details TEXT);")
            ledger=SQLiteRunLedger(db);ledger.begin(RunStart('a','b','f',{},'hash','r','fixture',{}))
            ledger.succeed('a',{},'hash2','trace')
            with self.assertRaises(PersistenceError):ledger.fail('a','overwrite')
            with db.conn() as conn:
                self.assertEqual(conn.execute("SELECT status FROM runs").fetchone()[0],'succeeded')
                self.assertEqual(conn.execute("SELECT count(*) FROM audit").fetchone()[0],2)
    def test_quality_gate_full_tree(self):
        r=audit(Path('eda'));self.assertGreaterEqual(r['files'],973);self.assertEqual(r['compiled_files'],r['files'])
        base=json.loads(Path('data/quality_baseline_u094.json').read_text())
        result=compare(r,base);self.assertTrue(result['passed'],result)
    def test_quality_gate_detects_defect(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);(root/'bad.py').write_text("def execute(x=[]):\n    try: return eval('1')\n    except: return 0\n")
            result=compare(audit(root),{'risk':{}})
            self.assertFalse(result['passed']);self.assertEqual({x['rule'] for x in result['new_high_risk']},{'bare_except','mutable_default','dynamic_execution'})
            self.assertEqual(len(result['unobserved_entry_boundaries']),1)

if __name__=="__main__":unittest.main()
