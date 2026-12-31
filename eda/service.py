"""Audited local run service, bounded subprocesses, immutable approval and reference-vs-exploratory results."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import json,os,sys,subprocess,uuid,datetime,hmac,logging
from contextvars import copy_context
from .errors import SolverTimeout,WorkerError,public_error
from .observability import instrument,context,correlation_id,emit
from .patterns import FunctionExecutor,SolverRegistry,OUTPUT_PIPELINE,ModelRepository,SolverExecutor
from .repositories import SQLiteRunLedger,RunLedger,RunStart,now,audit
from .catalog import Catalog,ROOT,hash_value,canonical
from .models import MODELS
from .spec import require,ValidationError,UnsupportedError
from .ai import plan as select_plan,policy,retrieve,local_generate
from . import __version__ as VERSION
def uid() -> '_EDAAny':return uuid.uuid4().hex
@instrument("worker_adapter")
def execute_worker(fid: '_EDAAny',params: '_EDAAny') -> '_EDAAny':
    env={k:v for k,v in os.environ.items() if k in ("PATH","SYSTEMROOT","WINDIR","HOME","USERPROFILE","TMP","TEMP","TMPDIR","LD_LIBRARY_PATH","LANG","LC_ALL","VIRTUAL_ENV","CONDA_PREFIX")}
    env.update({"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1","MKL_NUM_THREADS":"1","PYTHONNOUSERSITE":"1"})
    env["EDA_CORRELATION_ID"]=correlation_id()
    try:
        p=subprocess.run([sys.executable,"-m","eda.worker"],cwd=ROOT,input=canonical({"family":fid,"params":params}),capture_output=True,text=True,timeout=60,env=env)
    except subprocess.TimeoutExpired as exc:raise SolverTimeout("Worker time limit") from exc
    # Re-emit bounded, allowlisted worker metadata into the parent sink.
    for line in p.stderr.splitlines()[-100:]:
        try:record=json.loads(line)
        except (ValueError,TypeError):continue
        event=record.get("event")
        if event in ("worker_started","worker_finished","worker_failed"):
            emit(logging.ERROR if event=="worker_failed" else logging.INFO,event,family=fid,status=record.get("status","unknown"),error_code=record.get("error_code","none"))
    if p.returncode!=0:raise WorkerError("Worker process exit")
    try:d=json.loads(p.stdout)
    except json.JSONDecodeError as exc:raise WorkerError("Malformed worker output") from exc
    if d.get("ok") is not True:
        if d.get("code")=="INVALID_INPUT":raise ValidationError(d.get("error","Input rejected"))
        if d.get("code")=="UNSUPPORTED_CONFIGURATION":raise UnsupportedError(d.get("error","Unsupported input"))
        raise WorkerError("Worker reported failure")
    emit(logging.INFO,"worker_completed",family=fid,status="succeeded")
    return OUTPUT_PIPELINE.validate(d["result"])
class Service:
    def __init__(self: 'Service',path: '_EDAAny'=None,*,repository:ModelRepository|None=None,executor:SolverExecutor|None=None,ledger:RunLedger|None=None) -> None:
        self.catalog=repository if repository is not None else Catalog(path)
        self.executor=executor if executor is not None else FunctionExecutor(execute_worker)
        self.registry=SolverRegistry(MODELS)
        self.ledger=ledger if ledger is not None else SQLiteRunLedger(self.catalog)
    @instrument("service_run")
    def run(self: 'Service',id: '_EDAAny',overrides: '_EDAAny'=None,context: '_EDAAny'=None) -> '_EDAAny':
        record=self.catalog.get(id);fid=record["family_id"]
        if record["runtime"]["status"] not in ("reference_fixture","bound_exploratory"):raise UnsupportedError("Unbound or stale allocation: not runnable; no fabricated fallback")
        m=self.registry.create(fid)
        if record["runtime"]["status"]=="bound_exploratory":
            params=record["runtime"]["parameters"];require(overrides is None or m.parameters(overrides)==params,"Bound allocation parameters are immutable");kind="bound_exploratory"
        else:params=m.parameters(overrides);kind="reference_fixture" if params==m.defaults else "exploratory_parameters"
        payload={"family":fid,"params":params,"revision":VERSION,"allocation_id":id};ih=hash_value(payload);job=uid();context=dict(context or {});context["correlation_id"]=correlation_id()
        self.ledger.begin(RunStart(job,id,fid,params,ih,VERSION,kind,context))
        emit(logging.INFO,"solver_run_started",run_id=job,allocation_id=id,family=fid)
        try:
            r=self.executor.execute(fid,params);oh=hash_value(r)
        except (Exception,KeyboardInterrupt) as e:
            problem=public_error(e);message=problem["code"]+": "+problem["error"]
            self.ledger.fail(job,message)
            emit(logging.ERROR,"solver_run_failed",allocation_id=id,family=fid,run_id=job,error_code=problem["code"])
            if isinstance(e,KeyboardInterrupt):raise
        else:
            # Persistence failure is not a solver failure; never overwrite a committed success.
            self.ledger.succeed(job,r,oh,correlation_id())
            emit(logging.INFO,"solver_run_succeeded",run_id=job,allocation_id=id,family=fid)
        return self.get_run(job)
    @instrument("service_bind_configuration")
    def bind_configuration(self: 'Service',id: '_EDAAny',parameters: '_EDAAny',reason: '_EDAAny') -> '_EDAAny':
        record=self.catalog.get(id);fid=record["family_id"];require(record["runtime"]["status"]=="allocated_not_runnable" and fid in MODELS,"Only unbound allocations of implemented families can be bound")
        require(isinstance(reason,str) and 12<=len(reason)<=1000,"Provide explicit admissibility rationale for the original allocation profile")
        m=self.registry.create(fid);params=m.parameters(parameters);require(params!=m.defaults,"Configuration must differ from nominal fixture")
        ph=hash_value(params);out=self.executor.execute(fid,params);vh=hash_value(out)
        with self.catalog.conn() as db:
            db.execute("BEGIN IMMEDIATE")
            require(db.execute("SELECT count(*) FROM bindings WHERE id=? OR (family=? AND param_hash=?)",(id,fid,ph)).fetchone()[0]==0,"Duplicate allocation or family parameters")
            db.execute("INSERT INTO bindings VALUES(?,?,?,?,?,?,?,?)",(id,fid,canonical(params),ph,VERSION,reason,vh,now()))
            audit(db,"configuration_bound",id,{"parameter_hash":ph,"validation_output_hash":vh,"qualification":"not_qualified","profile":record["profile_id"]})
        return self.catalog.get(id)
    @instrument("service_run_batch")
    def run_batch(self: 'Service',ids: '_EDAAny',workers: 'int'=2) -> 'dict[str, _EDAAny]':
        from concurrent.futures import ThreadPoolExecutor
        require(isinstance(ids,list) and 1<=len(ids)<=64 and len(set(ids))==len(ids) and type(workers)is int and 1<=workers<=4,"Batch limit 1–64 unique allocation IDs / 1–4 workers")
        def one(id: '_EDAAny') -> 'dict[_EDAAny, _EDAAny] | dict[str, _EDAAny] | None':
            try:return {"allocation_id":id,"run":self.run(id)}
            except Exception as e:_eda_handled_error(e);return {"allocation_id":id,**public_error(e)}
        contexts=[copy_context() for _ in ids]
        with ThreadPoolExecutor(max_workers=workers) as pool:items=list(pool.map(lambda pair:pair[0].run(one,pair[1]),zip(contexts,ids)))
        return {"count":len(items),"succeeded":sum("run" in v and v["run"]["status"]=="succeeded" for v in items),"results":items}
    def get_run(self: 'Service',job: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        with self.catalog.conn() as db:r=db.execute("SELECT * FROM runs WHERE id=?",(job,)).fetchone()
        if not r:raise KeyError("Unknown run")
        d=dict(r)
        for k in ("params","result","context"):
            if d[k] is not None:d[k]=json.loads(d[k])
        d["qualification"]="not_qualified";d["source_design"]=self.catalog.get(d["allocation_id"])["design_id"]
        return d
    def list_runs(self: 'Service',limit: 'int'=50) -> 'list[_EDAAny]':
        with self.catalog.conn() as db:return [dict(r) for r in db.execute("SELECT id,allocation_id,family,status,kind,created,finished FROM runs ORDER BY created DESC LIMIT ?",(max(1,min(limit,100)),))]
    @instrument("service_make_plan")
    def make_plan(self: 'Service',task: '_EDAAny',overrides: '_EDAAny'=None) -> '_EDAAny':
        fid=select_plan(task)["metrics"]["selected_family"];m=self.registry.create(fid);p=m.parameters(overrides);id=self.catalog.fixture_id(fid)
        plan={"task":task,"family":fid,"allocation_id":id,"parameters":p,"steps":["Validate parameters","Run bounded solver","Record result"],"tool":"solver.run","revision":VERSION,"qualification":"not_qualified"}
        ph=hash_value(plan);pid=uid()
        with self.catalog.conn() as db:
            db.execute("INSERT INTO plans(id,created,plan,plan_hash,status) VALUES (?,?,?,?,?)",(pid,now(),canonical(plan),ph,"pending_approval"))
            audit(db,"plan_created",pid,{"plan_hash":ph})
        return self.get_plan(pid)
    def get_plan(self: 'Service',pid: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        with self.catalog.conn() as db:r=db.execute("SELECT * FROM plans WHERE id=?",(pid,)).fetchone()
        if not r:raise KeyError("Unknown plan")
        d=dict(r);d["plan"]=json.loads(d["plan"]);return d
    @instrument("service_approve_execute")
    def approve_execute(self: 'Service',pid: '_EDAAny',submitted_hash: '_EDAAny',confirm: '_EDAAny') -> '_EDAAny':
        require(confirm is True,"Explicit approval required")
        with self.catalog.conn() as db:
            db.execute("BEGIN IMMEDIATE");row=db.execute("SELECT * FROM plans WHERE id=?",(pid,)).fetchone()
            if not row:raise KeyError("Unknown plan")
            d=dict(row);p=json.loads(d["plan"])
            require(d["status"]=="pending_approval","Plan already acted on")
            require(isinstance(submitted_hash,str) and hmac.compare_digest(d["plan_hash"],submitted_hash) and hash_value(p)==submitted_hash,"Plan hash mismatch")
            require(p["revision"]==VERSION,"Plan solver revision changed; create a new plan")
            require(p["tool"]=="solver.run" and p["family"] in MODELS and p["family"]==self.catalog.get(p["allocation_id"])["family_id"],"Tool or allocation is not allowlisted")
            require(policy("approved",d["plan_hash"],submitted_hash,True)["metrics"]["allowed"],"Policy rejected")
            db.execute("UPDATE plans SET status='executing',approval=? WHERE id=?",(now(),pid));audit(db,"plan_approved",pid,{"plan_hash":submitted_hash})
        try:
            r=self.run(p["allocation_id"],p["parameters"],context={"agent_plan":pid,"approval_hash":submitted_hash})
            status="completed" if r["status"]=="succeeded" else "failed";job=r["id"]
        except Exception as exc:
            problem=public_error(exc);emit(logging.ERROR,"plan_execution_failed",error_code=problem["code"],error_type=type(exc).__name__)
            status="failed";job=None
        with self.catalog.conn() as db:
            db.execute("UPDATE plans SET status=?,run_id=? WHERE id=?",(status,job,pid));audit(db,"plan_finished",pid,{"status":status,"run_id":job})
        return self.get_plan(pid)
    @instrument("service_ask")
    def ask(self: 'Service',query: '_EDAAny',generate: 'bool'=False,transport: '_EDAAny'=None) -> '_EDAAny':
        docs=retrieve(query,self.catalog.documents())
        if generate:return local_generate(query,docs,transport=transport)
        return {"status":"retrieved_only","query":query,"sources":docs,"warning":"No generative model called. BRD and design records are planning evidence, not implementation evidence."}
