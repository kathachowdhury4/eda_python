"""Immutable baseline imports and SQLite model register. New fixtures never overwrite BRD allocation fields."""
from typing import Any as _EDAAny, Iterator as _EDAIterator
import hashlib,json,sqlite3,pathlib,os,logging
from .observability import instrument,emit
from .errors import classify
from contextlib import contextmanager
from .models import MODELS
from . import __version__
from .spec import require,UnsupportedError
ROOT=pathlib.Path(__file__).resolve().parent.parent
DATA=ROOT/"data"
def canonical(value: '_EDAAny') -> '_EDAAny':return json.dumps(value,sort_keys=True,separators=(",",":"),ensure_ascii=False,allow_nan=False)
def hash_value(value: '_EDAAny') -> '_EDAAny':return hashlib.sha256(canonical(value).encode()).hexdigest()
def read(name: '_EDAAny') -> '_EDAAny':return json.loads((DATA/name).read_text())
class Catalog:
    def __init__(self: 'Catalog',path: '_EDAAny'=None) -> None:
        self.path=pathlib.Path(path or os.environ.get("EDA_DB",str(ROOT/"workspace"/"eda.db"))).resolve()
        self.path.parent.mkdir(parents=True,exist_ok=True);self.initialize()
    @contextmanager
    def conn(self: 'Catalog') -> '_EDAIterator[_EDAAny]':
        d=sqlite3.connect(self.path,timeout=30);d.row_factory=sqlite3.Row;d.execute("PRAGMA foreign_keys=ON");d.execute("PRAGMA busy_timeout=30000")
        try:
            with d:yield d
        except Exception as exc:
            code,_=classify(exc);emit(logging.ERROR,"repository_transaction_failed",error_code=code,error_type=type(exc).__name__);raise
        finally:d.close()
    @instrument("repository_initialize")
    def initialize(self: 'Catalog') -> None:
        manifest=read("manifest.json")
        baseline_hash=manifest["files"]["model_configuration_design_trace.jsonl"]
        with self.conn() as db:
            db.execute("PRAGMA journal_mode=WAL")
            db.executescript("""
            CREATE TABLE IF NOT EXISTS meta (k TEXT PRIMARY KEY,v TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS models (id TEXT PRIMARY KEY, family TEXT NOT NULL, domain TEXT NOT NULL, name TEXT NOT NULL, profile TEXT NOT NULL, slot INTEGER NOT NULL, route TEXT NOT NULL, baseline TEXT NOT NULL);
            CREATE INDEX IF NOT EXISTS models_family ON models(family,profile,slot);
            CREATE INDEX IF NOT EXISTS models_domain ON models(domain);
            CREATE TABLE IF NOT EXISTS fixtures (id TEXT PRIMARY KEY REFERENCES models(id), parameters TEXT NOT NULL, solver_revision TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS bindings (id TEXT PRIMARY KEY REFERENCES models(id), family TEXT NOT NULL, parameters TEXT NOT NULL, param_hash TEXT NOT NULL, solver_revision TEXT NOT NULL, reason TEXT NOT NULL, validation_hash TEXT NOT NULL, created TEXT NOT NULL, UNIQUE(family,param_hash));
            CREATE TABLE IF NOT EXISTS runs (id TEXT PRIMARY KEY, allocation_id TEXT NOT NULL REFERENCES models(id), family TEXT NOT NULL, status TEXT NOT NULL, params TEXT NOT NULL, input_hash TEXT NOT NULL, created TEXT NOT NULL, finished TEXT, solver_revision TEXT NOT NULL, result TEXT, output_hash TEXT, error TEXT, kind TEXT NOT NULL, context TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS audit (seq INTEGER PRIMARY KEY AUTOINCREMENT, at TEXT NOT NULL, event TEXT NOT NULL, object_id TEXT NOT NULL, details TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS plans (id TEXT PRIMARY KEY, created TEXT NOT NULL, plan TEXT NOT NULL, plan_hash TEXT NOT NULL, status TEXT NOT NULL, approval TEXT, run_id TEXT);
            """)
            db.execute("BEGIN IMMEDIATE")
            old=db.execute("SELECT v FROM meta WHERE k='source'").fetchone()
            if old:
                require(old[0]==baseline_hash,"Database belongs to a different baseline")
                require(db.execute("SELECT count(*) FROM models").fetchone()[0]==80000,"Incomplete baseline DB")
            else:
                h=hashlib.sha256();count=0;batch=[]
                with (DATA/"model_configuration_design_trace.jsonl").open("rb") as f:
                    for line in f:
                        h.update(line);r=json.loads(line);count+=1
                        batch.append((r["model_allocation_id"],r["family_id"],r["domain_id"],r["family_name"],r["profile_id"],r["configuration_slot"],r["route_label"],line.decode().strip()))
                        if len(batch)==1000:db.executemany("INSERT INTO models VALUES (?,?,?,?,?,?,?,?)",batch);batch=[]
                    if batch:db.executemany("INSERT INTO models VALUES (?,?,?,?,?,?,?,?)",batch)
                require(count==manifest["allocation_rows"]==80000 and h.hexdigest()==baseline_hash,"Baseline integrity verification failed")
                db.execute("INSERT INTO meta VALUES ('source',?)",(baseline_hash,))
            db.execute("DELETE FROM fixtures")
            for fid,m in MODELS.items():
                row=db.execute("SELECT id FROM models WHERE family=? AND profile='P01' AND slot=1",(fid,)).fetchall()
                require(len(row)==1,f"Missing/ambiguous nominal slot for {fid}")
                db.execute("INSERT INTO fixtures VALUES (?,?,?)",(row[0][0],canonical(m.defaults),__version__))
    def counts(self: 'Catalog') -> 'dict[str, _EDAAny]':
        with self.conn() as db:
            counts={r[0]:r[1] for r in db.execute("SELECT domain,count(*) FROM models GROUP BY domain ORDER BY domain")}
            return {"allocations":sum(counts.values()),"families":db.execute("SELECT count(DISTINCT family) FROM models").fetchone()[0],"runnable_fixtures":db.execute("SELECT count(*) FROM fixtures").fetchone()[0],"bound_exploratory":db.execute("SELECT count(*) FROM bindings WHERE solver_revision=?",(__version__,)).fetchone()[0],"qualified":0,"by_domain":counts,"runs":db.execute("SELECT count(*) FROM runs").fetchone()[0]}
    def get(self: 'Catalog',id: '_EDAAny') -> '_EDAAny':
        with self.conn() as db:
            row=db.execute("SELECT m.baseline,f.parameters,b.parameters,b.solver_revision,b.reason,b.validation_hash FROM models m LEFT JOIN fixtures f USING(id) LEFT JOIN bindings b USING(id) WHERE m.id=?",(id,)).fetchone()
        if not row:raise KeyError("Unknown allocation")
        out=json.loads(row[0]);bound=row[2] is not None and row[3]==__version__ and out["family_id"] in MODELS
        out["runtime"]={"status":"reference_fixture" if row[1] else "bound_exploratory" if bound else "binding_stale" if row[2] else "allocated_not_runnable","parameters":json.loads(row[1] or row[2]) if row[1] or bound else None,"qualification":"not_qualified"}
        if bound:out["runtime"].update({"reason":row[4],"binding_validation_hash":row[5],"solver_revision":row[3]})
        if out["family_id"] in MODELS:out["runtime"]["family_scope"]=MODELS[out["family_id"]].scope
        return out
    def fixture_id(self: 'Catalog',fid: '_EDAAny') -> '_EDAAny':
        with self.conn() as db:r=db.execute("SELECT m.id FROM models m JOIN fixtures f USING(id) WHERE m.family=?",(fid,)).fetchone()
        if not r:raise UnsupportedError("No runnable fixture for this family")
        return r[0]
    def search(self: 'Catalog',query: 'str'="",domain: 'str'="",runnable: 'bool'=False,limit: 'int'=50,offset: 'int'=0) -> 'dict[str, _EDAAny]':
        limit=max(1,min(int(limit),100));offset=max(0,min(int(offset),80000))
        args=[];where=[]
        if query:
            # Literal escaped LIKE, parameterized SQL.
            q="%"+query.replace("\\","\\\\").replace("%","\\%").replace("_","\\_")+"%"
            where.append("(m.id LIKE ? ESCAPE '\\' OR m.family LIKE ? ESCAPE '\\' OR m.name LIKE ? ESCAPE '\\')");args.extend([q]*3)
        if domain:where.append("m.domain=?");args.append(domain)
        if runnable:where.append("(f.id IS NOT NULL OR b.solver_revision=?)");args.append(__version__)
        cond=" WHERE "+" AND ".join(where) if where else ""
        with self.conn() as db:
            rows=db.execute("SELECT m.id,m.family,m.domain,m.name,m.profile,m.slot,m.route,(f.id IS NOT NULL OR b.solver_revision=?) AS runnable,CASE WHEN f.id IS NOT NULL THEN 'reference_fixture' WHEN b.solver_revision=? THEN 'bound_exploratory' ELSE 'allocated_not_runnable' END AS runtime_status FROM models m LEFT JOIN fixtures f USING(id) LEFT JOIN bindings b USING(id)"+cond+" ORDER BY m.id LIMIT ? OFFSET ?",[__version__,__version__]+args+[limit,offset]).fetchall()
            count=db.execute("SELECT count(*) FROM models m LEFT JOIN fixtures f USING(id) LEFT JOIN bindings b USING(id)"+cond,args).fetchone()[0]
        return {"total":count,"offset":offset,"items":[dict(r) for r in rows]}
    def domains(self: 'Catalog') -> '_EDAAny':return read("domain_engine_register.json")
    def requirements(self: 'Catalog') -> '_EDAAny':return read("brd_requirement_design_trace.json")
    def families(self: 'Catalog') -> '_EDAAny':return read("family_detailed_design.json")
    def documents(self: 'Catalog') -> '_EDAAny':
        return [{"id":r["brd_id"],"text":r["brd_requirement"]+" — "+r["acceptance_contract"]+"; planned design only."} for r in self.requirements()]+[{"id":r["design_id"],"text":r["family_name"]+" — "+r["algorithm_design"]+"; verification: "+r["verification_contract"]} for r in self.families()]
