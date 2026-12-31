"""Run-ledger port and SQLite adapter, separating orchestration from SQL."""
from __future__ import annotations
from typing import Any as _EDAAny
from dataclasses import dataclass
from datetime import datetime, timezone
from typing import Any, ContextManager, Protocol
from .catalog import canonical
from .errors import PersistenceError

class TransactionProvider(Protocol):
    def conn(self: TransactionProvider) -> ContextManager[Any]: ...

@dataclass(frozen=True)
class RunStart:
    id: str
    allocation_id: str
    family: str
    params: dict
    input_hash: str
    revision: str
    kind: str
    context: dict

class RunLedger(Protocol):
    def begin(self: RunLedger, run: RunStart) -> None: ...
    def succeed(self: RunLedger, job: str, result: dict, output_hash: str, correlation: str) -> None: ...
    def fail(self: RunLedger, job: str, message: str) -> None: ...

def now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")

def audit(db: _EDAAny,event: _EDAAny,id: _EDAAny,details: _EDAAny) -> None:
    db.execute("INSERT INTO audit(at,event,object_id,details) VALUES (?,?,?,?)",
               (now(),event,id,canonical(details)))

@dataclass(frozen=True)
class SQLiteRunLedger:
    transactions: TransactionProvider
    def begin(self: SQLiteRunLedger, r: RunStart) -> None:
        with self.transactions.conn() as db:
            db.execute("INSERT INTO runs(id,allocation_id,family,status,params,input_hash,created,solver_revision,kind,context) VALUES (?,?,?,?,?,?,?,?,?,?)",
                       (r.id,r.allocation_id,r.family,"running",canonical(r.params),r.input_hash,now(),r.revision,r.kind,canonical(r.context)))
            audit(db,"run_started",r.id,{"allocation_id":r.allocation_id,"input_hash":r.input_hash,"kind":r.kind,"correlation_id":r.context.get("correlation_id","")})
    def succeed(self: SQLiteRunLedger, job: str, result: dict, output_hash: str, correlation: str) -> None:
        with self.transactions.conn() as db:
            cur=db.execute("UPDATE runs SET status='succeeded',finished=?,result=?,output_hash=? WHERE id=? AND status='running'",
                           (now(),canonical(result),output_hash,job))
            if cur.rowcount!=1:raise PersistenceError("Invalid run transition")
            audit(db,"run_succeeded",job,{"output_hash":output_hash,"correlation_id":correlation})
    def fail(self: SQLiteRunLedger, job: str, message: str) -> None:
        with self.transactions.conn() as db:
            cur=db.execute("UPDATE runs SET status='failed',finished=?,error=? WHERE id=? AND status='running'",(now(),message,job))
            if cur.rowcount!=1:raise PersistenceError("Invalid run transition")
            audit(db,"run_failed",job,{"error":message})
