"""Safe contextual structured logging, with correlation and nested operation spans.

Only bounded, allowlisted metadata is emitted; no user payloads, exception
messages or stack traces. Logging failures never alter numerical outcomes.
"""
from typing import Any as _EDAAny, Iterator as _EDAIterator
from contextlib import contextmanager
from contextvars import ContextVar, copy_context
from datetime import datetime, timezone
from functools import wraps
import asyncio
import inspect
import json
import logging
import logging.handlers
import math
import os
import re
import sys
import threading
import time
import uuid
from .errors import classify

CORRELATION_ID = ContextVar("eda_correlation_id", default="")
RUN_ID = ContextVar("eda_run_id", default="")
SPAN_ID = ContextVar("eda_span_id", default="")
PARENT_SPAN_ID = ContextVar("eda_parent_span_id", default="")
LOGGER = logging.getLogger("eda")
LOGGER.addHandler(logging.NullHandler())
LOGGER.propagate = False
_CONFIG_LOCK = threading.RLock()
SAFE_ID = re.compile(r"^[A-Za-z0-9_.-]{1,64}$")
ALLOWED = {"operation", "correlation_id", "run_id", "family", "allocation_id",
           "status", "error_code", "error_type", "duration_ms", "http_method",
           "http_status", "rank", "ranks", "count", "attempt", "phase"}
_STATUSES = {"succeeded", "failed", "completed", "cancelled", "cancelling",
             "queued", "running", "paused", "checkpointed", "blocked",
             "unknown", "passed", "partial", "ok", "ready", "rejected",
             "not_qualified", "retrieved_only", "invalid", "unsupported"}

def safe_id(value: '_EDAAny', default: 'str'="") -> '_EDAAny':
    return value if isinstance(value, str) and SAFE_ID.fullmatch(value) else default

def accepted_id(value: '_EDAAny') -> '_EDAAny':
    return safe_id(value) or uuid.uuid4().hex

def correlation_id() -> '_EDAAny':
    return CORRELATION_ID.get() or ""

@contextmanager
def context(correlation: '_EDAAny'=None, run_id: '_EDAAny'=None) -> '_EDAIterator[_EDAAny]':
    current = CORRELATION_ID.get()
    inherited = safe_id(os.environ.get("EDA_CORRELATION_ID"))
    ct = CORRELATION_ID.set(accepted_id(correlation or current or inherited))
    rt = RUN_ID.set(safe_id(run_id) if run_id is not None else RUN_ID.get())
    try:
        yield CORRELATION_ID.get()
    finally:
        RUN_ID.reset(rt)
        CORRELATION_ID.reset(ct)

@contextmanager
def span() -> '_EDAIterator[_EDAAny]':
    parent = SPAN_ID.get()
    pt = PARENT_SPAN_ID.set(parent)
    st = SPAN_ID.set(uuid.uuid4().hex)
    try:
        yield SPAN_ID.get()
    finally:
        SPAN_ID.reset(st)
        PARENT_SPAN_ID.reset(pt)

def contextual_target(fn: '_EDAAny', *args: '_EDAAny', **kwargs: '_EDAAny') -> '_EDAAny':
    """Return a callable carrying a snapshot of context into a new thread."""
    ctx = copy_context()
    return lambda: ctx.run(fn, *args, **kwargs)

def mpi_rank() -> 'int | None':
    for key in ("OMPI_COMM_WORLD_RANK", "PMI_RANK", "PMIX_RANK", "SLURM_PROCID"):
        value = os.environ.get(key, "")
        if value.isdecimal() and len(value) <= 8:
            return int(value)
    return None

def _field(key: '_EDAAny', val: '_EDAAny') -> '_EDAAny':
    if key not in ALLOWED:
        return None
    if key == "status":
        return val if isinstance(val, str) and val in _STATUSES else "unknown"
    if type(val) in (bool, int):
        return val if abs(val) <= 10**15 else None
    if type(val) is float:
        return val if math.isfinite(val) and abs(val) <= 10**15 else None
    if isinstance(val, str) and SAFE_ID.fullmatch(val):
        return val
    return None

class JsonFormatter(logging.Formatter):
    def format(self: 'JsonFormatter', record: '_EDAAny') -> '_EDAAny':
        out = {
            "timestamp": datetime.now(timezone.utc).isoformat(timespec="milliseconds"),
            "level": safe_id(record.levelname, "INFO"),
            "logger": safe_id(record.name, "eda"),
            "event": safe_id(getattr(record, "event", None), "log"),
            "correlation_id": safe_id(getattr(record, "correlation_id", "")),
            "run_id": safe_id(getattr(record, "run_id", "")),
            "span_id": safe_id(getattr(record, "span_id", "")),
            "parent_span_id": safe_id(getattr(record, "parent_span_id", "")),
            "pid": os.getpid(),
        }
        rank = mpi_rank()
        if rank is not None:
            out["rank"] = rank
        fields = getattr(record, "eda_fields", {})
        if isinstance(fields, dict):
            for key, val in fields.items():
                if key in {"correlation_id", "span_id", "parent_span_id", "pid", "rank"}:
                    continue
                filtered = _field(key, val)
                if filtered is not None:
                    out[key] = filtered
        return json.dumps(out, allow_nan=False, separators=(",", ":"))

class _SafeStream(logging.StreamHandler):
    def handleError(self: '_SafeStream', record: '_EDAAny') -> None:
        # Default logging.handleError prints record arguments and stack traces.
        # Suppress that secondary leak; the primary result is unaffected.
        return

class _SafeRotating(logging.handlers.RotatingFileHandler):
    def handleError(self: '_SafeRotating', record: '_EDAAny') -> None:
        return

def configure_logging(level: '_EDAAny'=None, log_file: '_EDAAny'=None) -> None:
    """Configure each process once; separate MPI-rank file sinks."""
    level = str(level or os.environ.get("EDA_LOG_LEVEL", "INFO")).upper()
    if level not in {"DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"}:
        level = "INFO"
    log_file = log_file or os.environ.get("EDA_LOG_FILE")
    if log_file:
        rank = mpi_rank()
        if rank is not None:
            log_file = str(log_file) + f".rank{rank:05d}"
    with _CONFIG_LOCK:
        formatter = JsonFormatter()
        handlers = []
        stream = _SafeStream(sys.stderr)
        stream.setFormatter(formatter)
        handlers.append(stream)
        if log_file:
            # A bad optional file sink must not prevent application startup.
            try:
                h = _SafeRotating(log_file, maxBytes=10_000_000,
                                  backupCount=5, encoding="utf-8")
                h.setFormatter(formatter)
                handlers.append(h)
            except OSError:
                pass
        for h in LOGGER.handlers[:]:
            if getattr(h, "eda_managed", False):
                LOGGER.removeHandler(h)
                h.close()
        LOGGER.setLevel(level)
        for h in handlers:
            h.eda_managed = True
            LOGGER.addHandler(h)
        if log_file and len(handlers) == 1:
            emit(logging.WARNING, "log_sink_unavailable", error_code="PERSISTENCE_FAILURE")

def emit(level: '_EDAAny', event: '_EDAAny', **fields: '_EDAAny') -> None:
    try:
        LOGGER.log(level, safe_id(event, "log"), extra={
            "event": safe_id(event, "log"), "correlation_id": correlation_id(),
            "run_id": RUN_ID.get(), "span_id": SPAN_ID.get(),
            "parent_span_id": PARENT_SPAN_ID.get(), "eda_fields": fields,
        })
    except Exception:
        # Third-party/custom handlers can throw. Observability is not physics.
        return

@contextmanager
def operation_scope(operation: '_EDAAny') -> '_EDAIterator[_EDAAny]':
    """Template method for timing, error classification and correlation."""
    with context(), span():
        start = time.perf_counter()
        emit(logging.DEBUG, "operation_started", operation=operation)
        state = {"status": "succeeded"}
        try:
            yield state
        except (KeyboardInterrupt, asyncio.CancelledError):
            emit(logging.WARNING, "operation_cancelled", operation=operation,
                 status="cancelled", duration_ms=round((time.perf_counter()-start)*1000, 3))
            raise
        except Exception as exc:
            code, status = classify(exc)
            emit(logging.WARNING if status < 500 else logging.ERROR,
                 "operation_failed", operation=operation, error_code=code,
                 error_type=type(exc).__name__,
                 duration_ms=round((time.perf_counter()-start)*1000, 3))
            raise
        else:
            emit(logging.INFO, "operation_finished", operation=operation,
                 status=state["status"], duration_ms=round((time.perf_counter()-start)*1000, 3))

def _status(value: '_EDAAny') -> '_EDAAny':
    return value.get("status", "succeeded") if isinstance(value, dict) else "succeeded"

def instrument(operation: '_EDAAny') -> '_EDAAny':
    """Reusable Decorator for sync/async boundaries; preserves signature/result."""
    operation = safe_id(operation, "operation")
    def decorate(fn: '_EDAAny') -> '_EDAAny':
        if getattr(fn, "__eda_instrumented__", False):
            return fn
        if inspect.iscoroutinefunction(fn):
            @wraps(fn)
            async def wrapped(*args: '_EDAAny', **kwargs: '_EDAAny') -> '_EDAAny':
                with operation_scope(operation) as state:
                    out = await fn(*args, **kwargs)
                    state["status"] = _status(out)
                    return out
        else:
            @wraps(fn)
            def wrapped(*args: '_EDAAny', **kwargs: '_EDAAny') -> '_EDAAny':
                with operation_scope(operation) as state:
                    out = fn(*args, **kwargs)
                    state["status"] = _status(out)
                    return out
        wrapped.__eda_instrumented__ = True
        return wrapped
    return decorate

if os.environ.get("EDA_LOG_LEVEL") or os.environ.get("EDA_LOG_FILE"):
    configure_logging()
