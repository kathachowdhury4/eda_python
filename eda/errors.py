"""Typed, stable error taxonomy shared by adapter, API, application and CLI."""
from typing import Any as _EDAAny
import json
import sqlite3
import subprocess
class EDAError(Exception):
    code="EDA_ERROR"
    http_status=500
class ValidationError(EDAError,ValueError):
    code="INVALID_INPUT"
    http_status=422
class UnsupportedError(EDAError,ValueError):
    code="UNSUPPORTED_CONFIGURATION"
    http_status=422
class WorkerError(EDAError,RuntimeError):
    code="SOLVER_WORKER_FAILED"
    http_status=502
class SolverTimeout(EDAError,TimeoutError):
    code="SOLVER_TIMEOUT"
    http_status=504
class NumericalError(EDAError,RuntimeError):
    code="NUMERICAL_FAILURE"
    http_status=422
class PersistenceError(EDAError,RuntimeError):
    code="PERSISTENCE_FAILURE"
    http_status=503
class BackendUnavailableError(EDAError,RuntimeError):
    code="BACKEND_UNAVAILABLE"
    http_status=503
class DistributedError(EDAError,RuntimeError):
    code="DISTRIBUTED_EXECUTION_FAILED"
    http_status=502
class IntegrityError(EDAError,ValueError):
    code="ARTIFACT_INTEGRITY_FAILURE"
    http_status=422
class ResourceLimitError(ValidationError):
    code="RESOURCE_LIMIT"
class OperationCancelled(EDAError,RuntimeError):
    code="OPERATION_CANCELLED"
    http_status=409
def classify(exc: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    """Never disclose SQL, tracebacks, paths, secrets or arbitrary exception messages."""
    if isinstance(exc,EDAError):return exc.code,exc.http_status
    if isinstance(exc,KeyError):return "NOT_FOUND",404
    if isinstance(exc,(subprocess.TimeoutExpired,TimeoutError)):return "SOLVER_TIMEOUT",504
    if isinstance(exc,FileNotFoundError):return "NOT_FOUND",404
    if isinstance(exc,PermissionError):return "PERSISTENCE_FAILURE",503
    if isinstance(exc,sqlite3.Error):return "PERSISTENCE_FAILURE",503
    if isinstance(exc,json.JSONDecodeError):return "INVALID_INPUT",422
    return "INTERNAL_ERROR",500
def public_error(exc: '_EDAAny') -> 'dict[str, _EDAAny]':
    code,status=classify(exc)
    messages={"INVALID_INPUT":"Input does not satisfy the operation contract.","UNSUPPORTED_CONFIGURATION":"Configuration is not supported or not bound.","NOT_FOUND":"Requested resource was not found.","SOLVER_TIMEOUT":"Solver exceeded the execution time limit.","SOLVER_WORKER_FAILED":"Solver worker could not complete the operation.","NUMERICAL_FAILURE":"Numerical solver failed its acceptance conditions.","PERSISTENCE_FAILURE":"Storage operation could not be completed.","BACKEND_UNAVAILABLE":"CUDA unavailable; no CPU fallback.", "DISTRIBUTED_EXECUTION_FAILED":"Distributed operation failed.", "ARTIFACT_INTEGRITY_FAILURE":"Artifact integrity verification failed.", "RESOURCE_LIMIT":"Operation exceeds its configured resource budget.", "OPERATION_CANCELLED":"Operation cancelled.", "INTERNAL_ERROR":"Unexpected operation failure."}
    return {"code":code,"error":messages.get(code,"Operation failed."),"http_status":status}
