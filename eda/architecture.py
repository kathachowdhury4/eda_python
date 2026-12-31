"""Shared application ports, typed operation registry and CLI boundary.

Numerical implementations remain independent of transport and logging sinks.
The registry is immutable; extension means composing a new mapping.
"""
from __future__ import annotations
from dataclasses import dataclass
from inspect import signature
import json
import logging
import sys
from types import MappingProxyType
from typing import Any, Callable, Mapping, Protocol
from .errors import ValidationError, UnsupportedError, public_error
from .observability import configure_logging, context, correlation_id, emit, operation_scope

class Operation(Protocol):
    def __call__(self: Operation, **parameters: Any) -> Any: ...

class OperationPolicy(Protocol):
    def validate(self: OperationPolicy, operation: str, parameters: Mapping[str, Any]) -> None: ...

@dataclass(frozen=True)
class PublicOperationPolicy:
    """Reject private control arguments and non-string keys at an API boundary."""
    allow_private: bool = False
    def validate(self: PublicOperationPolicy, operation: str, parameters: Mapping[str, Any]) -> None:
        if not isinstance(parameters, dict):
            raise ValidationError("Parameters must be an object")
        if any(not isinstance(k, str) or (k.startswith("_") and not self.allow_private)
               for k in parameters):
            raise ValidationError("Unsupported operation parameter")

@dataclass(frozen=True)
class OperationRegistry:
    """Factory/Strategy, with injectable policy and immutable callable allowlist."""
    operations: Mapping[str, Operation]
    policy: OperationPolicy = PublicOperationPolicy()
    def __post_init__(self: OperationRegistry) -> None:
        if not all(isinstance(k, str) and callable(v) for k, v in self.operations.items()):
            raise ValidationError("Invalid operation registry")
        object.__setattr__(self, "operations", MappingProxyType(dict(self.operations)))
    def resolve(self: OperationRegistry, operation: str) -> Operation:
        if not isinstance(operation, str) or operation not in self.operations:
            raise UnsupportedError("Unknown registered operation")
        return self.operations[operation]
    def execute(self: OperationRegistry, operation: str, parameters: dict[str, Any]) -> Any:
        # Resolve first, so untrusted operation names do not reach log metadata.
        fn = self.resolve(operation)
        return invoke(fn, parameters, operation, policy=self.policy)

def invoke(fn: Callable[..., Any], parameters: dict[str, Any], operation: str, *, policy: OperationPolicy = PublicOperationPolicy()) -> Any:
    """Validate binding separately from solver execution (internal TypeError is not input error)."""
    policy.validate(operation, parameters)
    try:
        sig = signature(fn)
    except (TypeError, ValueError):
        sig = None  # Some native callables have no inspectable signature.
    if sig is not None:
        try:
            sig.bind(**parameters)
        except TypeError as exc:
            raise ValidationError("Operation argument contract") from exc
    with operation_scope(operation) as state:
        out = fn(**parameters)
        if isinstance(out, dict):
            state["status"] = out.get("status", "succeeded")
        return out

def report_cli_error(exc: BaseException) -> None:
    problem = public_error(exc)
    emit(logging.ERROR, "cli_failed", error_code=problem["code"],
         error_type=type(exc).__name__)
    print(json.dumps({**problem, "correlation_id": correlation_id()}), file=sys.stderr)

def run_cli(main: Callable[..., Any], *args: Any, **kwargs: Any) -> int:
    """Safe CLI adapter. Preserve stdout for the command's machine-readable result."""
    configure_logging()
    with context():
        try:
            result = main(*args, **kwargs)
            return 0 if result is None else int(result)
        except KeyboardInterrupt:
            emit(logging.WARNING, "cli_cancelled", status="cancelled")
            return 130
        except Exception as exc:
            report_cli_error(exc)
            return 1

def handled_error(exc: BaseException, *, operation: str = "handled_failure") -> str:
    """Sanitized diagnostic for intentionally handled/rejected alternatives.

    Debug avoids flooding logs during large model-selection or replay campaigns.
    """
    problem = public_error(exc)
    emit(logging.DEBUG, "handled_failure", operation=operation, error_code=problem["code"],
         error_type=type(exc).__name__)
    return problem["code"] + ": " + problem["error"]
