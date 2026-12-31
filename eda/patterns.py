"""Application ports and adapters: SOLID-compatible extension points, no numerical dependency.
Strategy, Factory/registry, Repository, Adapter, Dependency Injection and Chain of Responsibility.
"""
from __future__ import annotations
from typing import Any as _EDAAny
from dataclasses import dataclass
from typing import Any,Callable,Protocol,ContextManager,Mapping
from types import MappingProxyType
from .spec import require,UnsupportedError
class SolverStrategy(Protocol):
    def parameters(self: SolverStrategy,overrides:dict|None=None)->dict: ...
    def run(self: SolverStrategy,overrides:dict|None=None)->dict: ...
class SolverExecutor(Protocol):
    def execute(self: SolverExecutor,family:str,parameters:dict)->dict: ...
class ModelRepository(Protocol):
    def get(self: ModelRepository,allocation_id:str)->dict: ...
    def fixture_id(self: ModelRepository,family:str)->str: ...
    def conn(self: ModelRepository)->ContextManager[Any]: ...
class SolverRegistry:
    """Registry/factory: selection by explicit family ID, no arbitrary evaluation."""
    def __init__(self: SolverRegistry,strategies:Mapping[str,SolverStrategy]) -> None:self._strategies=MappingProxyType(dict(strategies))
    def create(self: SolverRegistry,family:str)->SolverStrategy:
        if family not in self._strategies:raise UnsupportedError("No registered solver")
        return self._strategies[family]
@dataclass(frozen=True)
class FunctionExecutor:
    """Adapter for isolated worker callables, injected behind a narrow interface."""
    runner:Callable[[str,dict],dict]
    def execute(self: FunctionExecutor,family:str,parameters:dict)->dict:return self.runner(family,parameters)
@dataclass(frozen=True)
class ValidationPipeline:
    """Chain of Responsibility: execute ordered guards; stop at first error."""
    stages:tuple[Callable[[dict],None],...]
    def validate(self: ValidationPipeline,payload:dict)->dict:
        for check in self.stages:check(payload)
        return payload
def require_dictionary(payload: _EDAAny) -> None:require(isinstance(payload,dict),"Object payload required")
def require_metrics(payload: _EDAAny) -> None:require(isinstance(payload.get("metrics"),dict),"Missing solver metrics")
OUTPUT_PIPELINE=ValidationPipeline((require_dictionary,require_metrics))
