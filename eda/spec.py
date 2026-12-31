"""Strict typed model registry. A runnable reference fixture is not a qualified configuration."""
from typing import Any as _EDAAny
from dataclasses import dataclass
from typing import Callable
import copy, json, math
import numpy as np

from .errors import ValidationError,UnsupportedError
from .observability import instrument,emit
import logging

def require(condition: object, message: str) -> None:
    if not condition: raise ValidationError(message)

def finite_tree(x: '_EDAAny', depth: 'int'=0) -> None:
    require(depth<=12,"Input nesting exceeds maximum")
    if isinstance(x,bool) or x is None: return
    if isinstance(x,(int,float)):
        require(abs(x)<=1e150 and math.isfinite(x),"Numeric value outside finite bounds"); return
    if isinstance(x,str):
        require(len(x)<=20000,"String too long"); return
    if isinstance(x,(list,tuple)):
        require(len(x)<=20000,"Array too long")
        for v in x: finite_tree(v,depth+1)
    elif isinstance(x,dict):
        require(len(x)<=1000,"Too many object keys")
        for k,v in x.items():
            require(isinstance(k,str),"Object keys must be strings"); finite_tree(v,depth+1)
    else: raise ValidationError("Unsupported input type")

def clean(x: '_EDAAny') -> '_EDAAny':
    if isinstance(x,np.ndarray): return clean(x.tolist())
    if isinstance(x,np.generic): return clean(x.item())
    if isinstance(x,dict): return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)): return [clean(v) for v in x]
    if isinstance(x,float) and not math.isfinite(x): raise ValidationError("Non-finite output; no result released")
    return x

def positive(**kw: '_EDAAny') -> None:
    for k,v in kw.items(): require(isinstance(v,(int,float)) and not isinstance(v,bool) and v>0, f"{k} must be positive")
def nonnegative(**kw: '_EDAAny') -> None:
    for k,v in kw.items(): require(isinstance(v,(int,float)) and not isinstance(v,bool) and v>=0, f"{k} must be nonnegative")

def result(metrics: dict[str, _EDAAny], series: dict[str, _EDAAny] | None=None, geometry: dict[str, _EDAAny] | None=None, field: dict[str, _EDAAny] | None=None, **extra: _EDAAny) -> dict[str, _EDAAny]:
    return clean(dict(metrics=metrics,series=series or {},geometry=geometry,field=field,**extra))

@dataclass(frozen=True)
class Model:
    family_id:str
    label:str
    scope:str
    unit:str
    defaults:dict
    reference:dict
    solver:Callable
    rtol:float
    atol:float
    def parameters(self: 'Model',overrides: 'dict[str, _EDAAny] | None'=None) -> 'dict[str, _EDAAny]':
        overrides={} if overrides is None else overrides
        require(isinstance(overrides,dict),"Parameters must be an object")
        finite_tree(overrides)
        require(set(overrides)<=set(self.defaults),"Unknown parameters: "+str(sorted(set(overrides)-set(self.defaults))))
        p=copy.deepcopy(self.defaults)
        for k,v in overrides.items():
            d=p[k]
            if isinstance(d,bool): ok=type(v) is bool
            elif type(d) is int: ok=type(v) is int
            elif isinstance(d,float): ok=type(v) in (int,float)
            elif isinstance(d,list): ok=isinstance(v,list)
            elif isinstance(d,dict): ok=isinstance(v,dict)
            else: ok=type(v)==type(d)
            require(ok,f"{k}: expected {type(d).__name__}")
            p[k]=v
        return p
    @instrument("solver_kernel")
    def run(self: 'Model',overrides: 'dict[str, _EDAAny] | None'=None) -> 'dict[str, _EDAAny]':
        emit(logging.DEBUG,"solver_kernel_selected",family=self.family_id)
        p=self.parameters(overrides)
        out=self.solver(**p); require(isinstance(out,dict) and isinstance(out.get("metrics"),dict),"Invalid solver contract")
        return clean(out)
    def check(self: 'Model') -> 'dict[str, _EDAAny]':
        from .reference_quality import grade_check,grade_checks,MIN_REFERENCE_GRADE
        out=self.run()
        errors={};checks={}
        for k,v in self.reference.items():
            a=out["metrics"].get(k)
            if isinstance(v,(int,float)) and not isinstance(v,bool):
                ok=isinstance(a,(int,float)) and math.isclose(a,v,rel_tol=self.rtol,abs_tol=self.atol)
            else: ok=a==v
            checks[k]=grade_check(a,v,ok)
            if not checks[k]["passed"]: errors[k]={"expected":v,"actual":a}
        return {"family_id":self.family_id,"passed":not errors,"reference":self.reference,"actual":{k:out['metrics'].get(k) for k in self.reference},"errors":errors,"checks":checks,"grade":grade_checks(checks),"minimum_grade_required":MIN_REFERENCE_GRADE,"scope":self.scope}
MODELS={}
def model(fid: str,label: str,scope: str,unit: str,defaults: dict[str, _EDAAny],reference: dict[str, _EDAAny],rtol: float=1e-6,atol: float=1e-10) -> Callable[[Callable[..., dict[str, _EDAAny]]], Callable[..., dict[str, _EDAAny]]]:
    def register(fn: Callable[..., dict[str, _EDAAny]]) -> Callable[..., dict[str, _EDAAny]]:
        require(fid not in MODELS,"Duplicate family")
        MODELS[fid]=Model(fid,label,scope,unit,defaults,reference,fn,rtol,atol)
        return fn
    return register

# Alternative kernels from a separately tested branch are not independent family allocations.
ALTERNATE_MODELS={}
def alternate_model(fid: '_EDAAny',label: '_EDAAny',scope: '_EDAAny',unit: '_EDAAny',defaults: '_EDAAny',reference: '_EDAAny',rtol: 'float'=1e-6,atol: 'float'=1e-10) -> '_EDAAny':
    def register(fn: Callable[..., dict[str, _EDAAny]]) -> Callable[..., dict[str, _EDAAny]]:
        if fid not in MODELS:MODELS[fid]=Model(fid,label,scope,unit,defaults,reference,fn,rtol,atol)
        else:
            require(fid not in ALTERNATE_MODELS,"Duplicate alternative family")
            ALTERNATE_MODELS[fid]=Model(fid,label,scope,unit,defaults,reference,fn,rtol,atol)
        return fn
    return register
