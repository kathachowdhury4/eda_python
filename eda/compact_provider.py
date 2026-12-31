"""Explicit strategy binding for the 18 version-specific compact-device families.
No undocumented approximation is silently substituted. Providers must implement
a supported exact version and supply external model-card reference fixtures.
"""
from typing import Any as _EDAAny
from dataclasses import dataclass
from typing import Protocol, Mapping
import math, logging
from .spec import require,finite_tree
from .reference_quality import grade_check
from .errors import UnsupportedError

LOG=logging.getLogger(__name__)
BLOCKED_FAMILIES=frozenset("D03-F"+str(i).zfill(2) for i in (4,5,6,7,9,10,11,12,13,14,15,16,18,19,21,22,23,24))

class CompactBackend(Protocol):
    family_id:str
    implementation_version:str
    source_digest:str
    def evaluate(self: 'CompactBackend',parameters:dict)->dict: ...

@dataclass(frozen=True)
class KnownReference:
    parameters:dict
    expected:Mapping[str,float]
    source:str
    rtol:float=1e-5
    atol:float=1e-12

class CompactProviderRegistry:
    def __init__(self: 'CompactProviderRegistry') -> None:self._backends={};self._evidence={}
    def register(self: 'CompactProviderRegistry',backend:CompactBackend,references:list[KnownReference],approved_source_digest:str) -> None:
        # Registration is local Python API only; no remote arbitrary module loader.
        require(backend.family_id in BLOCKED_FAMILIES and backend.family_id not in self._backends,"Unknown or duplicate compact provider")
        require(bool(backend.implementation_version) and len(approved_source_digest)==64 and backend.source_digest==approved_source_digest,"Missing versioned approved backend source")
        require(len(references)>=3 and len(references)<=10000,"At least three external known reference fixtures")
        seen=set();out=[]
        from .catalog import hash_value
        for ref in references:
            finite_tree(ref.parameters);require(bool(ref.source.strip()) and len(ref.expected)>0,"External reference provenance required")
            require(0<ref.rtol<=.01 and 0<=ref.atol<=1e-6,"Reference tolerance budget")
            h=hash_value(ref.parameters);require(h not in seen,"Duplicate device reference");seen.add(h)
            values=backend.evaluate(ref.parameters)
            for k,v in ref.expected.items():
                actual=values.get(k);require(type(actual) in (float,int) and math.isfinite(actual) and type(v) in (float,int) and math.isfinite(v) and grade_check(actual,v,math.isclose(actual,v,rel_tol=ref.rtol,abs_tol=ref.atol))["passed"],"Compact-model reference mismatch: "+k)
            out.append({"input_hash":h,"source":ref.source,"output_hash":hash_value(values)})
        self._backends[backend.family_id]=backend;self._evidence[backend.family_id]=out
        LOG.info("Reference-qualified compact backend %s %s",backend.family_id,backend.implementation_version)
    def evaluate(self: 'CompactProviderRegistry',family:str,parameters:dict) -> 'dict[str, _EDAAny]':
        if family not in self._backends:raise UnsupportedError("Exact compact model version and external reference deck unavailable")
        finite_tree(parameters);out=self._backends[family].evaluate(parameters);finite_tree(out)
        return {"metrics":out,"provider_version":self._backends[family].implementation_version,"qualification":"reference_fixture_only"}
    def inventory(self: 'CompactProviderRegistry') -> 'dict[_EDAAny, _EDAAny]':
        return {family:{"status":"external_reference_fixture_bound" if family in self._backends else "blocked_missing_exact_backend_and_deck","reference_cases":len(self._evidence.get(family,[]))} for family in sorted(BLOCKED_FAMILIES)}
