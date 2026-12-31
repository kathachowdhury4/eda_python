"""Typed selector, operation execution and independently specified comparison."""
from __future__ import annotations
from dataclasses import dataclass
from typing import Any
from types import MappingProxyType
import hashlib
import json
import math
from eda.architecture import OperationRegistry
from eda.observability import instrument
from eda.spec import require, clean
from .circuit import bdf2
from .timing import multicorner
from .routing import route
from .maxwell import cavity
from .electrothermal import transient
from .hpc import poisson
from .cad import electrothermal_cad

REGISTRY=OperationRegistry({"circuit.bdf2":bdf2,"ic.multicorner":multicorner,
    "pcb.route":route,"em.yee_cavity":cavity,"3d.electrothermal":transient,"hpc.poisson":poisson,"3d.cad_electrothermal":electrothermal_cad})
SELECTORS=MappingProxyType({"circuit":"circuit.bdf2","digital":"ic.multicorner","pcb":"pcb.route",
    "electromagnetic":"em.yee_cavity","electrothermal":"3d.electrothermal","scalable_field":"hpc.poisson","cad_electrothermal":"3d.cad_electrothermal"})

@dataclass(frozen=True)
class Reference:
    path: tuple[str|int,...]
    expected: float
    abs_tolerance: float
    rel_tolerance: float
    source: str

    def __post_init__(self: Reference) -> None:
        require(self.path and 0<len(self.source)<=300 and all(math.isfinite(x) for x in (self.expected,self.abs_tolerance,self.rel_tolerance)) and self.abs_tolerance>=0 and self.rel_tolerance>=0 and self.abs_tolerance+self.rel_tolerance>0,"Reference controls")

def compare(result: dict[str,Any],reference: Reference) -> dict[str,Any]:
    value:Any=result
    for key in reference.path:
        require((isinstance(value,dict) and isinstance(key,str) and key in value) or
            (isinstance(value,(list,tuple)) and type(key) is int and 0<=key<len(value)),"Comparator reference path")
        value=value[key]
    require(type(value) in (float,int) and math.isfinite(value),"Reference result must be finite numerical scalar")
    error=abs(value-reference.expected)
    limit=reference.abs_tolerance+reference.rel_tolerance*abs(reference.expected)
    return {"source":reference.source,"path":list(reference.path),"computed":value,
            "expected":reference.expected,"absolute_error":error,"limit":limit,"passed":error<=limit}

def available() -> dict[str,str]:
    return dict(SELECTORS)

@instrument("upgrade096.workflow.execute")
def execute(domain: str,parameters: dict[str,Any],references: list[dict[str,Any]]|None=None) -> dict[str,Any]:
    require(domain in SELECTORS and (references is None or 0<len(references)<=100),"Select a supported domain")
    operation=SELECTORS[domain]
    refs=[Reference(tuple(row["path"]),row["expected"],row["abs_tolerance"],row["rel_tolerance"],row["source"]) for row in references or []]
    digest=hashlib.sha256(json.dumps({"domain":domain,"parameters":parameters,"references":references},sort_keys=True,allow_nan=False).encode()).hexdigest()
    result=clean(REGISTRY.execute(operation,parameters))
    comparisons=[compare(result,r) for r in refs] if result["status"]=="PASS" else []
    status=("REJECTED" if result["status"]!="PASS" or any(not c["passed"] for c in comparisons)
            else "REFERENCE_MATCH" if comparisons else "EXECUTED_UNQUALIFIED")
    return {"status":status,"operation":operation,"request_sha256":digest,"result":result,
            "comparisons":comparisons,"reference_scope":"Caller-provided references; not independently authenticated",
            "industry_qualification":False}

@instrument("upgrade096.workflow.upgrade_circuit")
def upgrade_circuit(parameters: dict[str,Any],references: list[dict[str,Any]]) -> dict[str,Any]:
    """Compare numerical upgrades; never promote an unverified candidate."""
    from .circuit import backward_euler
    require(1<=len(references)<=100,"References required before promotion")
    refs=[Reference(tuple(r["path"]),r["expected"],r["abs_tolerance"],r["rel_tolerance"],r["source"]) for r in references]
    candidates=OperationRegistry({"baseline":backward_euler,"candidate":bdf2})
    rows={}
    for variant in ("baseline","candidate"):
        result=clean(candidates.execute(variant,parameters))
        evidence=[compare(result,r) for r in refs]
        rows[variant]={"passed":result["status"]=="PASS" and all(c["passed"] for c in evidence),
                       "score":max(c["absolute_error"]/c["limit"] for c in evidence),"comparisons":evidence}
    better=rows["candidate"]["passed"] and (not rows["baseline"]["passed"] or rows["candidate"]["score"]<rows["baseline"]["score"])
    selected="candidate" if better else "baseline" if rows["baseline"]["passed"] else None
    return {"status":"PROMOTED" if better else "RETAINED" if selected else "REJECTED",
            "selected":selected,"evidence":rows,"industry_qualification":False,
            "scope":"Reference-defined per-case circuit upgrade decision; no foundry qualification"}
