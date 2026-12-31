"""U097 immutable selector and verification-oriented application interface."""
from __future__ import annotations
from types import MappingProxyType
from typing import Any
import hashlib
import json
from eda.architecture import OperationRegistry
from eda.observability import instrument
from eda.spec import require,clean
from eda.upgrade096.workflow import Reference,compare
from .circuit import adaptive
from .timing import clocked
from .pcb import optimize
from .em import driven
from .field import solve as field_solve
from .multiphysics import solve as multi_solve

REGISTRY=OperationRegistry({"circuit.adaptive_bdf":adaptive,"ic.clocked_sta":clocked,
    "pcb.optimized":optimize,"em.driven_yee":driven,"3d.thermomechanical":multi_solve,
    "hpc.heterogeneous_pcg":field_solve})
DOMAINS=MappingProxyType(dict(zip(("circuit","digital","pcb","electromagnetic","multiphysics","scalable_field"),REGISTRY.operations)))

def available() -> dict[str,str]:
    return dict(DOMAINS)

@instrument("upgrade097.workflow.execute")
def execute(domain: str, parameters: dict[str,Any], references: list[dict[str,Any]]|None=None) -> dict[str,Any]:
    require(domain in DOMAINS and (references is None or 1<=len(references)<=100),"U097 domain and references")
    operation=DOMAINS[domain]
    refs=[Reference(tuple(r["path"]),r["expected"],r["abs_tolerance"],r["rel_tolerance"],r["source"]) for r in references or []]
    output=clean(REGISTRY.execute(operation,parameters))
    comparisons=[compare(output,r) for r in refs] if output["status"]=="PASS" else []
    status="REJECTED" if output["status"]!="PASS" or any(not row["passed"] for row in comparisons) else "REFERENCE_MATCH" if comparisons else "EXECUTED_UNQUALIFIED"
    request_hash=hashlib.sha256(json.dumps({"domain":domain,"parameters":parameters,"references":references},sort_keys=True,allow_nan=False).encode()).hexdigest()
    return {"status":status,"operation":operation,"request_sha256":request_hash,"result":output,
            "comparisons":comparisons,"industry_qualification":False}
