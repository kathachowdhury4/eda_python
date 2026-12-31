"""Shared execution runtime for 80,000 separately addressed Python modules.
One registered solver implementation per family; profile modules are configurations.
No synthetic claims of readiness for unbound/unsupported configurations.
"""
from typing import Any as _EDAAny
import math
from .reference_quality import grade_check,grade_checks,MIN_REFERENCE_GRADE
from .models import MODELS
from .contracts import validate_record
from .campaign import CASES,RANGES,multiplier,structured_eligible
from .campaign008 import STRUCTURED
from .catalog import hash_value
from .spec import require,UnsupportedError
from . import __version__
from .observability import instrument
from .patterns import SolverRegistry,OUTPUT_PIPELINE
REGISTRY=SolverRegistry(MODELS)

def expected_binding(record: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    f=record["family_id"];p=record["profile_id"];slot=record["configuration_slot"];m=MODELS.get(f)
    if m is None:return "blocked_missing_solver",None,None
    if p=="P01" and slot==1:return "nominal_reference",m.parameters(),m.reference
    if structured_eligible(f,p,slot):
        fn,rtol,atol=STRUCTURED[(f,p)]
        params,expected=fn(m,slot)
        return "synthetic_structured_reference",m.parameters(params),expected
    if f in CASES and p in RANGES:
        key,metric,oracle,rtol,atol=CASES[f];params=m.parameters({key:m.defaults[key]*multiplier(p,slot)})
        return "synthetic_formula_reference",params,{metric:float(oracle(params))}
    return "unbound_configuration",None,None

def check_module(record: '_EDAAny',status: '_EDAAny',parameters: '_EDAAny',expected: '_EDAAny') -> 'dict[str, _EDAAny]':
    validate_record(record)
    s,p,e=expected_binding(record)
    require(status==s and hash_value(p)==hash_value(parameters) and hash_value(e)==hash_value(expected),"Module state or configuration mismatch")
    return {"allocation_id":record["model_allocation_id"],"family_id":record["family_id"],"design_id":record["design_id"],"validation_plan":record["configuration_test_plan_id"],"module_contract":"passed","status":status,"qualification":"not_qualified","solver_revision":__version__}

@instrument("module_solve")
def solve_module(record: '_EDAAny',status: '_EDAAny',parameters: '_EDAAny',expected: '_EDAAny') -> '_EDAAny':
    check_module(record,status,parameters,expected)
    if parameters is None:raise UnsupportedError("No numerical implementation/configuration bound to this allocation: "+status)
    return OUTPUT_PIPELINE.validate(REGISTRY.create(record["family_id"]).run(parameters))

@instrument("module_validate")
def validate_module(record: '_EDAAny',status: '_EDAAny',parameters: '_EDAAny',expected: '_EDAAny',numerical: 'bool'=True) -> 'dict[_EDAAny, _EDAAny]':
    out=check_module(record,status,parameters,expected)
    if parameters is None or not numerical:
        return dict(out,numerical_validation="not_executed" if parameters is not None else "blocked",passed=None)
    m=REGISTRY.create(record["family_id"]);actual=OUTPUT_PIPELINE.validate(m.run(parameters));checks={}
    if status=="synthetic_formula_reference":
        _,_,_,rtol,atol=CASES[m.family_id]
    elif status=="synthetic_structured_reference":
        _,rtol,atol=STRUCTURED[(m.family_id,record["profile_id"])]
    else:rtol,atol=m.rtol,m.atol
    for k,e in expected.items():
        a=actual["metrics"].get(k)
        ok=math.isclose(a,e,rel_tol=rtol,abs_tol=atol) if type(e) is float and type(a) in (float,int) else a==e
        checks[k]=grade_check(a,e,ok)
    passed=all(q["passed"] for q in checks.values())
    return dict(out,numerical_validation="synthetic_reference",passed=passed,checks=checks,grade=grade_checks(checks),minimum_grade_required=MIN_REFERENCE_GRADE,input_hash=hash_value(parameters),output_hash=hash_value(actual))

@instrument("module_custom_solve")
def solve_custom(record: '_EDAAny',status: '_EDAAny',parameters: '_EDAAny',expected: '_EDAAny',custom_parameters: '_EDAAny') -> 'dict[str, _EDAAny]':
    """Execute explicit complete client inputs through the registered family solver.

    This does not change the catalog allocation binding, promote its qualification,
    or imply that the supplied inputs match the profile's intended acceptance scope.
    Missing exact compact providers must fail closed.
    """
    check_module(record,status,parameters,expected)
    family=record["family_id"]
    if family not in MODELS:
        raise UnsupportedError("No registered exact numerical solver for "+family)
    model=REGISTRY.create(family)
    require(isinstance(custom_parameters,dict) and set(custom_parameters)==set(model.defaults),
            "Custom execution requires every named family parameter explicitly")
    p=model.parameters(custom_parameters)
    result=OUTPUT_PIPELINE.validate(model.run(p))
    return {"allocation_id":record["model_allocation_id"],
            "family_id":family,"execution_kind":"custom_exploratory",
            "profile_binding":status,"qualification":"not_qualified",
            "solver_revision":__version__,"input_hash":hash_value(p),
            "output_hash":hash_value(result),"result":result}

@instrument("module_custom_validate")
def validate_custom(record: '_EDAAny',status: '_EDAAny',parameters: '_EDAAny',expected: '_EDAAny',custom_parameters: '_EDAAny',reference: '_EDAAny',source: '_EDAAny',rtol: 'float | int'=1e-6,atol: 'float | int'=1e-12) -> 'dict[_EDAAny, _EDAAny]':
    """Compare an explicit custom run against caller-supplied reference metrics.

    A pass is a supplied-reference comparison, not independent certification.
    The original immutable curated profile and its evidence are never overwritten.
    """
    from .spec import finite_tree
    require(isinstance(source,str) and bool(source.strip()),"Reference provenance required")
    require(isinstance(reference,dict) and bool(reference),"Reference metrics required")
    finite_tree(reference)
    require(type(rtol) in (float,int) and type(atol) in (float,int) and
            0<=rtol<=.01 and 0<=atol<=1e-6,"Reference tolerance budget")
    run=solve_custom(record,status,parameters,expected,custom_parameters)
    metrics=run["result"]["metrics"]
    checks={}
    for key,e in reference.items():
        require(key in metrics,"Unknown reference metric "+key)
        a=metrics[key]
        match=(math.isclose(a,e,rel_tol=rtol,abs_tol=atol)
               if type(e) is float and type(a) in (int,float) else a==e)
        checks[key]=grade_check(a,e,match)
    return {**{k:v for k,v in run.items() if k!="result"},
            "validation_kind":"caller_supplied_reference",
            "source":source,"reference_hash":hash_value(reference),"checks":checks,
            "rtol":rtol,"atol":atol,"grade":grade_checks(checks),"minimum_grade_required":MIN_REFERENCE_GRADE,"passed":all(c["passed"] for c in checks.values())}

def custom_input_template(record: '_EDAAny',status: '_EDAAny',parameters: '_EDAAny',expected: '_EDAAny') -> 'dict[str, _EDAAny]':
    """Expose exact accepted parameter names/types and scoped example inputs."""
    from copy import deepcopy
    check_module(record,status,parameters,expected)
    m=MODELS.get(record["family_id"])
    if m is None:
        return {"allocation_id":record["model_allocation_id"],"family_id":record["family_id"],
                "available":False,"reason":"Exact compact solver and reference deck unavailable"}
    return {"allocation_id":record["model_allocation_id"],"family_id":m.family_id,
            "available":True,"model_label":m.label,"scope":m.scope,"unit":m.unit,
            "parameter_types":{k:type(v).__name__ for k,v in m.defaults.items()},
            "example_parameters":deepcopy(m.defaults),
            "qualification":"example_not_qualified","profile_binding":status}

@instrument("module_compact_equation_deck")
def solve_compact_deck(record: '_EDAAny',status: '_EDAAny',parameters: '_EDAAny',expected: '_EDAAny',deck: '_EDAAny',approved_digest: '_EDAAny',references: '_EDAAny',custom_parameters: '_EDAAny') -> 'dict[str, _EDAAny]':
    """Execute only an explicitly supplied versioned equation deck.

    The digest and reference data must originate from an independently approved
    source for meaningful qualification. This API checks supplied evidence and
    runs equations; it does not authenticate a foundry or fill absent equation
    specifications. No implicit fallback is used for a named compact model.
    """
    from .compact_provider import CompactProviderRegistry,KnownReference,BLOCKED_FAMILIES
    from .compact_equations import EquationDeckBackend
    check_module(record,status,parameters,expected)
    require(record["family_id"] in BLOCKED_FAMILIES and status=="blocked_missing_solver",
            "Explicit equation-deck route is only for missing exact compact families")
    backend=EquationDeckBackend(deck)
    require(backend.family_id==record["family_id"],"Equation deck family does not match allocation")
    require(isinstance(references,list) and all(isinstance(r,KnownReference) for r in references),
            "Version-specific KnownReference fixtures required")
    registry=CompactProviderRegistry()
    registry.register(backend,references,approved_digest)
    result=OUTPUT_PIPELINE.validate(registry.evaluate(backend.family_id,custom_parameters))
    return {"allocation_id":record["model_allocation_id"],"family_id":backend.family_id,
            "execution_kind":"explicit_equation_deck_exploratory",
            "qualification":"not_qualified","provider_version":backend.implementation_version,
            "source_digest":backend.source_digest,"input_hash":hash_value(custom_parameters),
            "output_hash":hash_value(result),"result":result}
