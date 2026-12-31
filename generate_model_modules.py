"""Write and test actual Python source entries, directly in ZIP to avoid 80k temp files.
No per-file claim of independent equations: shared, versioned solver family kernels.
"""
import argparse,collections,hashlib,json,pathlib,zipfile
from eda.catalog import DATA
from eda.module_runtime import expected_binding
from eda import __version__
ROOT=pathlib.Path(__file__).resolve().parent
TEMPLATE='''"""Allocation {aid}; original BRD/design trace retained.
Shared model-family solver: {fid}. Readiness: {status}.
This is a configuration module, not a separate mathematical formulation.
"""
MODEL = {record!r}
STATUS = {status!r}
PARAMETERS = {parameters!r}
EXPECTED = {expected!r}
SOLVER_REVISION = {revision!r}

def solve():
    """Execute the bound configuration; fail closed when not prepared."""
    from eda.module_runtime import solve_module
    return solve_module(MODEL, STATUS, PARAMETERS, EXPECTED)

def input_template():
    """Show the accepted family parameter names, example values and solver scope."""
    from eda.module_runtime import custom_input_template
    return custom_input_template(MODEL, STATUS, PARAMETERS, EXPECTED)

def solve_custom(parameters):
    """Run complete explicit inputs without binding or qualifying the allocation."""
    from eda.module_runtime import solve_custom as execute
    return execute(MODEL, STATUS, PARAMETERS, EXPECTED, parameters)

def solve_compact_deck(deck, approved_digest, references, parameters):
    """Explicit compact equation deck with version, trusted digest and reference gate."""
    from eda.module_runtime import solve_compact_deck as execute
    return execute(MODEL, STATUS, PARAMETERS, EXPECTED, deck, approved_digest, references, parameters)

def validate_custom(parameters, reference, source, rtol=1e-6, atol=1e-12):
    """Compare custom execution to a caller-supplied reference; retain immutable profile."""
    from eda.module_runtime import validate_custom as execute
    return execute(MODEL, STATUS, PARAMETERS, EXPECTED, parameters, reference, source, rtol, atol)

def validate(numerical=True):
    """Validate trace and, if runnable, compare actual solver output to reference."""
    from eda.module_runtime import validate_module
    return validate_module(MODEL, STATUS, PARAMETERS, EXPECTED, numerical)

if __name__ == "__main__":
    import json
    print(json.dumps(validate(), indent=2))
'''
def generate(destination,evidence,numerical=True):
    dest=pathlib.Path(destination);ep=pathlib.Path(evidence);counts=collections.Counter();ids=set();hashes=set()
    with zipfile.ZipFile(dest,"x",compression=zipfile.ZIP_DEFLATED,compresslevel=4) as z,ep.open("w") as report:
        z.writestr("eda_python/model_files/__init__.py",'"""80,000 unique model configuration source modules."""\n')
        for line in (DATA/"model_configuration_design_trace.jsonl").open():
            r=json.loads(line);aid=r["model_allocation_id"];fid=r["family_id"];status,params,expected=expected_binding(r)
            src=TEMPLATE.format(aid=aid,fid=fid,status=status,record=r,parameters=params,expected=expected,revision=__version__)
            filename="eda_python/model_files/"+aid.lower().replace("-","_")+".py"
            # Compile and execute the exact bytes that will be delivered, not a mock.
            ns={"__name__":"model_files."+aid.lower().replace("-","_")};exec(compile(src,filename,"exec"),ns)
            checked=ns["validate"](numerical=numerical)
            assert checked["allocation_id"]==aid and aid not in ids and checked.get("module_contract")=="passed"
            ids.add(aid);counts["contract_pass"]+=1;counts[status]+=1
            assert callable(ns["input_template"]) and callable(ns["solve_custom"]) and callable(ns["validate_custom"]) and callable(ns["solve_compact_deck"])
            if status!="blocked_missing_solver":counts["custom_input_execution_available"]+=1
            if checked["passed"] is True:
                key=(fid,checked["input_hash"]);assert key not in hashes;hashes.add(key);counts["numerical_pass"]+=1
            elif checked["passed"] is False:counts["numerical_fail"]+=1
            else:counts["numerical_not_run"]+=1
            z.writestr(filename,src)
            row={**checked,"file":filename,"source_sha256":hashlib.sha256(src.encode()).hexdigest()};report.write(json.dumps(row,separators=(",",":"),allow_nan=False)+"\n")
            if len(ids)%10000==0:print("checked",len(ids),"numerical passes",counts["numerical_pass"],flush=True)
    assert ids=={f"EDA-{i:06d}" for i in range(1,80001)}
    with zipfile.ZipFile(dest) as z:
        assert len(z.namelist())==80001 and z.testzip() is None
    summary=dict(counts,unique_configurations_numerically_passed=len(hashes),model_python_files=len(ids),archive_integrity="passed",qualification="not_qualified",revision=__version__,note="Individual modules share actual family kernels; blocked sources do not produce numerical output.")
    print(json.dumps(summary,indent=2));return summary
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",required=True);p.add_argument("--evidence",required=True);p.add_argument("--summary",required=True);a=p.parse_args()
    s=generate(a.output,a.evidence);pathlib.Path(a.summary).write_text(json.dumps(s,indent=2));raise SystemExit(bool(s.get("numerical_fail")))
