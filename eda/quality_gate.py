"""Whole-tree static engineering audit and no-new-high-risk gate.

This is deterministic AST evidence, not a substitute for human SOLID review,
Ruff/mypy, dynamic coverage, or independent engineering qualification.
"""
from __future__ import annotations
from typing import Any as _EDAAny
import argparse
import ast
import collections
import hashlib
import json
from pathlib import Path
from typing import Any
from .architecture import run_cli
from .observability import instrument

HIGH_RISK = ("bare_except", "mutable_default", "shell_true", "dynamic_execution",
             "unsafe_pickle", "syntax_error")
BOUNDARY_NAMES = {"execute", "dispatch", "run_project", "run_workflow",
                  "solve_project", "write_project", "compile_project", "run_pipeline"}
LOG_NAMES = {"instrument", "_eda_instrument", "emit", "log_event", "configure_logging",
             "getLogger", "operation_scope", "run_cli", "_eda_run_cli", "handled_error", "_eda_handled_error", "report_cli_error"}
FUNCTION = (ast.FunctionDef, ast.AsyncFunctionDef)

def name_of(node: ast.AST | None) -> str:
    if isinstance(node, ast.Name):
        return node.id
    if isinstance(node, ast.Attribute):
        return name_of(node.value) + "." + node.attr
    if isinstance(node, ast.Call):
        return name_of(node.func)
    return ""

def logging_marker(node: ast.AST) -> bool:
    return any(isinstance(n, ast.Call) and (
        name_of(n.func).split(".")[-1] in LOG_NAMES or
        name_of(n.func) in {"LOGGER.log","logger.info","logger.warning","logger.error",
                            "logger.exception","logging.info","logging.warning","logging.error"})
        for n in ast.walk(node))

def expected_boundary(node: ast.AST, path: Path, text: str) -> bool:
    if not isinstance(node, FUNCTION):
        return False
    if any(part.startswith("reuse_") for part in path.parts):
        return False
    if node.name in BOUNDARY_NAMES:
        return True
    if node.name == "main" and ("__main__" in text or path.name == "cli.py"):
        return True
    return path.name.endswith("_project.py") and node.name.startswith("solve")

def role(path: Path) -> str:
    if any(p.startswith("reuse_") for p in path.parts):
        return "reused_library"
    if path.name in ("project.py","runtime.py","cli.py","__main__.py","worker.py","web.py") or path.name.endswith("_project.py"):
        return "application_boundary"
    if path.name in ("architecture.py","patterns.py","observability.py","errors.py","repositories.py","artifacts.py","service.py","catalog.py","quality_gate.py"):
        return "shared_infrastructure"
    return "domain_or_support"

def inspect_file(path: Path, root: Path) -> dict[str, Any]:
    relative = path.relative_to(root)
    raw = path.read_bytes()
    row: dict[str, Any] = {"file":str(relative),"sha256":hashlib.sha256(raw).hexdigest(),
                          "role":role(relative),"metrics":{},"findings":[]}
    metrics=collections.Counter()
    findings=[]
    def flag(kind: str, node: ast.AST | None, detail: str = "") -> None:
        metrics[kind]+=1
        findings.append({"kind":kind,"line":getattr(node,"lineno",0),"detail":detail})
    try:
        text=raw.decode("utf-8-sig")
        tree=ast.parse(text, filename=str(relative))
        compile(tree,str(relative),"exec",dont_inherit=True)
    except (SyntaxError,UnicodeError):
        flag("syntax_error",None)
        row.update(metrics=dict(metrics),findings=findings,compiled=False)
        return row
    metrics["lines"]=len(text.splitlines());metrics["module_docstring"]=int(bool(ast.get_docstring(tree)))
    metrics["logging_marker"]=int(logging_marker(tree))
    public_boundaries=[]
    for node in tree.body:
        if expected_boundary(node,relative,text):
            observed=logging_marker(node)
            public_boundaries.append({"name":node.name,"line":node.lineno,"observed":observed})
            metrics["expected_boundary"]+=1
            if observed:metrics["observed_boundary"]+=1
            else:flag("unobserved_boundary",node,node.name)
    for node in ast.walk(tree):
        if isinstance(node, FUNCTION):
            metrics["functions"]+=1
            metrics["return_annotations"]+=int(node.returns is not None)
            args=node.args.posonlyargs+node.args.args+node.args.kwonlyargs
            metrics["annotated_arguments"]+=sum(a.annotation is not None for a in args)
            metrics["arguments"]+=len(args)
            metrics["documented_functions"]+=int(bool(ast.get_docstring(node)))
            length=getattr(node,"end_lineno",node.lineno)-node.lineno+1
            metrics["longest_function"]=max(metrics["longest_function"],length)
            if length>100:flag("long_function_review",node,node.name)
            for d in node.args.defaults+[v for v in node.args.kw_defaults if v is not None]:
                if isinstance(d,(ast.List,ast.Dict,ast.Set)) or isinstance(d,ast.Call) and name_of(d.func) in ("list","dict","set"):
                    flag("mutable_default",node,node.name)
        elif isinstance(node, ast.ClassDef):
            metrics["classes"]+=1
        elif isinstance(node,ast.ExceptHandler):
            metrics["handlers"]+=1
            if node.type is None:flag("bare_except",node)
            elif name_of(node.type) in ("Exception","BaseException"):
                metrics["broad_handler"]+=1
                if all(not isinstance(x,ast.Raise) for x in ast.walk(node)) and not logging_marker(node):
                    flag("broad_handler_review",node)
        elif isinstance(node,ast.Call):
            callee=name_of(node.func)
            if callee=="print":metrics["print_calls"]+=1
            if callee in ("eval","exec","builtins.eval","builtins.exec"):
                flag("dynamic_execution",node,callee)
            if callee in ("pickle.load","pickle.loads","dill.load","dill.loads","joblib.load"):
                flag("unsafe_pickle",node,callee)
            if any(k.arg=="shell" and isinstance(k.value,ast.Constant) and k.value.value is True for k in node.keywords):
                flag("shell_true",node,callee)
        elif isinstance(node,ast.ImportFrom) and any(a.name=="*" for a in node.names):
            flag("wildcard_import_review",node)
    row.update(metrics=dict(metrics),findings=findings,compiled=True,boundaries=public_boundaries)
    return row

def audit(root: Path) -> dict[str,Any]:
    root=Path(root)
    rows=[inspect_file(p,root) for p in sorted(root.rglob("*.py")) if "__pycache__" not in p.parts]
    sums=collections.Counter()
    for row in rows:sums.update(row["metrics"])
    sums["longest_function"]=max((r["metrics"].get("longest_function",0) for r in rows),default=0)
    return {"files":len(rows),"compiled_files":sum(r["compiled"] for r in rows),
            "metrics":dict(sums),"tree_sha256":hashlib.sha256("".join(r["file"]+r["sha256"] for r in rows).encode()).hexdigest(),
            "rows":rows}

def baseline(audit_result: dict[str,Any]) -> dict[str,Any]:
    return {"schema":"eda.quality_baseline.v1","files":audit_result["files"],
            "tree_sha256":audit_result["tree_sha256"],
            "risk":{r["file"]:{k:r["metrics"].get(k,0) for k in HIGH_RISK}
                    for r in audit_result["rows"] if any(r["metrics"].get(k,0) for k in HIGH_RISK)}}

def compare(result: dict[str,Any], base: dict[str,Any]) -> dict[str,Any]:
    regressions=[]
    for row in result["rows"]:
        before=base.get("risk",{}).get(row["file"],{})
        for k in HIGH_RISK:
            actual=row["metrics"].get(k,0)
            if actual>before.get(k,0):
                regressions.append({"file":row["file"],"rule":k,"before":before.get(k,0),"after":actual})
    missing=[{"file":r["file"],**b} for r in result["rows"] for b in r.get("boundaries",[]) if not b["observed"]]
    return {"passed":not regressions and result["compiled_files"]==result["files"] and not missing,
            "new_high_risk":regressions,"unobserved_entry_boundaries":missing,
            "legacy_findings_not_claimed_resolved":True}

@instrument("whole_tree_quality_audit")
def main(argv: _EDAAny=None) -> int:
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path("eda"))
    p.add_argument("--baseline",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args(argv)
    report=audit(args.root)
    report["gate"]=compare(report,json.loads(args.baseline.read_text()))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps({k:v for k,v in report.items() if k!="rows"},allow_nan=False))
    return int(not report["gate"]["passed"])

if __name__=="__main__":
    raise SystemExit(run_cli(main))
