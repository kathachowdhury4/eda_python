"""U095 source quality evidence; syntax coverage is distinct from type soundness."""
from __future__ import annotations

import argparse
import ast
from collections import Counter
import hashlib
import json
from pathlib import Path
from typing import Any

from .architecture import run_cli
from .artifacts import atomic_json
from .observability import instrument
from .quality_gate import audit as audit094, compare as compare094, baseline

FUNCTION = (ast.FunctionDef, ast.AsyncFunctionDef)


def _annotation_text(annotation: ast.expr | None) -> str:
    if annotation is None:
        return ""
    if isinstance(annotation, ast.Constant) and isinstance(annotation.value, str):
        return annotation.value
    return ast.unparse(annotation)


def _signature_metrics(tree: ast.Module) -> tuple[dict[str, int], list[dict[str, Any]]]:
    counts: Counter[str] = Counter()
    findings: list[dict[str, Any]] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Lambda):
            counts["lambdas_not_annotatable"] += 1
        if not isinstance(node, FUNCTION):
            continue
        counts["functions"] += 1
        args = node.args.posonlyargs + node.args.args + node.args.kwonlyargs
        args += [x for x in (node.args.vararg, node.args.kwarg) if x is not None]
        checks = [("return", node.returns)] + [(a.arg, a.annotation) for a in args]
        counts["parameters"] += len(args)
        for name, ann in checks:
            role = "return" if name == "return" else "parameter"
            if ann is None:
                counts["missing_" + role] += 1
                findings.append({"function": node.name, "line": node.lineno, "parameter": name})
                continue
            counts["annotated_" + role] += 1
            text = _annotation_text(ann)
            if text in {"Any", "_EDAAny", "typing.Any"}:
                counts["exact_any_" + role] += 1
            if any(token in text for token in ("Any", "_EDAAny")):
                counts["any_containing_" + role] += 1
    return dict(counts), findings


def audit(root: Path, previous: dict[str, Any]) -> dict[str, Any]:
    root = Path(root)
    static = audit094(root)
    signature_total: Counter[str] = Counter()
    rows: list[dict[str, Any]] = []
    for row in static["rows"]:
        if row["compiled"]:
            tree = ast.parse((root / row["file"]).read_text(encoding="utf-8-sig"))
            metrics, findings = _signature_metrics(tree)
        else:
            metrics, findings = {}, [{"kind": "syntax_error"}]
        signature_total.update(metrics)
        rows.append({**row, "signatures": metrics, "signature_findings": findings})
    existing = set(previous["file_sha256"])
    actual = {r["file"] for r in rows}
    missing = sorted(existing - actual)
    changed = sorted(r["file"] for r in rows if r["file"] in existing and r["sha256"] != previous["file_sha256"][r["file"]])
    base_gate = compare094(static, previous["risk_baseline"])
    gates = {
        "all_baseline_files_retained": not missing,
        "all_package_files_compiled": static["files"] == static["compiled_files"],
        "zero_long_functions": static["metrics"].get("long_function_review", 0) == 0,
        "zero_wildcard_imports": static["metrics"].get("wildcard_import_review", 0) == 0,
        "all_def_parameters_and_returns_annotated": not signature_total["missing_parameter"] and not signature_total["missing_return"],
        "u094_safety_gate": base_gate["passed"],
    }
    return {
        "revision": "U095",
        "baseline_revision": "U094",
        "baseline_tree_sha256": previous["tree_sha256"],
        "tree_sha256": static["tree_sha256"],
        "files": static["files"],
        "compiled_files": static["compiled_files"],
        "metrics": static["metrics"],
        "signature_metrics": dict(signature_total),
        "missing_baseline_files": missing,
        "changed_baseline_files": changed,
        "new_files": sorted(actual - existing),
        "gates": gates,
        "passed": all(gates.values()),
        "u094_gate": base_gate,
        "limitations": ["Any counts are explicit unresolved typing precision, not proven type safety.",
                        "Lambda signatures cannot be annotated in Python syntax.",
                        "SOLID is a behavioral design property; passing static gates is not a proof of universal compliance."],
        "rows": rows,
    }


@instrument("u095_whole_tree_audit")
def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("eda"))
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    previous = json.loads(args.baseline.read_text())
    report = audit(args.root, previous)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    atomic_json(args.output, report)
    print(json.dumps({k: v for k, v in report.items() if k not in ("rows", "changed_baseline_files")}))
    return int(not report["passed"])


if __name__ == "__main__":
    raise SystemExit(run_cli(main))
