"""Runs a case: one solution, core against upgrade, or the same case on three meshes with an error estimate."""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import replace

from .case import FlowCase
from .geometry import Part
from .grid import make_grid
from .selector import decide, release
from .solver import Result, Solver

KINDS = ("run", "compare", "mesh")
Progress = Callable[[int, dict], None]


def simulate(part: Part, case: FlowCase, choice: dict | None = None, progress: Progress | None = None) -> Result:
    """One solution with the given models, or with those of the selector."""
    pick = choice or decide(part, case)["choice"]
    return Solver(make_grid(part, case), case, pick["walls"], pick["scheme"], pick["turbulence"], progress).run()


def pipeline(
    part: Part, case: FlowCase, kind: str = "run", progress: Callable[[str, int, dict], None] | None = None
) -> tuple:
    """Run the full pipeline. Returns (result, answer); answer holds the decision, the report and the extra study."""
    d = decide(part, case)
    tell = lambda name: (lambda s, i: progress(name, s, i)) if progress else None  # noqa: E731
    core = None
    if kind == "compare" and not d["is_core"]:
        core = simulate(part, case, d["core_choice"], tell("core")).report
    study = None
    if kind == "mesh":
        study = []
        for f in (0.42, 0.65):
            c = replace(case, cells=max(int(case.cells * f**3 * 2.2) if f < 0.5 else int(case.cells * f**2), 1500))
            study.append(simulate(part, c, d["choice"], tell(f"mesh {len(study) + 1} of 3")).report)
    res = simulate(part, case, d["choice"], tell("mesh 3 of 3" if kind == "mesh" else "released models"))
    if study is not None:
        study.append(res.report)
    answer = {"decision": d, "report": res.report, "core_report": core, "release": release(d, res.report, core)}
    if study:
        answer["mesh_study"] = mesh_error(study)
    return res, answer


def mesh_error(reports: list[dict]) -> list[dict]:
    """Expected error of the finest mesh from three meshes (grid convergence index, Celik et al., J. Fluids Eng. 130
    (2008), safety factor 1.25; the order is kept between 1 and 2)."""
    out = []
    size = [r["cells"] ** (-1 / 3) for r in reports]
    keys = [
        ("pressure_drop", "pressure loss, Pa"),
        ("top_speed", "highest speed, m/s"),
        ("largest_friction", "largest wall friction, Pa"),
    ]
    for key, title in keys:
        if key not in reports[-1]:
            continue
        v = [float(r[key]) for r in reports]
        r21 = size[1] / size[2]
        e21, e32 = v[1] - v[2], v[0] - v[1]
        p = 1.0
        if e21 * e32 > 0 and abs(e21) > 1e-12 * abs(v[2]):
            p = min(max(math.log(abs(e32 / e21)) / math.log(r21), 1.0), 2.0)
        gci = 1.25 * abs(e21) / max(abs(v[2]), 1e-300) / (r21**p - 1)
        out.append({"name": title, "cells": [r["cells"] for r in reports], "values": v, "order": p, "error": gci})
    return out
