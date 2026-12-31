"""Core or upgrade: the pipeline of a three-dimensional flow run.

Steps: input -> core -> rule -> upgrade -> evidence -> selector -> release.

The core choice always stands unless (1) the rule says that the upgrade answers something in this case, and (2) the
measured error of the upgrade in the reference tests (evidence.json, written by flow3d.benchmarks) is clearly smaller
than the error of the core. The mathematics (conjugate gradients, multigrid, interpolation) is never upgraded; only the
three flow models below are.
"""

from __future__ import annotations

import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np

from .case import FlowCase
from .geometry import Part

EVIDENCE = Path(__file__).parent / "evidence.json"
BETTER = 0.8  # the upgrade must have at most 80 % of the core error
CORE = {"walls": "stepped", "scheme": "first", "turbulence": "mixing"}
UPGRADE = {"walls": "cut", "scheme": "second", "turbulence": "one_equation"}
TEXT = {
    "walls": {"title": "Wall shape", "stepped": "stair-step walls", "cut": "exact wall position (cut cells)"},
    "scheme": {
        "title": "Transport by the flow",
        "first": "first-order upwind",
        "second": "second-order upwind with limiter",
    },
    "turbulence": {
        "title": "Turbulence",
        "none": "none (laminar flow)",
        "mixing": "mixing length",
        "one_equation": "one-equation model",
    },
}
LAMINAR_PIPE, LAMINAR_BODY = 2300.0, 2.0e4


@lru_cache(maxsize=1)
def evidence() -> dict:
    try:
        return json.loads(EVIDENCE.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {"tests": []}


def errors(topic: str) -> tuple[float, float, int]:
    """Root-mean-square relative error of core and upgrade over the reference tests of one topic."""
    rows = [r for r in evidence()["tests"] if r["topic"] == topic]
    if not rows:
        return math.inf, math.inf, 0
    rms = lambda k: math.sqrt(sum(r[k] ** 2 for r in rows) / len(rows))  # noqa: E731
    return rms("core_error"), rms("upgrade_error"), len(rows)


def flow_numbers(part: Part, case: FlowCase) -> dict:
    """Reference speed, reference length and Reynolds number of the case."""
    table = {f["name"]: f for f in part.face_table()}
    best = {"speed": 0.0, "length": 0.0, "kind": "inside"}
    if part.focus is not None:
        size = float(np.sort(part.focus[1] - part.focus[0])[1])  # middle size of the body
        best = {"speed": 0.0, "length": size, "kind": "around"}
    for name, f in case.faces.items():
        t = table.get(name)
        if t is None:
            continue
        if f.type == "inlet":
            u = f.flow / t["area"] if f.flow else float(f.speed or 0)
            if best["kind"] == "around":
                best["speed"] = max(best["speed"], u)
            else:
                rim = sum(
                    float(np.linalg.norm(part.points[lp] - part.points[np.roll(lp, -1)], axis=1).sum())
                    for lp in part.loops(part.index(name))
                )
                d = 4 * t["area"] / max(rim, 1e-300)
                if u * d > best["speed"] * best["length"]:
                    best.update(speed=u, length=d)
    if best["speed"] == 0:
        size = float(np.sort(part.high - part.low)[1])
        v = [float(np.linalg.norm(f.velocity)) for f in case.faces.values() if f.velocity]
        ps = [f.pressure for f in case.faces.values() if f.type == "outlet"]
        if len(ps) > 1:
            v.append(math.sqrt(2 * (max(ps) - min(ps)) / case.density))
        ts = [f.temperature for f in case.faces.values() if f.temperature is not None] + [case.start_temperature]
        if case.heat and any(case.gravity):
            v.append(0.3 * math.sqrt(float(np.linalg.norm(case.gravity)) * case.expansion * (max(ts) - min(ts)) * size))
        best.update(speed=max(v or [0.0]), length=best["length"] or size)
    best["reynolds"] = best["speed"] * best["length"] / case.nu
    return best


def slanted_share(part: Part) -> float:
    """Share of the wall area that does not follow the grid directions."""
    av = part.area_vectors()
    a = np.linalg.norm(av, axis=1)
    along = np.abs(av).max(1) / np.maximum(a, 1e-300)
    use = np.ones(len(a), bool)
    if part.focus is not None:
        use = part.face >= 6
    return float(a[use & (along < 0.9999)].sum() / max(a[use].sum(), 1e-300))


def decide(part: Part, case: FlowCase) -> dict:
    """The models to use, with the reason for each and the seven pipeline steps in words."""
    num = flow_numbers(part, case)
    re = num["reynolds"]
    limit = LAMINAR_BODY if num["kind"] == "around" else LAMINAR_PIPE
    slant = slanted_share(part)
    vol = abs(part.signed_volume())
    h = (vol / case.cells) ** (1 / 3)
    if part.focus is not None:
        h = float((part.focus[1] - part.focus[0]).max()) / 15
    cell_re = num["speed"] * h / case.nu
    rules = {
        "walls": (
            slant > 0.01,
            f"{100 * slant:.0f} % of the wall area is round or slanted",
            "all walls follow the grid, so exact wall positions change nothing",
        ),
        "scheme": (
            cell_re > 2,
            f"the flow carries more than friction spreads (cell Reynolds number {cell_re:.3g})",
            f"friction spreads more than the flow carries (cell Reynolds number {cell_re:.3g})",
        ),
        "turbulence": (
            re > limit,
            f"the Reynolds number {re:.3g} is above {limit:g}: the flow is turbulent",
            f"the Reynolds number {re:.3g} is below {limit:g}: the flow is laminar and needs no turbulence model",
        ),
    }
    choice, rows = {}, []
    for k in ("walls", "scheme", "turbulence"):
        applies, yes, no = rules[k]
        core = CORE[k] if k != "turbulence" or applies else "none"
        ec, eu, n = errors(k)
        good = n > 0 and eu <= BETTER * ec
        wish = getattr(case, k)
        if wish != "auto":
            use, why = wish, "chosen by the user"
        elif applies and good:
            use, why = (
                UPGRADE[k],
                f"{yes}; in {n} reference tests the error falls from {100 * ec:.1f} % to {100 * eu:.1f} %",
            )
        elif applies:
            use, why = core, f"{yes}, but the reference tests do not show a clear gain"
        else:
            use, why = core, no
        choice[k] = use
        rows.append(
            {
                "topic": k,
                "title": TEXT[k]["title"],
                "core": core,
                "core_text": TEXT[k][core],
                "used": use,
                "used_text": TEXT[k][use],
                "upgraded": use != core and use == UPGRADE[k],
                "applies": bool(applies),
                "reason": why,
                "core_error": None if n == 0 else ec,
                "upgrade_error": None if n == 0 else eu,
                "tests": n,
            }
        )
    core_choice = {"walls": "stepped", "scheme": "first", "turbulence": "mixing" if rules["turbulence"][0] else "none"}
    if case.turbulence == "none":
        core_choice["turbulence"] = "none"
    up = [r["title"].lower() for r in rows if r["upgraded"]]
    steps = [
        {
            "step": "input",
            "text": f"speed {num['speed']:.4g} m/s, size {num['length']:.4g} m, Reynolds number {re:.4g}",
        },
        {"step": "core", "text": ", ".join(r["core_text"] for r in rows)},
        {
            "step": "rule",
            "text": "; ".join(f"{r['title'].lower()}: {'applies' if r['applies'] else 'not needed'}" for r in rows),
        },
        {
            "step": "upgrade",
            "text": ", ".join(TEXT[r["topic"]][UPGRADE[r["topic"]]] for r in rows if r["applies"]) or "none needed",
        },
        {
            "step": "evidence",
            "text": "; ".join(
                f"{r['title'].lower()}: {100 * r['core_error']:.1f} % core, {100 * r['upgrade_error']:.1f} % upgrade"
                for r in rows
                if r["applies"] and r["tests"]
            )
            or "not needed",
        },
        {"step": "selector", "text": ("upgrade for " + ", ".join(up)) if up else "core for everything"},
    ]
    return {
        "numbers": num,
        "choice": choice,
        "core_choice": core_choice,
        "rows": rows,
        "steps": steps,
        "is_core": choice == core_choice,
    }


def release(decision: dict, main: dict, core: dict | None) -> dict:
    """Last step: which result is given to the user, and how far core and upgrade are apart when both were run."""
    text = "the core result" if decision["is_core"] else "the result with the selected upgrades"
    out: dict = {"step": "release", "text": text + " is released", "changes": []}
    if core is not None:
        for name, a, b in _pairs(core, main):
            out["changes"].append({"name": name, "core": a, "released": b, "change": (b - a) / abs(a) if a else None})
    if not main.get("converged", True):
        out["text"] += "; warning: the flow did not become steady, use a run in time"
    return out


def _pairs(core: dict, main: dict) -> list[tuple[str, float, float]]:
    rows = []
    for key, title in (
        ("pressure_drop", "pressure loss, Pa"),
        ("top_speed", "highest speed, m/s"),
        ("largest_friction", "largest wall friction, Pa"),
    ):
        if key in core and key in main:
            rows.append((title, float(core[key]), float(main[key])))
    total = lambda r, a: sum(f["pressure_force"][a] + f["friction_force"][a] for f in r["faces"].values())  # noqa: E731
    for a, ax in enumerate("xyz"):
        c, m = total(core, a), total(main, a)
        if max(abs(c), abs(m)) > 1e-3 * max(abs(total(main, b)) for b in range(3)):
            rows.append((f"wall force {ax}, N", c, m))
    for k, v in main.get("openings", {}).items():
        if "temperature" in v and "temperature" in core["openings"].get(k, {}):
            rows.append((f"{k}: mixed temperature, degC", core["openings"][k]["temperature"], v["temperature"]))
    return rows
