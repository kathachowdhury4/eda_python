"""Reference tests of the three-dimensional flow solver. They give the evidence that the selector uses.

    python -m flow3d.benchmarks            run all tests and write flow3d/evidence.json (about 30 minutes)
    python -m flow3d.benchmarks pipe       run the tests whose name contains a word, without writing

Each row compares one number with a published value, once with the core model and once with the upgrade; the other
model choices are the same in both runs.
"""

from __future__ import annotations

import json
import math
import sys
import time
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from . import shapes
from .case import FlowCase
from .geometry import around
from .run import simulate
from .selector import CORE, EVIDENCE, UPGRADE


@dataclass(frozen=True)
class Test:
    name: str
    topic: str
    quantity: str
    exact: float
    source: str
    run: Callable[[dict], float]


def _pipe(tilt: float, cells: int) -> Callable[[dict], float]:
    d, u, re, length = 0.05, 0.1, 50.0, 0.25
    mu = 1000 * u * d / re
    exact = 32 * mu * u * length / d**2

    def go(pick: dict) -> float:
        c = FlowCase.from_dict(
            {
                "density": 1000,
                "viscosity": mu,
                "cells": cells,
                "faces": {"inlet": {"type": "inlet", "speed": u, "profile": "developed"}, "outlet": {"type": "outlet"}},
            }
        )
        return simulate(shapes.pipe(d, length, tilt), c, pick).report["pressure_drop"] / exact

    return go


def _pipe_heat(pick: dict) -> float:
    """Mixed temperature change in a pipe with warm walls, over the value of Hausen's formula."""
    d, u, re, pr, length = 0.05, 0.1, 50.0, 1.0, 0.4
    mu = 1000 * u * d / re
    c = FlowCase.from_dict(
        {
            "density": 1000,
            "viscosity": mu,
            "heat_capacity": 1000,
            "conductivity": mu * 1000 / pr,
            "heat": True,
            "start_temperature": 20,
            "cells": 20000,
            "tolerance": 3e-4,
            "faces": {
                "inlet": {"type": "inlet", "speed": u, "profile": "developed", "temperature": 20},
                "outlet": {"type": "outlet"},
                "wall": {"type": "wall", "temperature": 40},
            },
        }
    )
    t = simulate(shapes.pipe(d, length, 30), c, pick).report["openings"]["outlet"]["temperature"]
    gz = d * re * pr / length
    nu = 3.66 + 0.0668 * gz / (1 + 0.04 * gz ** (2 / 3))
    return (t - 20) / (20 * (1 - math.exp(-4 * nu * length / (d * re * pr))))


def _ball(re: float) -> Callable[[dict], float]:
    def go(pick: dict) -> float:
        part = around(shapes.sphere(1.0), 6, 12, 6)
        faces = {k: {"type": "slip"} for k in ("left side", "right side", "bottom side", "top side")}
        faces |= {"inflow side": {"type": "inlet", "speed": 1.0}, "outflow side": {"type": "outlet"}}
        c = FlowCase.from_dict({"density": 1, "viscosity": 1 / re, "faces": faces, "cells": 160_000})
        f = simulate(part, c, pick).report["faces"]["ball surface"]
        return (f["pressure_force"][0] + f["friction_force"][0]) / (math.pi / 8)

    return go


def ball_drag(re: float) -> float:
    return 24 / re * (1 + 0.15 * re**0.687)  # Schiller and Naumann (1933)


def _cavity(re: float) -> Callable[[dict], float]:
    """Lowest speed on the vertical middle line of a square space with a moving lid."""

    def go(pick: dict) -> float:
        part = shapes.box(1.0, 0.1, 1.0)
        faces = {"top": {"type": "moving", "velocity": [1, 0, 0]}, "left": {"type": "slip"}, "right": {"type": "slip"}}
        c = FlowCase.from_dict({"density": 1, "viscosity": 1 / re, "faces": faces, "cells": 7000, "tolerance": 3e-4})
        r = simulate(part, c, pick)
        x = r.grid.centres(0)
        wet = r.grid.centre_phi()[:, r.grid.n[1] // 2, :] > 0
        u = np.where(wet, r.speed[0][:, r.grid.n[1] // 2, :], 0)
        line = np.array([np.interp(0.5, x, u[:, k]) for k in range(u.shape[1])])
        k = int(line.argmin())  # parabola through the three lowest points
        a, b, d = line[k - 1], line[k], line[k + 1]
        return float(b - (a - d) ** 2 / (8 * (a - 2 * b + d)))

    return go


def bar_case(re: float, **more: object) -> FlowCase:
    faces = {k: {"type": "slip"} for k in ("side 1", "side 2", "floor", "ceiling")}
    faces |= {"inflow": {"type": "inlet", "speed": 1.0}, "outflow": {"type": "outlet"}}
    return FlowCase.from_dict({"density": 1, "viscosity": 1 / re, "faces": faces, "cells": 45_000, **more})


def _bar(re: float) -> Callable[[dict], float]:
    def go(pick: dict) -> float:
        f = simulate(shapes.bar_channel(), bar_case(re), pick).report["faces"]["bar"]
        return (f["pressure_force"][0] + f["friction_force"][0]) / (0.5 * 0.3)

    return go


def pipe_friction(re: float) -> float:
    """Friction factor of a smooth pipe (Prandtl, Colebrook)."""
    return brentq(lambda f: 1 / math.sqrt(f) + 2 * math.log10(2.51 / re / math.sqrt(f)), 1e-3, 0.2)


def _rough_flow(re: float) -> Callable[[dict], float]:
    def go(pick: dict) -> float:
        d, length = 0.1, 2.0
        c = FlowCase.from_dict(
            {
                "density": 1,
                "viscosity": d / re,
                "cells": 20_000,
                "max_steps": 1200,
                "faces": {
                    "inlet": {"type": "inlet", "speed": 1.0, "profile": "developed"},
                    "outlet": {"type": "outlet"},
                },
            }
        )
        r = simulate(shapes.pipe(d, length), c, pick)
        x = r.grid.centres(0)
        wet = np.isfinite(r.pressure)
        p = np.array([r.pressure[i][wet[i]].mean() if wet[i].any() else np.nan for i in range(len(x))])
        use = (x > 0.5 * length) & (x < 0.9 * length)
        return float(-np.polyfit(x[use], p[use], 1)[0] * d / 0.5)

    return go


TESTS = [
    Test("pipe, 6,000 cells", "walls", "pressure loss / exact", 1.0, "Hagen-Poiseuille formula", _pipe(0, 6000)),
    Test(
        "turned pipe, 6,000 cells", "walls", "pressure loss / exact", 1.0, "Hagen-Poiseuille formula", _pipe(30, 6000)
    ),
    Test(
        "turned pipe, 20,000 cells", "walls", "pressure loss / exact", 1.0, "Hagen-Poiseuille formula", _pipe(30, 20000)
    ),
    Test("warm turned pipe", "walls", "temperature rise / formula", 1.0, "Hausen formula", _pipe_heat),
    Test("ball, Reynolds number 20", "walls", "drag coefficient", ball_drag(20), "Schiller and Naumann", _ball(20)),
    Test("ball, Reynolds number 100", "walls", "drag coefficient", ball_drag(100), "Schiller and Naumann", _ball(100)),
    Test(
        "moving lid, Reynolds number 100",
        "scheme",
        "lowest speed on the middle line",
        -0.21090,
        "Ghia, Ghia and Shin, J. Comput. Phys. 48 (1982)",
        _cavity(100),
    ),
    Test(
        "moving lid, Reynolds number 400",
        "scheme",
        "lowest speed on the middle line",
        -0.32726,
        "Ghia, Ghia and Shin, J. Comput. Phys. 48 (1982)",
        _cavity(400),
    ),
    Test(
        "round bar, Reynolds number 40",
        "scheme",
        "drag coefficient",
        1.522,
        "Dennis and Chang, J. Fluid Mech. 42 (1970)",
        _bar(40),
    ),
    Test(
        "turbulent pipe, Reynolds number 10,000",
        "turbulence",
        "friction factor",
        pipe_friction(1e4),
        "Prandtl's smooth-pipe law",
        _rough_flow(1e4),
    ),
    Test(
        "turbulent pipe, Reynolds number 100,000",
        "turbulence",
        "friction factor",
        pipe_friction(1e5),
        "Prandtl's smooth-pipe law",
        _rough_flow(1e5),
    ),
    Test(
        "turbulent pipe, Reynolds number 1,000,000",
        "turbulence",
        "friction factor",
        pipe_friction(1e6),
        "Prandtl's smooth-pipe law",
        _rough_flow(1e6),
    ),
]


def run_test(t: Test) -> dict:
    base = {"walls": "cut", "scheme": "second", "turbulence": "none"}
    t0 = time.perf_counter()
    core, up = t.run({**base, t.topic: CORE[t.topic]}), t.run({**base, t.topic: UPGRADE[t.topic]})
    return {
        "name": t.name,
        "topic": t.topic,
        "quantity": t.quantity,
        "exact": t.exact,
        "core": core,
        "upgrade": up,
        "core_error": abs(core / t.exact - 1),
        "upgrade_error": abs(up / t.exact - 1),
        "source": t.source,
        "seconds": round(time.perf_counter() - t0, 1),
    }


def main(words: list[str]) -> int:
    rows = []
    for t in TESTS:
        if words and not any(w in t.name for w in words):
            continue
        r = run_test(t)
        rows.append(r)
        print(
            f"{r['name']:45s} exact {r['exact']:9.4g}  core {r['core']:9.4g} ({100 * r['core_error']:.1f} %)  "
            f"upgrade {r['upgrade']:9.4g} ({100 * r['upgrade_error']:.1f} %)  {r['seconds']} s",
            flush=True,
        )
    if not words:
        EVIDENCE.write_text(json.dumps({"tests": rows}, indent=1), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
