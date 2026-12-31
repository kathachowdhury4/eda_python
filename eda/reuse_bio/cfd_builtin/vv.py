"""Automated numerical verification and validation with acceptance gates (register item 7).

* Method of manufactured solutions (MMS): diffusion on unstructured meshes (fvm), steady Navier-Stokes with a
  Taylor-Green-type manufactured field (ns2d via body forcing replaced by the exact transient decay solution).
* Grid convergence index (Roache / ASME V&V 20): observed order p, extrapolated value, GCI_fine, asymptotic ratio.
* Benchmarks with published reference data: Ghia lid-driven cavity (Re 100), plane Poiseuille, Taylor-Green vortex
  decay, backward-facing step reattachment, de Vahl Davis natural convection Nu (Ra 1e3), FEA patch test, cantilever
  (Euler-Bernoulli), J2 uniaxial, linear-elastic Lame cylinder.
* Acceptance gates: each case has a metric, a tolerance and a gate (order >= p_min, error <= tol, GCI <= tol);
  ``run_all`` writes a JSON record; nothing is "validated" without a human sign-off (validation.signoff).
"""

from __future__ import annotations

import datetime as dt
import json
import math
import time
from collections.abc import Callable
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np


def gci(f: tuple[float, float, float], r: float | tuple[float, float] = 2.0, Fs: float = 1.25) -> dict:
    """Three-grid GCI (fine, medium, coarse) with refinement ratio r (or (r21, r32))."""
    f1, f2, f3 = f
    r21, r32 = (r, r) if np.isscalar(r) else r
    e21, e32 = f2 - f1, f3 - f2
    if e21 == 0 or e32 == 0 or e32 / e21 <= 0:
        return {"p": float("nan"), "f_ext": float("nan"), "gci_fine": float("nan"), "converged": "oscillatory"}
    p = abs(math.log(abs(e32 / e21))) / math.log(r21)
    for _ in range(50):  # iterate for non-constant ratios
        q = math.log((r21**p - np.sign(e32 / e21)) / (r32**p - np.sign(e32 / e21)))
        p = abs(math.log(abs(e32 / e21)) + q) / math.log(r21)
    f_ext = (r21**p * f1 - f2) / (r21**p - 1)
    gci_f = Fs * abs((f1 - f2) / f1) / (r21**p - 1)
    gci_m = Fs * abs((f2 - f3) / f2) / (r32**p - 1)
    return {
        "p": p,
        "f_ext": f_ext,
        "gci_fine": gci_f,
        "asymptotic_ratio": gci_m / (r21**p * gci_f),
        "converged": "monotone",
    }


@dataclass
class GateResult:
    case: str
    metric: str
    value: float
    gate: str
    passed: bool
    reference: str
    seconds: float


def _mms_fvm() -> tuple[float, str]:
    from .fvm import self_check

    return self_check()["observed_order"], "MMS sin(pi x) sin(pi y), unstructured triangles"


def _ghia() -> tuple[float, str]:
    from .ns2d import GHIA_RE100, lid_driven_cavity

    ns = lid_driven_cavity(48).run(steady_tol=1e-5, max_steps=60000)
    y, u = ns.centerline_u()
    return float(np.abs(np.interp(GHIA_RE100[0], y, u) - GHIA_RE100[1]).max()), "Ghia, Ghia & Shin (1982) Re 100"


def _poiseuille() -> tuple[float, str]:
    from .ns2d import BC, NS2D

    prof = lambda y: 6 * y * (1 - y)  # noqa: E731
    ns = NS2D(6.0, 1.0, 60, 16, 0.05, {"W": BC("inlet", prof), "E": BC("outlet"), "S": BC("wall"), "N": BC("wall")})
    ns.run(steady_tol=1e-6, max_steps=60000)
    u = ns.u[-11, 1:-1]
    return float(np.abs(u - prof(ns.yc)).max() / 1.5), "plane Poiseuille, exact parabola (fully developed)"


def _taylor_green() -> tuple[float, str]:
    from .ns2d import BC, NS2D

    n, nu = 32, 0.01
    L = 2 * np.pi
    ns = NS2D(L, L, n, n, nu, {"W": BC("periodic"), "E": BC("periodic"), "S": BC("slip"), "N": BC("slip")})
    # periodic in x, slip walls in y: the shear wave u = cos(y) e^{-nu t} satisfies du/dy = 0 at y = 0, 2 pi
    ns.u[:, 1:-1] = np.cos(ns.yc)[None, :]
    ns.v[:] = 0.0
    T = 2.0
    ns.run(t_end=T, steady_tol=None)
    exact = np.cos(ns.yc) * np.exp(-nu * T)
    return float(np.abs(ns.u[n // 2, 1:-1] - exact).max() / np.exp(-nu * T)), "viscous shear-wave decay exp(-nu t)"


def _bfs() -> tuple[float, str]:
    from .ns2d import backward_facing_step

    ns = backward_facing_step(Re=50, n_per_h=12, L_over_h=10).run(steady_tol=1e-5, max_steps=80000)
    return ns.reattachment(0) / 0.5, "BFS ER=2, Re_2S=100: x_r/S ~ 3 (Armaly et al. 1983 trend; gate 2.5-3.5)"


def _patch() -> tuple[float, str]:
    from .fea import self_check

    r = self_check()
    _patch.cache = r
    return r["patch_test_sigma_xx_error"], "constant-stress patch test, distorted quads"


def _cantilever() -> tuple[float, str]:
    r = getattr(_patch, "cache", None)
    if r is None:
        from .fea import self_check

        r = self_check()
    return abs(r["cantilever_tip_vs_beam_theory"] - 1.0), "hex8 cantilever vs Euler-Bernoulli (shear-locking bound 6 %)"


def _plastic() -> tuple[float, str]:
    r = getattr(_patch, "cache", None)
    if r is None:
        from .fea import self_check

        r = self_check()
    return r["plastic_uniaxial_stress_error"], "J2 uniaxial bar, linear hardening closed form"


def _lame() -> tuple[float, str]:
    """Thick cylinder under internal pressure (plane strain, quarter model): radial displacement at the bore."""
    from .bcs_materials import SOLIDS
    from .fea import FEModel
    from .mesh import Mesh

    a, b, p = 1.0, 2.0, 1e6
    nr, nt = 16, 24
    r = np.linspace(a, b, nr + 1)
    th = np.linspace(0, np.pi / 2, nt + 1)
    R, TH = np.meshgrid(r, th, indexing="ij")
    P = np.c_[(R * np.cos(TH)).ravel(), (R * np.sin(TH)).ravel()]
    nid = lambda i, j: i * (nt + 1) + j  # noqa: E731
    Q = np.array([[nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)] for i in range(nr) for j in range(nt)])
    m = Mesh(P, Q, "quad")
    mat = SOLIDS["steel_s355"]
    fe = FEModel(m, mat, "strain")
    fe.fix_nodes(np.where(np.isclose(P[:, 1], 0))[0], (1,))
    fe.fix_nodes(np.where(np.isclose(P[:, 0], 0, atol=1e-12))[0], (0,))
    m.tag_boundary("bore", lambda c: np.abs(np.linalg.norm(c, axis=1) - a * np.cos(np.pi / 4 / nt)) < 0.02)
    fe.pressure("bore", p)
    u = fe.solve_linear()
    E, nu = mat.E, mat.nu
    ur_exact = (1 + nu) * p * a**2 / (E * (b**2 - a**2)) * ((1 - 2 * nu) * a + b**2 / a)
    bore = np.isclose(np.linalg.norm(P, axis=1), a)
    ur = np.mean(np.einsum("ij,ij->i", u.reshape(-1, 2)[bore], P[bore] / a))
    return abs(ur - ur_exact) / ur_exact, "Lame thick cylinder, plane strain"


def _natural_convection() -> tuple[float, str]:
    """Differentially heated square cavity, Ra = 1e3, Pr = 0.71: mean hot-wall Nu = 1.118 (de Vahl Davis 1983)."""
    from .ns2d import BC, NS2D

    n, Pr, Ra = 32, 0.71, 1e3
    alpha = 1.0
    nu = Pr * alpha
    g_beta = Ra * nu * alpha  # L = dT = 1
    ns = NS2D(
        1.0,
        1.0,
        n,
        n,
        nu,
        {"W": BC("wall", temperature=1.0), "E": BC("wall", temperature=0.0), "S": BC("wall"), "N": BC("wall")},
        gravity=(0.0, -g_beta),
        beta=1.0,
        T_ref=0.5,
        alpha=alpha,
    )
    ns.T[:] = 0.5
    ns.run(steady_tol=1e-5, max_steps=100000)
    Nu = float(np.mean((1.0 - ns.T[0]) / (0.5 * ns.hx)))
    return abs(Nu - 1.118) / 1.118, "de Vahl Davis (1983) Ra 1e3 mean Nu 1.118"


CASES: list[tuple[str, Callable[[], tuple[float, str]], str, Callable[[float], bool]]] = [
    ("MMS-FVM-unstructured", _mms_fvm, "observed order >= 1.8", lambda v: v >= 1.8),
    ("Ghia-cavity-Re100", _ghia, "max |u - u_ref| <= 0.02", lambda v: v <= 0.02),
    ("Poiseuille", _poiseuille, "max rel error <= 0.01", lambda v: v <= 0.01),
    ("Shear-wave-decay", _taylor_green, "max rel error <= 0.02", lambda v: v <= 0.02),
    ("BFS-reattachment", _bfs, "2.5 <= x_r/S <= 3.5", lambda v: 2.5 <= v <= 3.5),
    ("deVahlDavis-Ra1e3", _natural_convection, "rel Nu error <= 0.03", lambda v: v <= 0.03),
    ("FEA-patch", _patch, "error <= 1e-10", lambda v: v <= 1e-10),
    ("FEA-cantilever", _cantilever, "|ratio - 1| <= 0.06", lambda v: v <= 0.06),
    ("FEA-J2-uniaxial", _plastic, "error <= 1e-8", lambda v: v <= 1e-8),
    ("FEA-Lame-cylinder", _lame, "rel error <= 0.01", lambda v: v <= 0.01),
]


def run_all(out: str | Path | None = None, only: list[str] | None = None) -> list[GateResult]:
    res = []
    for name, fn, gate, ok in CASES:
        if only and name not in only:
            continue
        t0 = time.time()
        try:
            v, ref = fn()
            res.append(GateResult(name, "metric", float(v), gate, bool(ok(v)), ref, round(time.time() - t0, 2)))
        except Exception as e:  # noqa: BLE001 -- every failure is reported as a failed gate
            res.append(
                GateResult(
                    name, "error", float("nan"), gate, False, f"{type(e).__name__}: {e}", round(time.time() - t0, 2)
                )
            )
    if out:
        Path(out).write_text(
            json.dumps(
                {
                    "run_at": dt.datetime.now().isoformat(timespec="seconds"),
                    "results": [asdict(r) for r in res],
                    "signoff": [],
                },
                indent=1,
            )
        )
    return res


if __name__ == "__main__":
    for r in run_all("cfd_builtin_vv_results.json"):
        print(
            f"{'PASS' if r.passed else 'FAIL'}  {r.case:<24} {r.value:<12.4g} {r.gate:<26} {r.seconds:>6}s  {r.reference}"
        )
