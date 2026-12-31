"""Case-to-model qualification (register item 6).

For a client case, computes the governing dimensionless groups from its inputs and checks each candidate model's
validity envelope (Re, Ma, Pr, Ri, Kn, Bi, Fo, y+, Courant, volume fraction, Stokes number, slenderness...).
A mapping is QUALIFIED only if every required group is known and inside the envelope; otherwise the report names
the missing input or the violated limit. Verified mappings carry the reviewer and date (human-only, as elsewhere).
"""

from __future__ import annotations

import datetime as dt
import json
import math
from dataclasses import asdict, dataclass, field
from pathlib import Path

from eda.reuse_bio.cfd_core.errors import ReviewError

# model -> {group: (min, max)}; None bound = open
ENVELOPES: dict[str, dict[str, tuple[float | None, float | None]]] = {
    "ns2d_laminar": {"Re": (None, 2300.0), "Ma": (None, 0.3), "Kn": (None, 0.001)},
    "ns2d_ke_wallfn": {"Re": (1e4, None), "Ma": (None, 0.3), "y_plus": (30.0, 300.0)},
    "ns2d_sst": {"Re": (2e3, None), "Ma": (None, 0.3), "y_plus": (None, 300.0)},
    "ns2d_les_smagorinsky": {"Re": (1e3, None), "Ma": (None, 0.3), "Courant": (None, 1.0)},
    "flow3d_mixing_length": {"Re": (None, None), "Ma": (None, 0.3)},
    "boussinesq_buoyancy": {"beta_dT": (None, 0.1), "Ma": (None, 0.3)},
    "vof_two_phase": {"Ma": (None, 0.3), "We": (None, None), "Courant": (None, 0.5)},
    "drift_flux": {"alpha_d": (None, 0.3), "Stokes": (None, 1.0)},
    "lagrangian_particles": {"alpha_d": (None, 0.01), "Stokes": (None, None)},
    "cht_monolithic": {"Bi": (None, None), "Ma": (None, 0.3)},
    "fsi_partitioned_aitken": {"mass_ratio": (0.1, None), "Ma": (None, 0.3)},
    "fea_linear": {"strain": (None, 0.002), "stress_ratio": (None, 1.0)},
    "fea_j2_plastic": {"strain": (None, 0.2)},
    "fea_neo_hookean": {"strain": (None, 1.0)},
    "fvm_scalar": {"Pe_cell": (None, None)},
}


def groups(inputs: dict) -> dict[str, float]:
    """Dimensionless groups from whatever inputs are known (SI units)."""
    g: dict[str, float] = {}
    U, L, nu = inputs.get("U"), inputs.get("L"), inputs.get("nu")
    if nu is None and inputs.get("mu") and inputs.get("rho"):
        nu = inputs["mu"] / inputs["rho"]
    if U and L and nu:
        g["Re"] = U * L / nu
    if U and inputs.get("c"):
        g["Ma"] = U / inputs["c"]
    if inputs.get("mean_free_path") and L:
        g["Kn"] = inputs["mean_free_path"] / L
    if inputs.get("cp") and inputs.get("mu") and inputs.get("k"):
        g["Pr"] = inputs["cp"] * inputs["mu"] / inputs["k"]
    if inputs.get("h") and L and inputs.get("k_solid"):
        g["Bi"] = inputs["h"] * L / inputs["k_solid"]
    if inputs.get("beta") and inputs.get("dT"):
        g["beta_dT"] = inputs["beta"] * inputs["dT"]
    if g.get("Re") and inputs.get("y1"):
        cf = 0.074 * g["Re"] ** -0.2
        utau = U * math.sqrt(cf / 2)
        g["y_plus"] = utau * inputs["y1"] / nu
    if U and inputs.get("dt") and inputs.get("dx"):
        g["Courant"] = U * inputs["dt"] / inputs["dx"]
    if inputs.get("rho_p") and inputs.get("d_p") and U and L and inputs.get("mu"):
        g["Stokes"] = inputs["rho_p"] * inputs["d_p"] ** 2 * U / (18 * inputs["mu"] * L)
    for k in ("alpha_d", "strain", "stress_ratio", "mass_ratio", "We", "Pe_cell"):
        if k in inputs:
            g[k] = float(inputs[k])
    return g


@dataclass
class Qualification:
    case_id: str
    model: str
    status: str  # QUALIFIED | OUT_OF_ENVELOPE | INSUFFICIENT_INPUT
    groups: dict = field(default_factory=dict)
    violations: list[str] = field(default_factory=list)
    missing: list[str] = field(default_factory=list)
    verified_by: str = ""
    verified_on: str = ""


def qualify(case_id: str, model: str, inputs: dict) -> Qualification:
    env = ENVELOPES[model]
    g = groups(inputs)
    q = Qualification(case_id, model, "QUALIFIED", {k: g.get(k) for k in env})
    for k, (lo, hi) in env.items():
        if k not in g:
            if lo is not None or hi is not None:
                q.missing.append(k)
            continue
        v = g[k]
        if lo is not None and v < lo:
            q.violations.append(f"{k} = {v:.3g} < {lo:g}")
        if hi is not None and v > hi:
            q.violations.append(f"{k} = {v:.3g} > {hi:g}")
    if q.violations:
        q.status = "OUT_OF_ENVELOPE"
    elif q.missing:
        q.status = "INSUFFICIENT_INPUT"
    return q


def recommend(case_id: str, inputs: dict, candidates: list[str] | None = None) -> list[Qualification]:
    """All candidate models ranked: QUALIFIED first, then insufficient input, then out of envelope."""
    order = {"QUALIFIED": 0, "INSUFFICIENT_INPUT": 1, "OUT_OF_ENVELOPE": 2}
    out = [qualify(case_id, m, inputs) for m in (candidates or ENVELOPES)]
    return sorted(out, key=lambda q: (order[q.status], len(q.missing) + len(q.violations)))


class MappingRegister:
    """Human verification of case -> model mappings (JSON file)."""

    AUTOMATED = ("claude", "agent", "bot", "auto", "ai", "system")

    def __init__(self: MappingRegister, path: str | Path) -> None:
        self.path = Path(path)

    def load(self: MappingRegister) -> dict:
        return json.loads(self.path.read_text()) if self.path.exists() else {}

    def verify(self: MappingRegister, q: Qualification, reviewer: str, note: str = "") -> dict:
        if not reviewer.strip() or reviewer.strip().lower().split()[0] in self.AUTOMATED:
            raise ReviewError("mapping verification needs a named human reviewer")
        if q.status != "QUALIFIED":
            raise ReviewError(f"cannot verify a {q.status} mapping")
        reg = self.load()
        q.verified_by, q.verified_on = reviewer, dt.date.today().isoformat()
        reg[f"{q.case_id}|{q.model}"] = {**asdict(q), "note": note}
        self.path.write_text(json.dumps(reg, indent=1, default=str))
        return reg[f"{q.case_id}|{q.model}"]


def self_check() -> dict:
    lam = qualify("demo", "ns2d_laminar", {"U": 0.1, "L": 0.05, "nu": 1e-6, "c": 1480, "mean_free_path": 1e-10})
    turb = recommend("demo", {"U": 10, "L": 0.5, "nu": 1.5e-5, "c": 343, "y1": 1e-3})
    return {
        "laminar_status": lam.status,
        "laminar_Re": lam.groups["Re"],
        "turbulent_top3": [(q.model, q.status) for q in turb[:3]],
    }
