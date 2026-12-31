"""Boundary conditions and material libraries (register item 5).

Boundary conditions (used by fvm.py, ns2d.py and fea.py):
    Dirichlet(value | f(x,t)), Neumann(flux | f), Robin(h, T_inf) (convective), Symmetry, Periodic(partner),
    VelocityInlet(profile), PressureOutlet(p, backflow_value), ConvectiveOutlet(Uc), Wall(no_slip | slip | moving),
    Traction(t), Fixed(dofs), Pressure(p) for structures.

Materials:
    Fluids with temperature dependence: air (Sutherland viscosity, ideal-gas density), water (Vogel viscosity,
    IAPWS-like polynomial density/cp/k), engine oil (Andrade), glycol-water 50/50, user tables (interpolated).
    Solids: linear elastic (isotropic, orthotropic), J2 elasto-plastic with linear / Voce hardening, neo-Hookean
    hyperelastic, Norton creep, thermal properties.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np

from eda.reuse_bio.cfd_core.errors import ConfigurationError

Val = float | Callable[..., float | np.ndarray]


def evaluate(v: Val, x: np.ndarray, t: float = 0.0) -> np.ndarray:
    if callable(v):
        return np.asarray(v(x, t), float) * np.ones(len(x))
    return np.full(len(x), float(v))


@dataclass
class Dirichlet:
    value: Val


@dataclass
class Neumann:
    flux: Val  # outward normal flux (positive leaves the domain)


@dataclass
class Robin:
    h: float
    t_inf: Val


@dataclass
class Symmetry:
    pass


@dataclass
class Periodic:
    partner: str
    offset: tuple[float, ...] = ()


@dataclass
class VelocityInlet:
    profile: Val  # normal velocity magnitude (into the domain)
    turbulence_intensity: float = 0.05
    length_scale: float = 0.01


@dataclass
class PressureOutlet:
    p: float = 0.0
    backflow_stabilisation: bool = True  # removes inflow kinetic energy (Bazilevs et al. 2009) to prevent blow-up


@dataclass
class ConvectiveOutlet:
    uc: float | None = None  # convective velocity; None = local mean outlet velocity (Orlanski-type)


@dataclass
class Wall:
    kind: str = "no_slip"  # no_slip | slip | moving
    velocity: tuple[float, ...] = ()
    thermal: Dirichlet | Neumann | Robin | None = None


@dataclass
class Traction:
    t: tuple[float, ...]


@dataclass
class Fixed:
    dofs: tuple[int, ...] = (0, 1, 2)
    value: tuple[float, ...] = ()


@dataclass
class Pressure:
    p: float


# ---- fluids ----------------------------------------------------------------------------------------------------------
@dataclass
class Fluid:
    name: str
    rho: Callable[[float], float]
    mu: Callable[[float], float]
    cp: Callable[[float], float]
    k: Callable[[float], float]
    valid_K: tuple[float, float]

    def props(self: Fluid, T: float) -> dict:
        if not self.valid_K[0] <= T <= self.valid_K[1]:
            raise ConfigurationError(f"{self.name} properties valid {self.valid_K} K", context={"T": T})
        r, m, c, kk = self.rho(T), self.mu(T), self.cp(T), self.k(T)
        return {"rho": r, "mu": m, "nu": m / r, "cp": c, "k": kk, "Pr": m * c / kk, "alpha": kk / (r * c)}


def _sutherland(T: float) -> float:
    return 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)


FLUIDS: dict[str, Fluid] = {
    "air": Fluid(
        "air",
        lambda T: 101325 / (287.05 * T),
        _sutherland,
        lambda T: 1002.5 + 275e-6 * (T - 200) ** 2,
        lambda T: 2.646e-3 * T**1.5 / (T + 245.4 * 10 ** (-12 / T)),
        (150.0, 1500.0),
    ),
    "water": Fluid(
        "water",
        lambda T: 1000 * (1 - (T - 277.13) ** 2 * (T - 277.13 + 288.9414) / (508929.2 * (T - 277.13 + 68.12963))),
        lambda T: 2.414e-5 * 10 ** (247.8 / (T - 140)),
        lambda T: (
            4217.4
            - 3.720283 * (T - 273.15)
            + 0.1412855 * (T - 273.15) ** 2
            - 2.654387e-3 * (T - 273.15) ** 3
            + 2.093236e-5 * (T - 273.15) ** 4
        ),
        lambda T: -0.5752 + 6.397e-3 * T - 8.151e-6 * T * T,
        (274.0, 370.0),
    ),
    "engine_oil": Fluid(
        "engine_oil",
        lambda T: 1068 - 0.6 * T,
        lambda T: 0.0001 * math.exp(1800 * (1 / T - 1 / 573)) * 3.0,
        lambda T: 800 + 3.5 * T,
        lambda T: 0.16 - 7e-5 * (T - 273),
        (273.0, 430.0),
    ),
    "glycol50": Fluid(
        "glycol50",
        lambda T: 1082 - 0.4 * (T - 273),
        lambda T: 6.0e-3 * math.exp(-0.035 * (T - 273)) + 3e-4,
        lambda T: 3300 + 3 * (T - 273),
        lambda T: 0.37 + 6e-4 * (T - 273),
        (250.0, 380.0),
    ),
}


def table_fluid(name: str, T: list[float], rho: list[float], mu: list[float], cp: list[float], k: list[float]) -> Fluid:
    def f(arr: list[float]) -> Callable[[float], float]:
        return lambda x: float(np.interp(x, T, arr))

    return Fluid(name, f(rho), f(mu), f(cp), f(k), (min(T), max(T)))


# ---- solids ----------------------------------------------------------------------------------------------------------
@dataclass
class Solid:
    name: str
    E: float
    nu: float
    rho: float
    alpha: float = 0.0
    k: float = 0.0
    cp: float = 0.0
    yield_stress: float = float("inf")
    hardening: str = "linear"  # linear | voce
    H: float = 0.0  # linear hardening modulus
    voce: tuple[float, float] = (0.0, 0.0)  # (Q, b): sigma_y = s0 + H ep + Q (1 - exp(-b ep))
    hyperelastic: bool = False
    norton: tuple[float, float, float] = (0.0, 1.0, 0.0)  # A, n, Q
    orthotropic: dict = field(default_factory=dict)

    @property
    def lame(self: Solid) -> tuple[float, float]:
        return self.E * self.nu / ((1 + self.nu) * (1 - 2 * self.nu)), self.E / (2 * (1 + self.nu))

    def flow_stress(self: Solid, ep: float) -> float:
        s = self.yield_stress + self.H * ep
        if self.hardening == "voce":
            s += self.voce[0] * (1 - math.exp(-self.voce[1] * ep))
        return s

    def D(self: Solid, dim: int = 3, plane: str = "strain") -> np.ndarray:
        E, nu = self.E, self.nu
        if dim == 2 and plane == "stress":
            return E / (1 - nu * nu) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
        lam, mu = self.lame
        if dim == 2:
            return np.array([[lam + 2 * mu, lam, 0], [lam, lam + 2 * mu, 0], [0, 0, mu]])
        D = np.zeros((6, 6))
        D[:3, :3] = lam
        D[np.arange(3), np.arange(3)] += 2 * mu
        D[3:, 3:] = np.eye(3) * mu
        return D


SOLIDS: dict[str, Solid] = {
    "steel_s355": Solid("steel_s355", 210e9, 0.3, 7850, 12e-6, 50, 460, 355e6, "linear", 2.0e9),
    "stainless_316": Solid("stainless_316", 193e9, 0.3, 8000, 16e-6, 16, 500, 205e6, "voce", 1.0e9, (300e6, 8.0)),
    "aluminium_6061": Solid("aluminium_6061", 69e9, 0.33, 2700, 23e-6, 167, 896, 276e6, "linear", 0.7e9),
    "titanium_6al4v": Solid("titanium_6al4v", 114e9, 0.34, 4430, 8.6e-6, 6.7, 526, 880e6, "linear", 1.0e9),
    "copper": Solid("copper", 117e9, 0.34, 8960, 17e-6, 400, 385, 70e6, "voce", 0.2e9, (150e6, 10.0)),
    "rubber_nh": Solid("rubber_nh", 6e6, 0.49, 1100, 2e-4, 0.2, 2000, hyperelastic=True),
    "p91_creep": Solid("p91_creep", 170e9, 0.3, 7770, 12.5e-6, 26, 600, 400e6, norton=(1e-38, 9.0, 0.0)),
}


def self_check() -> dict:
    a, w = FLUIDS["air"].props(300.0), FLUIDS["water"].props(300.0)
    return {
        "air_rho_300K": a["rho"],
        "air_mu_300K": a["mu"],
        "air_Pr": a["Pr"],
        "water_rho_300K": w["rho"],
        "water_mu_300K": w["mu"],
        "water_Pr": w["Pr"],
        "steel_D_symmetric": bool(np.allclose(SOLIDS["steel_s355"].D(), SOLIDS["steel_s355"].D().T)),
    }
