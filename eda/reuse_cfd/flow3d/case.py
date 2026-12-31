"""Everything the user chooses for one flow run: fluid, faces, mesh, time and models, checked on creation."""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field, fields

from .errors import Flow3DError

FLUIDS = {  # 20 degC, 1 bar: density kg/m3, viscosity Pa s, conductivity W/m K, heat capacity J/kg K, expansion 1/K
    "air": (1.204, 1.825e-5, 0.02514, 1007.0, 3.43e-3),
    "water": (998.2, 1.002e-3, 0.598, 4182.0, 2.07e-4),
    "oil": (870.0, 0.087, 0.145, 1900.0, 7.0e-4),
}
KINDS = ("wall", "inlet", "outlet", "slip", "moving")
WALLS = ("stepped", "cut")
SCHEMES = ("first", "second")
TURBULENCE = ("none", "mixing", "one_equation")


def _num(name: str, v: object, lo: float, hi: float) -> float:
    try:
        x = float(v)  # type: ignore[arg-type]
    except (TypeError, ValueError) as exc:
        raise Flow3DError(f"{name} must be a number", context={"value": str(v)[:60]}) from exc
    if not (math.isfinite(x) and lo <= x <= hi):
        raise Flow3DError(f"{name} must be between {lo:g} and {hi:g}", context={"value": x})
    return x


@dataclass(frozen=True)
class FaceCondition:
    """What happens on one face. Speeds in m/s, flow in m3/s, pressure in Pa, temperature in degC, heat in W/m2."""

    type: str = "wall"
    speed: float | None = None  # inlet: normal speed into the fluid
    flow: float | None = None  # inlet: volume flow (used instead of speed)
    profile: str = "even"  # inlet: even or developed (highest in the middle)
    pressure: float = 0.0  # outlet
    velocity: tuple[float, float, float] | None = None  # moving wall
    temperature: float | None = None
    heat_flux: float | None = None

    @classmethod
    def from_dict(cls: type[FaceCondition], name: str, d: dict) -> FaceCondition:
        if not isinstance(d, dict) or set(d) - {f.name for f in fields(cls)}:
            raise Flow3DError("unknown setting for a face", context={"face": name, "settings": str(d)[:120]})
        kind = str(d.get("type", "wall"))
        if kind not in KINDS:
            raise Flow3DError("unknown kind of face", context={"face": name, "type": kind, "known": KINDS})
        o: dict = {"type": kind, "profile": str(d.get("profile", "even"))}
        if o["profile"] not in ("even", "developed"):
            raise Flow3DError("the inlet profile must be even or developed", context={"face": name})
        for k, lo, hi in (("speed", 0, 300), ("flow", 0, 1e5), ("temperature", -270, 3000), ("heat_flux", -1e7, 1e7)):
            if d.get(k) is not None:
                o[k] = _num(f"{name}: {k}", d[k], lo, hi)
        o["pressure"] = _num(f"{name}: pressure", d.get("pressure") or 0.0, -1e8, 1e8)
        if d.get("velocity") is not None:
            v = d["velocity"]
            if not isinstance(v, (list, tuple)) or len(v) != 3:
                raise Flow3DError("a wall velocity needs three numbers", context={"face": name})
            o["velocity"] = tuple(_num(f"{name}: velocity", x, -300, 300) for x in v)
        c = cls(**o)
        if kind == "inlet" and not (c.speed or c.flow):
            raise Flow3DError("an inlet needs a speed or a volume flow above zero", context={"face": name})
        if kind == "moving" and c.velocity is None:
            raise Flow3DError("a moving wall needs its velocity", context={"face": name})
        if c.temperature is not None and c.heat_flux is not None:
            raise Flow3DError("give a temperature or a heat flux, not both", context={"face": name})
        return c


@dataclass(frozen=True)
class FlowCase:
    """One complete case. `models` may be 'auto' (the selector decides) or fixed names."""

    faces: dict[str, FaceCondition] = field(default_factory=dict)
    density: float = 1.204
    viscosity: float = 1.825e-5
    conductivity: float = 0.02514
    heat_capacity: float = 1007.0
    expansion: float = 3.43e-3
    heat: bool = False
    gravity: tuple[float, float, float] = (0.0, 0.0, 0.0)
    start_temperature: float = 20.0
    cells: int = 60_000  # wanted number of fluid cells
    steady: bool = True
    end_time: float | None = None  # s, for a run in time
    frames: int = 20  # saved pictures of a run in time
    max_steps: int = 4000
    courant: float = 0.6
    tolerance: float = 1e-3
    walls: str = "auto"
    scheme: str = "auto"
    turbulence: str = "auto"

    @classmethod
    def from_dict(cls: type[FlowCase], d: dict) -> FlowCase:
        if not isinstance(d, dict):
            raise Flow3DError("the case must be a table of settings")
        d = dict(d)
        fluid = d.pop("fluid", None)
        if fluid is not None:
            if fluid not in FLUIDS:
                raise Flow3DError("unknown fluid", context={"fluid": str(fluid)[:40], "known": sorted(FLUIDS)})
            for k, v in zip(("density", "viscosity", "conductivity", "heat_capacity", "expansion"), FLUIDS[fluid]):
                d.setdefault(k, v)
        unknown = sorted(set(d) - {f.name for f in fields(cls)})
        if unknown:
            raise Flow3DError("unknown settings", context={"settings": unknown})
        raw = d.get("faces", {})
        if not isinstance(raw, dict):
            raise Flow3DError("faces must be a table of face names")
        o: dict = {"faces": {str(k): FaceCondition.from_dict(str(k), v) for k, v in raw.items()}}
        for k, lo, hi in (
            ("density", 1e-3, 3e4),
            ("viscosity", 1e-7, 1e4),
            ("conductivity", 1e-4, 1e4),
            ("heat_capacity", 1, 1e5),
            ("expansion", 0, 1),
            ("start_temperature", -270, 3000),
            ("courant", 0.05, 0.9),
            ("tolerance", 1e-6, 0.1),
        ):
            if k in d:
                o[k] = _num(k, d[k], lo, hi)
        for k, lo, hi in (("cells", 1000, 1_500_000), ("frames", 1, 60), ("max_steps", 5, 200_000)):
            if k in d:
                o[k] = int(_num(k, d[k], lo, hi))
        if d.get("end_time") is not None:
            o["end_time"] = _num("end_time", d["end_time"], 1e-9, 1e7)
        if "gravity" in d:
            g = d["gravity"]
            if not isinstance(g, (list, tuple)) or len(g) != 3:
                raise Flow3DError("gravity needs three numbers")
            o["gravity"] = tuple(_num("gravity", x, -1000, 1000) for x in g)
        for k in ("heat", "steady"):
            if k in d:
                if not isinstance(d[k], bool):
                    raise Flow3DError(f"{k} must be yes or no")
                o[k] = d[k]
        for k, known in (("walls", WALLS), ("scheme", SCHEMES), ("turbulence", TURBULENCE)):
            if k in d:
                if d[k] != "auto" and d[k] not in known:
                    raise Flow3DError(f"unknown choice for {k}", context={"known": ("auto", *known)})
                o[k] = d[k]
        c = cls(**o)
        if not c.steady and c.end_time is None:
            raise Flow3DError("a run in time needs its end time")
        kinds = [f.type for f in c.faces.values()]
        if "inlet" in kinds and "outlet" not in kinds:
            raise Flow3DError("fluid flows in but cannot leave: choose at least one outlet face")
        if not c.drives_flow():
            raise Flow3DError(
                "nothing moves the fluid: choose an inlet, two outlets with different pressure, a moving "
                "wall, or heat with gravity"
            )
        return c

    def drives_flow(self: FlowCase) -> bool:
        f = list(self.faces.values())
        push = {x.pressure for x in f if x.type == "outlet"}
        warm = self.heat and any(self.gravity) and any(x.temperature is not None or x.heat_flux for x in f)
        return any(x.type in ("inlet", "moving") for x in f) or len(push) > 1 or warm

    def to_dict(self: FlowCase) -> dict:
        d = asdict(self)
        d["faces"] = {k: {a: b for a, b in v.items() if b is not None} for k, v in d["faces"].items()}
        return d

    @property
    def nu(self: FlowCase) -> float:
        return self.viscosity / self.density
