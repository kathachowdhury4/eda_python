"""Ready-made fluid regions and bodies, in metres: pipes, ducts, bends, a venturi tube, simple bodies, and a small
library of CAD parts (flow3d/parts/*.step with their triangles in *.npz, so no CAD program is needed to use them)."""

from __future__ import annotations

import math
from collections.abc import Callable
from pathlib import Path

import numpy as np

from .errors import GeometryError
from .geometry import Part, box_soup

PARTS = Path(__file__).parent / "parts"
ROUND = 72  # triangles around a circle


def _positive(**kw: float) -> None:
    for k, v in kw.items():
        if not (isinstance(v, (int, float)) and math.isfinite(v) and 0 < v <= 1000):
            raise GeometryError(f"{k} must be between 0 and 1000 m", context={k: v})


def _sweep(centres: np.ndarray, normals: np.ndarray, side: np.ndarray, radii: np.ndarray, title: str) -> Part:
    """Round tube along a line of centres. Faces: inlet (first end), outlet (last end), wall."""
    th = np.linspace(0, 2 * np.pi, ROUND, endpoint=False)
    rings = []
    for c, n, s, r in zip(centres, normals, side, radii):
        t = np.cross(n, s)
        rings.append(c + r * (np.cos(th)[:, None] * s + np.sin(th)[:, None] * t))
    soup, ids = [], []
    j = np.arange(ROUND)
    k = (j + 1) % ROUND
    for a, b in zip(rings[:-1], rings[1:]):
        soup += [np.stack([a[j], a[k], b[k]], 1), np.stack([a[j], b[k], b[j]], 1)]
        ids += [2] * (2 * ROUND)
    first, last = np.broadcast_to(centres[0], (ROUND, 3)), np.broadcast_to(centres[-1], (ROUND, 3))
    soup += [np.stack([first, rings[0][k], rings[0][j]], 1), np.stack([last, rings[-1][j], rings[-1][k]], 1)]
    ids += [0] * ROUND + [1] * ROUND
    return Part.from_soup(np.concatenate(soup), np.array(ids), ["inlet", "outlet", "wall"], title)


def pipe(diameter: float = 0.05, length: float = 0.3, tilt_deg: float = 0.0) -> Part:
    """Straight round pipe along x; tilt_deg turns it in the x-y plane."""
    _positive(diameter=diameter, length=length)
    n = max(2, int(round(length / diameter)) + 1)
    a = math.radians(tilt_deg)
    d = np.array([math.cos(a), math.sin(a), 0.0])
    c = np.linspace(0, length, n)[:, None] * d
    return _sweep(c, np.tile(d, (n, 1)), np.tile([0.0, 0, 1], (n, 1)), np.full(n, diameter / 2), "pipe")


def venturi(diameter: float = 0.05, throat: float = 0.025, length: float = 0.3) -> Part:
    """Pipe with a smooth narrow throat in the middle."""
    _positive(diameter=diameter, throat=throat, length=length)
    if throat >= diameter:
        raise GeometryError("the throat must be narrower than the pipe")
    x = np.linspace(0, length, 81)
    s = np.clip(np.abs(x / length - 0.45) / 0.22, 0, 1)
    r = throat / 2 + (diameter - throat) / 2 * (3 * s**2 - 2 * s**3)
    n = len(x)
    return _sweep(np.c_[x, 0 * x, 0 * x], np.tile([1.0, 0, 0], (n, 1)), np.tile([0.0, 0, 1], (n, 1)), r, "venturi tube")


def bend(diameter: float = 0.05, radius: float = 0.1, straight: float = 0.1, angle_deg: float = 90.0) -> Part:
    """Pipe bend with a straight piece before and after; radius is measured to the centre line."""
    _positive(diameter=diameter, radius=radius, straight=straight)
    if radius <= diameter / 2:
        raise GeometryError("the bend radius must be larger than half the diameter")
    if not 5 <= angle_deg <= 180:
        raise GeometryError("the bend angle must be between 5 and 180 degrees")
    m = max(6, int(angle_deg / 5))
    a = np.linspace(0, math.radians(angle_deg), m + 1)
    arc = np.c_[straight + radius * np.sin(a), radius * (1 - np.cos(a)), 0 * a]
    tang = np.c_[np.cos(a), np.sin(a), 0 * a]
    c = np.vstack([[0, 0, 0], arc, arc[-1] + straight * tang[-1]])
    t = np.vstack([tang[0], tang, tang[-1]])
    n = len(c)
    return _sweep(c, t, np.tile([0.0, 0, 1], (n, 1)), np.full(n, diameter / 2), "pipe bend")


def duct(length: float = 0.4, width: float = 0.1, height: float = 0.1) -> Part:
    """Straight rectangular duct along x."""
    _positive(length=length, width=width, height=height)
    soup, side = box_soup(np.zeros(3), np.array([length, width, height]))
    return Part.from_soup(soup, side, ["inlet", "outlet", "left wall", "right wall", "bottom", "top"], "duct")


def box(length: float = 0.1, width: float = 0.1, height: float = 0.1) -> Part:
    _positive(length=length, width=width, height=height)
    soup, side = box_soup(np.zeros(3), np.array([length, width, height]))
    return Part.from_soup(soup, side, ["front", "back", "left", "right", "bottom", "top"], "block")


def sphere(diameter: float = 0.1) -> Part:
    from eda.reuse_cfd.mesh3d.tet import icosphere

    _positive(diameter=diameter)
    s = icosphere(diameter / 2, 4)
    return Part.from_soup(s, np.zeros(len(s), int), ["ball surface"], "ball")


def cylinder(diameter: float = 0.1, length: float = 0.4) -> Part:
    """Round bar with its axis along y (across the wind)."""
    _positive(diameter=diameter, length=length)
    p = pipe(diameter, length)
    rot = np.array([[0.0, -1, 0], [1, 0, 0], [0, 0, 1]])
    q = p.points @ rot.T
    return Part(q, p.tris, p.face, ["left end", "right end", "round surface"], "round bar")


def bar_in_channel(diameter: float = 0.01) -> Part:
    """Round bar across a wide flat channel; one side is a little wider, so that vortices start by themselves."""
    _positive(diameter=diameter)
    return bar_channel(4, 12, 4.5, 0.3, more=0.4).scaled(diameter)


def bar_channel(before: float = 10, after: float = 20, side: float = 10, depth: float = 0.3, more: float = 0.0) -> Part:
    """Round bar of diameter 1 across a wide channel of small depth (a flat flow problem), in
    multiples of the diameter; `more` makes one side wider."""
    ang = np.linspace(0, 2 * np.pi, 72, endpoint=False)
    corner = [math.atan2(b, a) % (2 * np.pi) for a in (-before, after) for b in (-side, side + more)]
    ang = np.unique(np.round(np.r_[ang, corner], 12))
    c, s = np.cos(ang), np.sin(ang)
    with np.errstate(divide="ignore"):
        k = np.minimum(
            np.where(c > 0, after, before) / np.maximum(np.abs(c), 1e-12),
            np.where(s > 0, side + more, side) / np.maximum(np.abs(s), 1e-12),
        )
    ring, rim = 0.5 * np.c_[c, s], np.c_[k * c, k * s]
    tri, face = [], []

    def quad(a: np.ndarray, b: np.ndarray, d: np.ndarray, e: np.ndarray, f: int) -> None:
        tri.extend([[a, b, d], [a, d, e]])
        face.extend([f, f])

    at = lambda p, z: np.r_[p, z]  # noqa: E731
    for i in range(len(ang)):
        j = (i + 1) % len(ang)
        m = 0.5 * (rim[i] + rim[j])
        wall = 0 if abs(m[0] + before) < 1e-9 else 1 if abs(m[0] - after) < 1e-9 else 2 if m[1] < 0 else 3
        quad(at(ring[i], 0), at(ring[j], 0), at(rim[j], 0), at(rim[i], 0), 4)
        quad(at(ring[i], depth), at(rim[i], depth), at(rim[j], depth), at(ring[j], depth), 5)
        quad(at(ring[i], 0), at(ring[i], depth), at(ring[j], depth), at(ring[j], 0), 6)
        quad(at(rim[i], 0), at(rim[j], 0), at(rim[j], depth), at(rim[i], depth), wall)
    names = ["inflow", "outflow", "side 1", "side 2", "floor", "ceiling", "bar"]
    p = Part.from_soup(np.array(tri), np.array(face), names, "round bar in a wide channel")
    p.focus = (np.array([-0.5, -0.5, 0.0]), np.array([0.5, 0.5, depth]))
    return p


def library(name: str) -> Part:
    """One of the CAD parts shipped with the product."""
    f = PARTS / f"{name}.npz"
    if not name.replace("_", "").isalnum() or not f.is_file():
        raise GeometryError("there is no library part with this name", context={"part": name, "known": known()})
    with np.load(f, allow_pickle=False) as d:
        return Part(
            d["points"].astype(float),
            d["tris"].astype(int),
            d["face"].astype(int),
            [str(s) for s in d["names"]],
            str(d["title"]),
        )


def known() -> list[str]:
    return sorted(p.stem for p in PARTS.glob("*.npz"))


def titles() -> dict[str, str]:
    """Library parts with their titles."""
    out = {}
    for k in known():
        with np.load(PARTS / f"{k}.npz", allow_pickle=False) as d:
            out[k] = str(d["title"])
    return out


BUILDERS: dict[str, Callable[..., Part]] = {
    "pipe": pipe,
    "bend": bend,
    "venturi": venturi,
    "duct": duct,
    "box": box,
    "sphere": sphere,
    "cylinder": cylinder,
    "bar_in_channel": bar_in_channel,
}


def build(name: str, sizes: dict | None = None) -> Part:
    """Shape by name with its sizes in metres and degrees; library parts take no sizes."""
    if name not in BUILDERS:
        return library(name)
    try:
        return BUILDERS[name](**{k: float(v) for k, v in (sizes or {}).items()})
    except (TypeError, ValueError) as exc:
        raise GeometryError("wrong sizes for this shape", context={"shape": name, "cause": str(exc)[:120]}) from exc
