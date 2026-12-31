"""Automatic mesh: a regular grid laid over the fluid region, with the exact position of the walls stored where the
surface cuts through cells.

Steps
  0. Inside a part all cells are equal; around a body they are small near it and grow towards the tunnel sides.
  1. Every inlet and outlet face is pushed outwards by a few cells, so the flow enters and leaves through whole cells.
  2. The signed distance to the surface (positive in the fluid) and the nearest face are found on a grid of half the
     cell size: exact point-to-triangle distance near the surface, inside / outside by counting ray crossings along
     all three axes (two of three votes).
  3. Pressure points sit in the cell centres, speeds in the middle of the cell sides (staggered grid of Harlow and
     Welch, Phys. Fluids 8 (1965)).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .case import FlowCase
from .errors import GeometryError, MeshSizeError
from .geometry import Part

EXTEND = 3  # cells added outside every opening
PAD = 2  # empty cells around the region
BAND = 1.25  # exact distances up to this many cells from the surface
GROW = 1.12  # growth of the cells away from a body
MAX_GRID = 12_000_000  # grid cells including empty ones
_CHUNK = 1_500_000


@dataclass
class Opening:
    """One inlet or outlet face as the solver sees it."""

    face: int
    name: str
    kind: str
    point: np.ndarray
    normal: np.ndarray  # out of the fluid
    area: float


@dataclass
class Grid:
    n: tuple[int, int, int]
    x: list[np.ndarray]  # coordinates of the half-grid lines along each axis (2n+1 values)
    phi: np.ndarray  # signed distance on the half grid (2n+1 points)
    near: np.ndarray  # nearest face number on the half grid (-1 far away)
    openings: list[Opening]
    zone: np.ndarray  # half grid: 0, or 1 + opening number for points beyond an opening
    part: Part
    names: list[str] = field(default_factory=list)

    def centre_phi(self: Grid) -> np.ndarray:
        return self.phi[1::2, 1::2, 1::2]

    def centres(self: Grid, axis: int) -> np.ndarray:
        return self.x[axis][1::2]

    def width(self: Grid, axis: int) -> np.ndarray:
        """Cell sizes along one axis."""
        return np.diff(self.x[axis][::2])

    def gap(self: Grid, axis: int) -> np.ndarray:
        """Distance between neighbouring cell centres at every cell side (n+1 values)."""
        w = self.width(axis)
        return np.r_[w[0], 0.5 * (w[1:] + w[:-1]), w[-1]]

    @property
    def h(self: Grid) -> np.ndarray:
        """Smallest cell size along each axis."""
        return np.array([self.width(a).min() for a in range(3)])

    @property
    def low(self: Grid) -> np.ndarray:
        return np.array([v[0] for v in self.x])

    @property
    def fluid_cells(self: Grid) -> int:
        return int(np.count_nonzero((self.centre_phi() > 0) & (self.zone[1::2, 1::2, 1::2] == 0)))


# ------------------------------------------------------------------------------------------------ preparation
def cell_size(part: Part, cells: int) -> float:
    vol = abs(part.signed_volume())
    return float((vol / cells) ** (1 / 3))


def _extend(part: Part, opens: list[Opening], reach: list[float]) -> tuple[np.ndarray, np.ndarray]:
    """Replace every opening by a short straight sleeve that ends the given distance outside."""
    pts, tris, face = part.points, part.tris, part.face
    owner: dict[tuple[int, int], int] = {}
    for a, b in ((0, 1), (1, 2), (2, 0)):
        for x, y, f in zip(tris[:, a].tolist(), tris[:, b].tolist(), face.tolist()):
            owner[(x, y)] = f
    ids = {o.face for o in opens}
    keep = ~np.isin(face, list(ids))
    soup, tag = [pts[tris[keep]]], [face[keep]]
    for o, r in zip(opens, reach):
        shift = o.normal * r
        t = pts[tris[face == o.face]]
        soup.append(t + shift)
        tag.append(np.full(len(t), o.face))
        for line in part.loops(o.face):
            a, b = pts[line], pts[np.roll(line, -1)]
            soup.append(np.concatenate([np.stack([a, b + shift, a + shift], 1), np.stack([a, b, b + shift], 1)]))
            side = np.array([owner.get((int(y), int(x)), o.face) for x, y in zip(line, np.roll(line, -1))])
            tag += [side, side]
    out, ids_out = np.concatenate(soup), np.concatenate(tag)
    c = out.reshape(-1, 3).mean(0)
    vol = np.einsum("ij,ij->i", out[:, 0] - c, np.cross(out[:, 1] - c, out[:, 2] - c)).sum() / 6
    if vol <= 0:
        raise GeometryError("the openings of the part overlap; choose other faces")
    return out, ids_out


def _local(x: list[np.ndarray], p: np.ndarray) -> np.ndarray:
    """Largest cell size (over the three axes) at the points p."""
    out = np.zeros(len(p))
    for a in range(3):
        w = np.diff(x[a][::2])
        k = np.clip(np.searchsorted(x[a][::2], p[:, a]) - 1, 0, len(w) - 1)
        near = np.maximum(np.maximum(w[k], w[np.maximum(k - 1, 0)]), w[np.minimum(k + 1, len(w) - 1)])
        out = np.maximum(out, near)
    return out


def _split_large(soup: np.ndarray, face: np.ndarray, x: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    """Cut long triangles in half until no side is longer than five local cells (keeps the search boxes small)."""
    done_s, done_f = [], []
    while len(soup):
        e = np.linalg.norm(soup[:, [1, 2, 0]] - soup, axis=2)
        k = e.argmax(1)
        big = e.max(1) > 5 * _local(x, soup.mean(1))
        done_s.append(soup[~big])
        done_f.append(face[~big])
        soup, face, k = soup[big], face[big], k[big]
        if not len(soup):
            break
        r = np.arange(len(soup))
        a, b, c = soup[r, k], soup[r, (k + 1) % 3], soup[r, (k + 2) % 3]
        m = 0.5 * (a + b)
        soup = np.concatenate([np.stack([a, m, c], 1), np.stack([m, b, c], 1)])
        face = np.concatenate([face, face])
    return np.concatenate(done_s), np.concatenate(done_f)


# --------------------------------------------------------------------------------------------- signed distance
def _closest_sq(p: np.ndarray, t: np.ndarray) -> np.ndarray:
    """Squared distance of points p to triangles t, pair by pair (Ericson, Real-Time Collision Detection, 2005)."""
    a, b, c = t[:, 0], t[:, 1], t[:, 2]
    ab, ac, ap = b - a, c - a, p - a
    dot = lambda u, v: np.einsum("ij,ij->i", u, v)  # noqa: E731
    n = np.cross(ab, ac)
    nn = np.maximum(dot(n, n), 1e-300)
    w = dot(np.cross(ab, ap), n) / nn
    v = dot(np.cross(ap, ac), n) / nn
    in_ = (v >= 0) & (w >= 0) & (v + w <= 1)
    out = dot(ap, n) ** 2 / nn

    def edge(q: np.ndarray, d: np.ndarray) -> np.ndarray:
        s = np.clip(dot(p - q, d) / np.maximum(dot(d, d), 1e-300), 0, 1)
        r = p - q - s[:, None] * d
        return dot(r, r)

    e = np.minimum(np.minimum(edge(a, ab), edge(a, ac)), edge(b, c - b))
    return np.where(in_, out, e)


def _pairs(lo: np.ndarray, count: np.ndarray, limit: int) -> list[slice]:
    """Split the triangles into groups that make at most `limit` point-triangle pairs."""
    total = np.cumsum(count)
    out, start = [], 0
    while start < len(count):
        base = total[start - 1] if start else 0
        stop = int(np.searchsorted(total, base + limit, side="right"))
        stop = max(stop, start + 1)
        out.append(slice(start, stop))
        start = stop
    return out


def _expand(lo: np.ndarray, size: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """All integer points of the boxes lo .. lo+size-1; returns (box number, points)."""
    dims = size.shape[1]
    count = size.prod(1)
    box = np.repeat(np.arange(len(lo)), count)
    k = np.arange(count.sum()) - np.repeat(np.r_[0, np.cumsum(count)[:-1]], count)
    pts = np.empty((len(box), dims), np.int64)
    for a in range(dims - 1, -1, -1):
        s = size[box, a]
        pts[:, a] = lo[box, a] + k % s
        k = k // s
    return box, pts


def _near_distance(soup: np.ndarray, face: np.ndarray, x: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    m = tuple(len(v) for v in x)
    d2 = np.full(int(np.prod(m)), np.inf)
    near = np.full(len(d2), -1, np.int16)
    band = BAND * np.max([_local(x, soup[:, k]) for k in range(3)], axis=0)
    a, b = soup.min(1) - band[:, None], soup.max(1) + band[:, None]
    lo = np.stack([np.searchsorted(x[k], a[:, k]) for k in range(3)], 1)
    hi = np.stack([np.searchsorted(x[k], b[:, k], side="right") - 1 for k in range(3)], 1)
    size = np.maximum(hi - lo + 1, 0)
    unit = np.cross(soup[:, 1] - soup[:, 0], soup[:, 2] - soup[:, 0])
    unit /= np.maximum(np.linalg.norm(unit, axis=1, keepdims=True), 1e-300)
    level = np.einsum("ij,ij->i", unit, soup[:, 0])
    for s in _pairs(lo, size.prod(1), _CHUNK):
        box, ijk = _expand(lo[s], size[s])
        p = np.stack([x[k][ijk[:, k]] for k in range(3)], 1)
        reach = band[s][box]
        close = np.abs(np.einsum("ij,ij->i", p, unit[s][box]) - level[s][box]) <= reach  # near the triangle's plane
        box, ijk, p, reach = box[close], ijk[close], p[close], reach[close]
        d = _closest_sq(p, soup[s][box])
        ok = d <= reach * reach
        flat = (ijk[ok, 0] * m[1] + ijk[ok, 1]) * m[2] + ijk[ok, 2]
        d, f = d[ok], face[s][box[ok]]
        order = np.lexsort((d, flat))
        flat, d, f = flat[order], d[order], f[order]
        first = np.r_[True, flat[1:] != flat[:-1]] if len(flat) else np.zeros(0, bool)
        flat, d, f = flat[first], d[first], f[first]
        better = d < d2[flat]
        d2[flat[better]] = d[better]
        near[flat[better]] = f[better]
    return np.sqrt(d2).reshape(m), near.reshape(m)


def _inside_votes(soup: np.ndarray, x: list[np.ndarray]) -> np.ndarray:
    """Number of axes (0 to 3) whose rays say that the point is inside."""
    m = tuple(len(v) for v in x)
    votes = np.zeros(m, np.int8)
    small = min(float(np.diff(v).min()) for v in x)
    for axis in range(3):
        u, v = (axis + 1) % 3, (axis + 2) % 3
        ru, rv = x[u] + 4.7e-5 * small, x[v] + 6.3e-5 * small  # rays never pass exactly through a mesh edge
        p = soup[:, :, [u, v]]
        a, b = p.min(1), p.max(1)
        lo = np.stack([np.searchsorted(ru, a[:, 0]), np.searchsorted(rv, a[:, 1])], 1)
        hi = np.stack([np.searchsorted(ru, b[:, 0], "right"), np.searchsorted(rv, b[:, 1], "right")], 1) - 1
        size = np.maximum(hi - lo + 1, 0)
        has = size.prod(1) > 0
        tri, lo, size = soup[has], lo[has], size[has]
        flip = np.zeros((m[u], m[v], m[axis] + 1), np.int8)
        for s in _pairs(lo, size.prod(1), _CHUNK):
            box, ij = _expand(lo[s], size[s])
            t = tri[s][box]
            q = np.stack([ru[ij[:, 0]], rv[ij[:, 1]]], 1)
            a, b, c = t[:, 0], t[:, 1], t[:, 2]
            ux, vx = b[:, u] - a[:, u], c[:, u] - a[:, u]
            uy, vy = b[:, v] - a[:, v], c[:, v] - a[:, v]
            px, py = q[:, 0] - a[:, u], q[:, 1] - a[:, v]
            den = ux * vy - uy * vx
            with np.errstate(divide="ignore", invalid="ignore"):
                r = (px * vy - py * vx) / den
                w = (ux * py - uy * px) / den
                hit = (den != 0) & (r >= 0) & (w >= 0) & (r + w <= 1)
            at = a[hit, axis] + r[hit] * (b[hit, axis] - a[hit, axis]) + w[hit] * (c[hit, axis] - a[hit, axis])
            k = np.searchsorted(x[axis], at)
            np.add.at(flip, (ij[hit, 0], ij[hit, 1], k), 1)
        ins = (np.cumsum(flip[:, :, :-1], axis=2, dtype=np.int32) & 1).astype(np.int8)
        votes += np.moveaxis(ins, (0, 1, 2), (u, v, axis))
    return votes


# ------------------------------------------------------------------------------------------------------- build
def openings(part: Part, case: FlowCase) -> list[Opening]:
    table = part.face_table()
    out = []
    for name, c in case.faces.items():
        k = part.index(name)
        if c.type not in ("inlet", "outlet"):
            continue
        f = table[k]
        if not f["flat"]:
            raise GeometryError("an inlet or outlet must be a flat face", context={"face": name})
        out.append(Opening(k, name, c.type, np.array(f["centre"]), np.array(f["normal"]), f["area"]))
    return out


def _uniform(low: float, high: float, h: float) -> np.ndarray:
    return np.linspace(low, high, max(int(round((high - low) / h)), 1) + 1)


def _towards(start: float, end: float, h: float) -> np.ndarray:
    """Cell sides from start to end (either direction) whose size grows slowly from h; start is not repeated."""
    dist = abs(end - start)
    if dist < 1e-9 * h:
        return np.zeros(0)
    n = max(int(math.ceil(math.log(1 + dist * (GROW - 1) / h) / math.log(GROW))), 1)
    if n * h >= dist:  # equal cells reach the end
        k = max(int(round(dist / h)), 1)
        return start + (end - start) * np.arange(1, k + 1) / k
    lo, hi = 1.0 + 1e-12, 2.0
    for _ in range(80):
        q = 0.5 * (lo + hi)
        lo, hi = (q, hi) if h * (q**n - 1) / (q - 1) < dist else (lo, q)
    s = h * (hi ** np.arange(1, n + 1) - 1) / (hi - 1)
    return start + math.copysign(1, end - start) * s / s[-1] * dist


def _lines(part: Part, h: float) -> list[np.ndarray]:
    """Cell sides along each axis. Around a body: small near it and behind it, growing towards the tunnel sides."""
    low, high = part.low, part.high
    if part.focus is None:
        return [_uniform(low[a], high[a], h) for a in range(3)]
    b0, b1 = part.focus
    size = float((b1 - b0).max())
    out = []
    for a in range(3):
        core = _uniform(b0[a], b1[a], h)
        step = float(core[1] - core[0])
        lo = max(b0[a] - 0.35 * size, low[a])
        hi = min(b1[a] + (1.0 if a == 0 else 0.35) * size, high[a])
        below = _uniform(lo, b0[a], step)[:-1] if b0[a] - lo > 0.5 * step else np.zeros(0)
        above = _uniform(b1[a], hi, step)[1:] if hi - b1[a] > 0.5 * step else np.zeros(0)
        lo, hi = below[0] if len(below) else b0[a], above[-1] if len(above) else b1[a]
        out.append(np.concatenate([_towards(lo, low[a], step)[::-1], below, core, above, _towards(hi, high[a], step)]))
    return out


def _choose(part: Part, cells: int) -> list[np.ndarray]:
    """Grid lines that give about the wanted number of cells."""
    if part.focus is None:
        return _lines(part, cell_size(part, cells))
    lo, hi = 1e-4, 0.5  # cell size over body size, searched on a logarithmic scale
    size = float((part.focus[1] - part.focus[0]).max())
    for _ in range(40):
        mid = math.sqrt(lo * hi)
        total = math.prod(len(v) - 1 for v in _lines(part, mid * size))
        lo, hi = (mid, hi) if total > cells else (lo, mid)
    return _lines(part, hi * size)


def make_grid(part: Part, case: FlowCase) -> Grid:
    opens = openings(part, case)
    side = _choose(part, case.cells)
    count = [len(v) - 1 for v in side]
    if min(count) < 3:
        raise MeshSizeError(
            "the mesh is too coarse for this part: fewer than 3 cells across it; ask for more cells",
            context={"cells_across": count},
        )
    inner = [_halves(v) for v in side]
    reach = [EXTEND * float(_local(inner, o.point[None])[0]) for o in opens]
    soup, face = _extend(part, opens, reach) if opens else (part.soup, part.face)
    lo, hi = soup.reshape(-1, 3).min(0), soup.reshape(-1, 3).max(0)
    x = []
    for a in range(3):
        v = side[a]
        w0, w1 = v[1] - v[0], v[-1] - v[-2]
        below = int(math.ceil((v[0] - lo[a]) / w0 - 1e-6)) + PAD
        above = int(math.ceil((hi[a] - v[-1]) / w1 - 1e-6)) + PAD
        x.append(_halves(np.r_[v[0] - w0 * np.arange(below, 0, -1), v, v[-1] + w1 * np.arange(1, above + 1)]))
    n = tuple((len(v) - 1) // 2 for v in x)
    if math.prod(n) > MAX_GRID:
        raise MeshSizeError("the mesh is too large; ask for fewer cells", context={"grid": n})
    dist, near = _near_distance(*_split_large(soup, face, x), x)
    ins = _inside_votes(soup, x) >= 2
    small = min(float(np.diff(v).min()) for v in x)
    far = ~np.isfinite(dist)
    if far.any():
        w = [np.repeat(np.diff(v[::2]), 2)[np.r_[0, np.arange(len(v) - 1)]] for v in x]
        big = np.maximum(np.maximum(w[0][:, None, None], w[1][None, :, None]), w[2][None, None, :])
        dist[far] = BAND * np.broadcast_to(big, dist.shape)[far]
    dist[dist < 2e-6 * small] = 0.0
    phi = np.where(ins, dist, -dist)
    zone = np.zeros(phi.shape, np.int8)
    for i, o in enumerate(opens):
        s = (
            (x[0][:, None, None] - o.point[0]) * o.normal[0]
            + (x[1][None, :, None] - o.point[1]) * o.normal[1]
            + (x[2][None, None, :] - o.point[2]) * o.normal[2]
        )
        beyond = (s > -2e-6 * small) & (s <= reach[i] * (EXTEND + 1.5) / EXTEND)
        zone[beyond & _near_opening(part, o, x, reach[i])] = i + 1
    return Grid(n, x, phi, near, opens, zone, part, list(part.names))  # type: ignore[arg-type]


def _halves(v: np.ndarray) -> np.ndarray:
    out = np.empty(2 * len(v) - 1)
    out[::2], out[1::2] = v, 0.5 * (v[1:] + v[:-1])
    return out


def _near_opening(part: Part, o: Opening, x: list, reach: float) -> np.ndarray:
    """Half-grid points inside the box of the opening and its sleeve, so that other parts of the region stay fluid."""
    pts = part.points[np.unique(part.tris[part.face == o.face])]
    far = pts + o.normal * reach
    more = 1.01 * reach / EXTEND
    lo, hi = np.minimum(pts.min(0), far.min(0)) - more, np.maximum(pts.max(0), far.max(0)) + more
    ok = [(x[a] >= lo[a]) & (x[a] <= hi[a]) for a in range(3)]
    return ok[0][:, None, None] & ok[1][None, :, None] & ok[2][None, None, :]


# ------------------------------------------------------------------------------------------- open part of sides
def _tri_open(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> np.ndarray:
    """Part of a triangle (0 to 1) where the linearly interpolated distance is positive."""
    s = np.sort(np.stack([a, b, c]), axis=0)
    lo, mi, hi = s
    with np.errstate(divide="ignore", invalid="ignore"):
        one = hi * hi / ((hi - lo) * (hi - mi))
        two = 1 - lo * lo / ((mi - lo) * (hi - lo))
    out = np.where(lo >= 0, 1.0, np.where(mi > 0, two, one))
    return np.where(hi <= 0, 0.0, out)


def open_fraction(phi: np.ndarray, axis: int) -> np.ndarray:
    """Open part of every cell side normal to `axis`, from the nine half-grid values on it."""
    p = np.moveaxis(phi, axis, 0)[::2]
    c = p[:, 1::2, 1::2]
    ring = [
        p[:, :-1:2, :-1:2],
        p[:, 1::2, :-1:2],
        p[:, 2::2, :-1:2],
        p[:, 2::2, 1::2],
        p[:, 2::2, 2::2],
        p[:, 1::2, 2::2],
        p[:, :-1:2, 2::2],
        p[:, :-1:2, 1::2],
    ]
    lo, hi = c.copy(), c.copy()
    for r in ring:
        lo, hi = np.minimum(lo, r), np.maximum(hi, r)
    out = (lo >= 0).astype(float)
    cut = (lo < 0) & (hi > 0)
    cc = c[cut]
    rr = [r[cut] for r in ring]
    out[cut] = sum(_tri_open(cc, rr[k], rr[(k + 1) % 8]) for k in range(8)) / 8
    out[(lo >= 0) & (hi <= 0)] = 0.0  # the whole side lies in the wall
    return np.moveaxis(out, 0, axis)
