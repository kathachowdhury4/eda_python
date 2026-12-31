"""Closed triangulated parts whose surface is divided into named faces a user can select.

A Part stores welded vertices, triangles and one face number per triangle. Parts come from a STEP file (every CAD
face stays one face), from an STL file (faces are found from the sharp edges), or from eda.reuse_cfd.flow3d.shapes.

Two operations turn a solid part into the fluid region that the solver needs:
  around(part, ...)       a wind-tunnel box minus the part (flow around a body)
  inside(part, rings)     the hollow space of a pipe-like part, closed by a cap at each selected ring-shaped end face
"""

from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .errors import GeometryError

MAX_TRIANGLES = 400_000
FEATURE_ANGLE_DEG = 35.0


@dataclass
class Part:
    points: np.ndarray  # (n, 3) welded vertices, metres
    tris: np.ndarray  # (m, 3) vertex numbers, normals point out of the volume
    face: np.ndarray  # (m,) face number of each triangle
    names: list[str] = field(default_factory=list)  # face names
    title: str = "part"
    focus: tuple[np.ndarray, np.ndarray] | None = None  # box of the body inside a tunnel: the mesh is finer there

    @classmethod
    def from_soup(cls: type[Part], xyz: np.ndarray, face: np.ndarray, names: list[str], title: str = "part") -> Part:
        """Weld a triangle soup (m, 3, 3), drop zero-area triangles and turn the normals outwards."""
        xyz = np.asarray(xyz, float)
        if xyz.ndim != 3 or xyz.shape[1:] != (3, 3) or len(xyz) == 0:
            raise GeometryError("the part has no triangles")
        if len(xyz) > MAX_TRIANGLES:
            raise GeometryError(
                "the part has too many triangles; export it with a coarser tolerance",
                context={"triangles": len(xyz), "limit": MAX_TRIANGLES},
            )
        if not np.isfinite(xyz).all():
            raise GeometryError("the part has coordinates that are not finite")
        size = float(np.ptp(xyz.reshape(-1, 3), axis=0).max())
        if size <= 0:
            raise GeometryError("the part has no size")
        points, tris = _weld(xyz.reshape(-1, 3), 1e-7 * size)
        keep = (tris[:, 0] != tris[:, 1]) & (tris[:, 1] != tris[:, 2]) & (tris[:, 0] != tris[:, 2])
        tris, face = tris[keep], np.asarray(face, int)[keep]
        used, face = np.unique(face, return_inverse=True)
        p = cls(points, tris, face, [names[i] if i < len(names) else f"face {i + 1}" for i in used], title)
        if p.signed_volume() < 0:
            p.tris = p.tris[:, ::-1].copy()
        return p

    # ---------------------------------------------------------------------------------------------- measures
    @property
    def soup(self: Part) -> np.ndarray:
        return self.points[self.tris]

    @property
    def low(self: Part) -> np.ndarray:
        return self.points[np.unique(self.tris)].min(0)

    @property
    def high(self: Part) -> np.ndarray:
        return self.points[np.unique(self.tris)].max(0)

    def area_vectors(self: Part) -> np.ndarray:
        q = self.soup
        return 0.5 * np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0])

    def signed_volume(self: Part) -> float:
        q = self.soup
        c = q.reshape(-1, 3).mean(0)
        return float(np.einsum("ij,ij->i", q[:, 0] - c, np.cross(q[:, 1] - c, q[:, 2] - c)).sum() / 6)

    def open_edges(self: Part) -> int:
        """Number of edges that do not join exactly two triangles in opposite directions (0 for a closed part)."""
        e = np.vstack([self.tris[:, [0, 1]], self.tris[:, [1, 2]], self.tris[:, [2, 0]]])
        key = np.sort(e, 1)
        sign = np.where(e[:, 0] < e[:, 1], 1, -1)
        _, inv = np.unique(key, axis=0, return_inverse=True)
        return int(np.count_nonzero(np.bincount(inv.ravel(), sign)))

    def face_table(self: Part) -> list[dict]:
        """Area, centre, mean normal and flatness of every face, for the screen and for the boundary conditions."""
        av, cen = self.area_vectors(), self.soup.mean(1)
        area = np.linalg.norm(av, axis=1)
        out = []
        for k, name in enumerate(self.names):
            s = self.face == k
            a, vec = float(area[s].sum()), av[s].sum(0)
            flat = float(np.linalg.norm(vec) / a) if a > 0 else 0.0
            n = vec / max(np.linalg.norm(vec), 1e-300)
            centre = (cen[s] * area[s, None]).sum(0) / max(a, 1e-300)
            out.append(
                {
                    "id": k,
                    "name": name,
                    "area": a,
                    "centre": centre.tolist(),
                    "normal": n.tolist(),
                    "flat": flat > 0.99999,
                    "triangles": int(s.sum()),
                }
            )
        return out

    def index(self: Part, name: str) -> int:
        try:
            return self.names.index(name)
        except ValueError:
            raise GeometryError("the part has no face with this name", context={"face": name}) from None

    def scaled(self: Part, factor: float) -> Part:
        if not (math.isfinite(factor) and factor > 0):
            raise GeometryError("the scale must be a positive number")
        return Part(
            self.points * factor,
            self.tris.copy(),
            self.face.copy(),
            list(self.names),
            self.title,
            None if self.focus is None else (self.focus[0] * factor, self.focus[1] * factor),
        )

    # ------------------------------------------------------------------------------------------- face borders
    def loops(self: Part, k: int) -> list[np.ndarray]:
        """Closed border lines of face k as vertex numbers, in the direction of the face's triangles."""
        t = self.tris[self.face == k]
        e = np.vstack([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
        pairs = {(int(a), int(b)) for a, b in e}
        nxt: dict[int, list[int]] = defaultdict(list)
        for a, b in pairs:
            if (b, a) not in pairs:
                nxt[a].append(b)
        out = []
        while nxt:
            start = next(iter(nxt))
            line, cur = [start], start
            while True:
                follow = nxt.get(cur)
                if not follow:
                    raise GeometryError("the border of the face is not closed", context={"face": self.names[k]})
                b = follow.pop()
                if not follow:
                    del nxt[cur]
                if b == start:
                    break
                line.append(b)
                cur = b
            out.append(np.array(line))
        return out


def _weld(p: np.ndarray, tol: float) -> tuple[np.ndarray, np.ndarray]:
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree

    u, inv = np.unique(np.round(p / (0.01 * tol)).astype(np.int64), axis=0, return_inverse=True)
    q = np.zeros((len(u), 3))
    q[inv.ravel()] = p
    pairs = cKDTree(q).query_pairs(tol, output_type="ndarray")
    if len(pairs):
        g = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(q), len(q)))
        _, lab = connected_components(g, directed=False)
        first = np.zeros(lab.max() + 1, int)
        first[lab[::-1]] = np.arange(len(q))[::-1]
        return q[first], lab[inv.ravel()].reshape(-1, 3)
    return q, inv.ravel().reshape(-1, 3)


# ------------------------------------------------------------------------------------------------------ readers
def read_stl(path: str | Path, scale: float = 0.001, angle_deg: float = FEATURE_ANGLE_DEG) -> Part:
    """STL file (text or binary). Neighbouring triangles belong to one face until the surface turns by angle_deg."""
    from eda.reuse_cfd.mesh3d.tet import read_stl as read

    soup = read(path) * scale
    part = Part.from_soup(soup, np.zeros(len(soup), int), ["face 1"], Path(path).stem)
    part.face, n = _faces_from_angles(part, angle_deg)
    part.names = [f"face {i + 1}" for i in range(n)]
    return part


def _faces_from_angles(p: Part, angle_deg: float) -> tuple[np.ndarray, int]:
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    m = len(p.tris)
    av = p.area_vectors()
    nrm = av / np.maximum(np.linalg.norm(av, axis=1, keepdims=True), 1e-300)
    e = np.sort(np.vstack([p.tris[:, [0, 1]], p.tris[:, [1, 2]], p.tris[:, [2, 0]]]), 1)
    owner = np.tile(np.arange(m), 3)
    order = np.lexsort((e[:, 1], e[:, 0]))
    e, owner = e[order], owner[order]
    same = np.where((e[1:] == e[:-1]).all(1))[0]
    a, b = owner[same], owner[same + 1]
    smooth = np.einsum("ij,ij->i", nrm[a], nrm[b]) > math.cos(math.radians(angle_deg))
    g = coo_matrix((np.ones(smooth.sum()), (a[smooth], b[smooth])), shape=(m, m))
    n, lab = connected_components(g, directed=False)
    return lab, n


def read_step(path: str | Path, tolerance: float | None = None) -> Part:
    """STEP file; every CAD face stays one selectable face. Lengths in the file are converted to metres."""
    try:
        import cadquery as cq
        from OCP.BRep import BRep_Tool
        from OCP.BRepMesh import BRepMesh_IncrementalMesh
        from OCP.TopLoc import TopLoc_Location
    except ImportError as exc:
        raise GeometryError(
            "reading STEP files needs the package 'cadquery'; install it with pip install cadquery, or use an STL file"
        ) from exc
    try:
        shape = cq.importers.importStep(str(path)).val()
    except Exception as exc:  # noqa: BLE001 -- the CAD kernel raises many kinds of error for a damaged file
        raise GeometryError("the STEP file cannot be read", context={"cause": str(exc)[:160]}) from exc
    faces = shape.Faces()
    if not faces:
        raise GeometryError("the STEP file has no solid or surface")
    diag = shape.BoundingBox().DiagonalLength
    BRepMesh_IncrementalMesh(shape.wrapped, tolerance or diag * 5e-4, False, 0.15, True)
    soup, ids, names = [], [], []
    kinds: dict[str, int] = defaultdict(int)
    for f in faces:
        loc = TopLoc_Location()
        mesh = BRep_Tool.Triangulation_s(f.wrapped, loc)
        if mesh is None:
            continue
        tr = loc.Transformation()
        pts = np.array(
            [[q.X(), q.Y(), q.Z()] for q in (mesh.Node(i).Transformed(tr) for i in range(1, mesh.NbNodes() + 1))]
        )
        tri = np.array([mesh.Triangle(i).Get() for i in range(1, mesh.NbTriangles() + 1)]) - 1
        if f.wrapped.Orientation().name == "TopAbs_REVERSED":
            tri = tri[:, ::-1]
        kind = {"PLANE": "flat", "CYLINDER": "round", "CONE": "cone", "SPHERE": "ball"}.get(f.geomType(), "curved")
        kinds[kind] += 1
        ids += [len(names)] * len(tri)
        names.append(f"{kind} {kinds[kind]}")
        soup.append(pts[tri])
    if not soup:
        raise GeometryError("the CAD kernel could not triangulate the part")
    return Part.from_soup(np.concatenate(soup) * 0.001, np.array(ids), names, Path(path).stem)


def read_part(path: str | Path, scale: float = 0.001) -> Part:
    """Read a STEP or STL file and check that it is closed."""
    ext = Path(path).suffix.lower()
    if ext in (".step", ".stp"):
        part = read_step(path)
        if scale != 0.001:
            part = part.scaled(scale / 0.001)
    elif ext == ".stl":
        part = read_stl(path, scale)
    else:
        raise GeometryError("use a STEP (.step, .stp) or STL (.stl) file", context={"file": Path(path).name})
    gaps = part.open_edges()
    if gaps:
        raise GeometryError(
            "the part is not closed, so inside and outside are not known; repair it in the CAD program",
            context={"open_edges": gaps},
        )
    return part


# --------------------------------------------------------------------------------------------- fluid regions
SIDES = ("inflow side", "outflow side", "left side", "right side", "bottom side", "top side")


def box_soup(low: np.ndarray, high: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The 12 outward triangles of a box and the side number (x-, x+, y-, y+, z-, z+) of each."""
    x, y, z = zip(low, high)
    v = np.array([[a, b, c] for a in x for b in y for c in z], float)
    quads = [(0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1), (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3)]
    tri = [(q[0], q[1], q[2]) for q in quads] + [(q[0], q[2], q[3]) for q in quads]
    return v[np.array(tri)], np.array([0, 1, 2, 3, 4, 5] * 2)


def around(part: Part, before: float = 2.0, after: float = 5.0, sides: float = 2.0, on_floor: bool = False) -> Part:
    """Fluid region of a wind tunnel around the part; the air moves in +x. Distances are multiples of the part size."""
    for v in (before, after, sides):
        if not (math.isfinite(v) and 0.2 <= v <= 50):
            raise GeometryError("the tunnel distances must be between 0.2 and 50 times the part size")
    lo, hi = part.low, part.high
    size = float((hi - lo).max())
    a = lo - size * np.array([before, sides, 0.0 if on_floor else sides])
    b = hi + size * np.array([after, sides, sides])
    if on_floor:
        a[2] = lo[2] - 0.0  # the part stands on the floor of the tunnel
    soup, side = box_soup(a, b)
    body = part.soup[:, ::-1]
    names = list(SIDES) + [n if n not in SIDES else f"part {n}" for n in part.names]
    out = _join([(soup, side), (body, part.face + 6)], names, f"flow around {part.title}")
    out.focus = (lo, hi)
    return out


def _join(pieces: list[tuple[np.ndarray, np.ndarray]], names: list[str], title: str) -> Part:
    return Part.from_soup(np.concatenate([p for p, _ in pieces]), np.concatenate([f for _, f in pieces]), names, title)


def ring_faces(part: Part) -> list[int]:
    """Flat faces with a hole: the possible pipe ends of a hollow part."""
    return [f["id"] for f in part.face_table() if f["flat"] and len(part.loops(f["id"])) >= 2]


def inside(part: Part, rings: list[int]) -> Part:
    """The hollow space of the part, closed by one cap on every selected ring-shaped end face."""
    if not rings:
        raise GeometryError("select the ring-shaped end faces of the hollow part first")
    q = part.soup
    border: set[int] = set()
    caps: list[tuple[np.ndarray, str]] = []
    for r in rings:
        loops = part.loops(r)
        if len(loops) < 2:
            raise GeometryError("this face has no hole, so it cannot be a pipe end", context={"face": part.names[r]})
        sizes = [abs(_polygon_area(part.points[lp])) for lp in loops]
        for i, lp in enumerate(loops):
            if i != int(np.argmax(sizes)):
                caps.append((_fill(part.points[lp[::-1]]), f"opening {len(caps) + 1}"))
                border.update(int(v) for v in lp)
    wet = _wet_faces(part, set(rings), border)
    keep = np.isin(part.face, sorted(wet))
    pieces = [(q[keep][:, ::-1], part.face[keep])]
    names = list(part.names)
    for soup, name in caps:
        pieces.append((soup, np.full(len(soup), len(names))))
        names.append(name)
    out = _join(pieces, names, f"inside {part.title}")
    if out.open_edges():
        raise GeometryError("the hollow space is still open; select every end face of the part")
    return out


def _wet_faces(part: Part, rings: set[int], border: set[int]) -> set[int]:
    """Faces reached from the borders of the holes without crossing a selected end face."""
    of_vertex: dict[tuple[int, int], set[int]] = defaultdict(set)
    t = part.tris
    for a, b in ((0, 1), (1, 2), (2, 0)):
        for x, y, f in zip(t[:, a], t[:, b], part.face):
            of_vertex[(min(x, y), max(x, y))].add(int(f))
    near: dict[int, set[int]] = defaultdict(set)
    start: set[int] = set()
    for (x, y), fs in of_vertex.items():
        for f in fs - rings:
            near[f] |= fs - rings
            if x in border and y in border and fs & rings:
                start.add(f)
    seen, todo = set(start), list(start)
    while todo:
        for g in near[todo.pop()] - seen:
            seen.add(g)
            todo.append(g)
    return seen


def _polygon_area(p: np.ndarray) -> float:
    c = p - p.mean(0)
    return float(np.linalg.norm(np.cross(c, np.roll(c, -1, 0)).sum(0)) / 2)


def _fill(p: np.ndarray) -> np.ndarray:
    """Triangles that fill a flat closed line (ear clipping), in the direction of the line."""
    c = p - p.mean(0)
    n = np.cross(c, np.roll(c, -1, 0)).sum(0)
    n = n / max(np.linalg.norm(n), 1e-300)
    ax = np.cross(n, [1.0, 0, 0] if abs(n[0]) < 0.8 else [0, 1.0, 0])
    ax /= np.linalg.norm(ax)
    xy = np.c_[c @ ax, c @ np.cross(n, ax)]
    idx, out = list(range(len(p))), []

    def turn(a: np.ndarray, b: np.ndarray, d: np.ndarray) -> float:
        return float((b[0] - a[0]) * (d[1] - a[1]) - (b[1] - a[1]) * (d[0] - a[0]))

    guard = 0
    while len(idx) > 3 and guard < 4 * len(p) ** 2:
        best, best_q = None, -1.0
        for i in range(len(idx)):
            a, b, d = idx[i - 1], idx[i], idx[(i + 1) % len(idx)]
            area = turn(xy[a], xy[b], xy[d])
            if area <= 0:
                continue
            rest = xy[[k for k in idx if k not in (a, b, d)]]
            s1 = (xy[b][0] - xy[a][0]) * (rest[:, 1] - xy[a][1]) - (xy[b][1] - xy[a][1]) * (rest[:, 0] - xy[a][0])
            s2 = (xy[d][0] - xy[b][0]) * (rest[:, 1] - xy[b][1]) - (xy[d][1] - xy[b][1]) * (rest[:, 0] - xy[b][0])
            s3 = (xy[a][0] - xy[d][0]) * (rest[:, 1] - xy[d][1]) - (xy[a][1] - xy[d][1]) * (rest[:, 0] - xy[d][0])
            if np.any((s1 > 0) & (s2 > 0) & (s3 > 0)):
                continue
            q = area / float(np.sum((xy[d] - xy[a]) ** 2) + 1e-300)
            if q > best_q:
                best, best_q = i, q
        if best is None:
            raise GeometryError("an opening cannot be closed; its border crosses itself")
        out.append((idx[best - 1], idx[best], idx[(best + 1) % len(idx)]))
        idx.pop(best)
        guard += 1
    out.append(tuple(idx))
    return p[np.array(out)]
