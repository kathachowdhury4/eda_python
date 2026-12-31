"""Meshes and assembly topology (register item 2).

* ``Mesh``: unstructured simplex/hex mesh (2D triangles/quads, 3D tetrahedra/hexahedra) with face connectivity,
  cell volumes/centroids, face areas/normals, boundary tagging and quality metrics.
* Generators: structured quad/hex boxes, unstructured triangles in a polygon (with holes) by point seeding,
  Delaunay and Laplacian smoothing, tetrahedra in a box or inside a CAD surface (STL/OBJ/DXF/DWG via
  geometry_solver.cad) by voxel-seeded Delaunay with inside-cell filtering.
* Used by the unstructured finite-volume solver (fvm.py) and the finite-element solver (fea.py).
"""

from __future__ import annotations
from typing import Any as _EDAAny

from dataclasses import dataclass, field

import numpy as np
from scipy.spatial import Delaunay

from eda.reuse_bio.cfd_core.errors import InputDataError

CELL_FACES = {
    "tri": [(0, 1), (1, 2), (2, 0)],
    "quad": [(0, 1), (1, 2), (2, 3), (3, 0)],
    "tet": [(1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)],
    "hex": [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)],
}


@dataclass
class Mesh:
    points: np.ndarray  # (np, dim)
    cells: np.ndarray  # (nc, nv)
    kind: str  # tri | quad | tet | hex
    boundary_tags: dict[str, np.ndarray] = field(default_factory=dict)  # tag -> boundary face indices
    _topo: dict = field(default_factory=dict, repr=False)

    @property
    def dim(self: Mesh) -> int:
        return self.points.shape[1]

    # ---- geometry
    def volumes(self: Mesh) -> np.ndarray:
        p, c = self.points, self.cells
        if self.kind == "tri":
            a, b, d = p[c[:, 0]], p[c[:, 1]], p[c[:, 2]]
            return 0.5 * np.abs((b[:, 0] - a[:, 0]) * (d[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (d[:, 0] - a[:, 0]))
        if self.kind == "quad":
            return Mesh(p, c[:, [0, 1, 2]], "tri").volumes() + Mesh(p, c[:, [0, 2, 3]], "tri").volumes()
        if self.kind == "tet":
            a = p[c[:, 0]]
            return np.abs(np.einsum("ij,ij->i", p[c[:, 1]] - a, np.cross(p[c[:, 2]] - a, p[c[:, 3]] - a))) / 6
        tets = [(0, 1, 3, 4), (1, 2, 3, 6), (1, 4, 5, 6), (3, 4, 6, 7), (1, 3, 4, 6)]
        return sum(Mesh(p, c[:, list(t)], "tet").volumes() for t in tets)

    def centroids(self: Mesh) -> np.ndarray:
        return self.points[self.cells].mean(axis=1)

    def topology(self: Mesh) -> dict:
        """faces (nf, k), owner (nf), neighbour (nf, -1 on boundary), face centres, areas, unit normals (owner->out)."""
        if self._topo:
            return self._topo
        lf = CELL_FACES[self.kind]
        keys: dict[tuple, int] = {}
        faces, owner, neigh = [], [], []
        for ci, cell in enumerate(self.cells):
            for f in lf:
                verts = tuple(cell[list(f)])
                k = tuple(sorted(verts))
                if k in keys:
                    neigh[keys[k]] = ci
                else:
                    keys[k] = len(faces)
                    faces.append(verts)
                    owner.append(ci)
                    neigh.append(-1)
        faces_a = np.array(faces)
        owner_a, neigh_a = np.array(owner), np.array(neigh)
        P = self.points
        fc = P[faces_a].mean(axis=1)
        if self.dim == 2:
            t = P[faces_a[:, 1]] - P[faces_a[:, 0]]
            area = np.linalg.norm(t, axis=1)
            nrm = np.c_[t[:, 1], -t[:, 0]] / area[:, None]
        else:
            if faces_a.shape[1] == 3:
                cr = np.cross(P[faces_a[:, 1]] - P[faces_a[:, 0]], P[faces_a[:, 2]] - P[faces_a[:, 0]]) / 2
            else:
                cr = np.cross(P[faces_a[:, 2]] - P[faces_a[:, 0]], P[faces_a[:, 3]] - P[faces_a[:, 1]]) / 2
            area = np.linalg.norm(cr, axis=1)
            nrm = cr / area[:, None]
        cc = self.centroids()
        flip = np.einsum("ij,ij->i", nrm, fc - cc[owner_a]) < 0
        nrm[flip] *= -1
        self._topo = {
            "faces": faces_a,
            "owner": owner_a,
            "neighbour": neigh_a,
            "centre": fc,
            "area": area,
            "normal": nrm,
            "boundary": np.where(neigh_a < 0)[0],
        }
        return self._topo

    def tag_boundary(self: Mesh, name: str, predicate: _EDAAny) -> np.ndarray:  # noqa: ANN001
        """Tag boundary faces whose centre satisfies predicate(x) -> bool array."""
        t = self.topology()
        b = t["boundary"]
        sel = b[predicate(t["centre"][b])]
        self.boundary_tags[name] = sel
        return sel

    def boundary_nodes(self: Mesh, name: str) -> np.ndarray:
        return np.unique(self.topology()["faces"][self.boundary_tags[name]])

    def quality(self: Mesh) -> dict:
        """Aspect ratio, minimum angle (2D) / radius-ratio (tets), non-orthogonality (deg)."""
        t = self.topology()
        cc = self.centroids()
        inner = t["neighbour"] >= 0
        d = cc[t["neighbour"][inner]] - cc[t["owner"][inner]]
        cosang = np.einsum("ij,ij->i", d, t["normal"][inner]) / np.linalg.norm(d, axis=1)
        nonorth = np.degrees(np.arccos(np.clip(cosang, -1, 1)))
        p, c = self.points, self.cells
        edges = [
            np.linalg.norm(p[c[:, i]] - p[c[:, j]], axis=1) for i in range(c.shape[1]) for j in range(i + 1, c.shape[1])
        ]
        E = np.array(edges)
        return {
            "cells": len(c),
            "points": len(p),
            "min_volume": float(self.volumes().min()),
            "max_aspect": float((E.max(0) / E.min(0)).max()),
            "max_nonorthogonality_deg": float(nonorth.max()) if len(nonorth) else 0.0,
            "mean_nonorthogonality_deg": float(nonorth.mean()) if len(nonorth) else 0.0,
        }


# ---- generators ------------------------------------------------------------------------------------------------------
def box2d(Lx: float, Ly: float, nx: int, ny: int, kind: str = "quad", x0: float = 0.0, y0: float = 0.0) -> Mesh:
    xs, ys = np.linspace(x0, x0 + Lx, nx + 1), np.linspace(y0, y0 + Ly, ny + 1)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    P = np.c_[X.ravel(), Y.ravel()]
    nid = lambda i, j: i * (ny + 1) + j  # noqa: E731
    q = np.array([[nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)] for i in range(nx) for j in range(ny)])
    m = Mesh(P, q, "quad") if kind == "quad" else Mesh(P, np.r_[q[:, [0, 1, 2]], q[:, [0, 2, 3]]], "tri")
    _tag_box(m, (x0, y0), (x0 + Lx, y0 + Ly))
    return m


def box3d(L: tuple[float, float, float], n: tuple[int, int, int], kind: str = "hex") -> Mesh:
    xs = [np.linspace(0, L[d], n[d] + 1) for d in range(3)]
    X, Y, Z = np.meshgrid(*xs, indexing="ij")
    P = np.c_[X.ravel(), Y.ravel(), Z.ravel()]
    ny1, nz1 = n[1] + 1, n[2] + 1
    nid = lambda i, j, k: (i * ny1 + j) * nz1 + k  # noqa: E731
    H = np.array(
        [
            [
                nid(i, j, k),
                nid(i + 1, j, k),
                nid(i + 1, j + 1, k),
                nid(i, j + 1, k),
                nid(i, j, k + 1),
                nid(i + 1, j, k + 1),
                nid(i + 1, j + 1, k + 1),
                nid(i, j + 1, k + 1),
            ]
            for i in range(n[0])
            for j in range(n[1])
            for k in range(n[2])
        ]
    )
    if kind == "hex":
        m = Mesh(P, H, "hex")
    else:
        tets = [(0, 1, 3, 4), (1, 2, 3, 6), (1, 4, 5, 6), (3, 4, 6, 7), (1, 3, 4, 6)]
        T = np.vstack([H[:, list(t)] for t in tets])
        m = Mesh(P, T, "tet")
    _tag_box(m, (0, 0, 0), L)
    return m


def _tag_box(m: Mesh, lo: tuple, hi: tuple) -> None:
    names = ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"]
    for d in range(m.dim):
        tol = 1e-9 * (hi[d] - lo[d] + 1)
        m.tag_boundary(names[2 * d], lambda c, d=d, tol=tol: np.abs(c[:, d] - lo[d]) < tol)
        m.tag_boundary(names[2 * d + 1], lambda c, d=d, tol=tol: np.abs(c[:, d] - hi[d]) < tol)


def _inside_polygon(pts: np.ndarray, poly: np.ndarray) -> np.ndarray:
    x, y = pts[:, 0], pts[:, 1]
    inside = np.zeros(len(pts), bool)
    px, py = poly[:, 0], poly[:, 1]
    j = len(poly) - 1
    for i in range(len(poly)):
        cond = ((py[i] > y) != (py[j] > y)) & (x < (px[j] - px[i]) * (y - py[i]) / (py[j] - py[i] + 1e-300) + px[i])
        inside ^= cond
        j = i
    return inside


def polygon_tri(
    outer: np.ndarray, h: float, holes: list[np.ndarray] | None = None, smooth: int = 5, seed: int = 0
) -> Mesh:
    """Unstructured triangles of target size h in a polygon with holes (boundary-conforming by edge sampling)."""
    outer = np.asarray(outer, float)
    holes = [np.asarray(hh, float) for hh in (holes or [])]

    def sample(poly: np.ndarray) -> np.ndarray:
        out = []
        for i in range(len(poly)):
            a, b = poly[i], poly[(i + 1) % len(poly)]
            k = max(1, int(np.ceil(np.linalg.norm(b - a) / h)))
            out.append(a + (b - a) * np.arange(k)[:, None] / k)
        return np.vstack(out)

    bpts = np.vstack([sample(outer)] + [sample(hh) for hh in holes])
    lo, hi = outer.min(0), outer.max(0)
    xs = np.arange(lo[0] + h / 2, hi[0], h)
    ys = np.arange(lo[1] + h / 2, hi[1], h * np.sqrt(3) / 2)
    grid = np.array([(x + (0.5 * h if k % 2 else 0), y) for k, y in enumerate(ys) for x in xs])
    rng = np.random.default_rng(seed)
    grid = grid + rng.uniform(-0.05 * h, 0.05 * h, grid.shape)

    def keep(p: np.ndarray) -> np.ndarray:
        ok = _inside_polygon(p, outer)
        for hh in holes:
            ok &= ~_inside_polygon(p, hh)
        d = (
            np.min(np.linalg.norm(p[:, None, :] - bpts[None, :, :], axis=2), axis=1)
            if len(p) * len(bpts) < 4e7
            else np.full(len(p), h)
        )
        return ok & (d > 0.45 * h)

    ip = grid[keep(grid)] if len(grid) else np.zeros((0, 2))
    P = np.vstack([bpts, ip])
    nb = len(bpts)
    for _ in range(smooth + 1):
        tri = Delaunay(P).simplices
        c = P[tri].mean(1)
        inside = _inside_polygon(c, outer)
        for hh in holes:
            inside &= ~_inside_polygon(c, hh)
        tri = tri[inside]
        if _ == smooth:
            break
        acc, cnt = np.zeros_like(P), np.zeros(len(P))
        for a, b in ((0, 1), (1, 2), (2, 0)):
            np.add.at(acc, tri[:, a], P[tri[:, b]])
            np.add.at(cnt, tri[:, a], 1)
            np.add.at(acc, tri[:, b], P[tri[:, a]])
            np.add.at(cnt, tri[:, b], 1)
        mv = cnt > 0
        mv[:nb] = False
        P[mv] = 0.5 * P[mv] + 0.5 * acc[mv] / cnt[mv, None]
    used = np.unique(tri)
    remap = -np.ones(len(P), int)
    remap[used] = np.arange(len(used))
    tri = remap[tri]
    P = P[used]
    a, b, d = P[tri[:, 0]], P[tri[:, 1]], P[tri[:, 2]]
    neg = (b[:, 0] - a[:, 0]) * (d[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (d[:, 0] - a[:, 0]) < 0
    tri[neg] = tri[neg][:, [0, 2, 1]]
    keepc = Mesh(P, tri, "tri").volumes() > 1e-12 * h * h
    return Mesh(P, tri[keepc], "tri")


def tet_in_box(L: tuple[float, float, float], h: float, jitter: float = 0.1, seed: int = 0) -> Mesh:
    rng = np.random.default_rng(seed)
    axes = [np.linspace(0, L[d], max(2, int(round(L[d] / h)) + 1)) for d in range(3)]
    X, Y, Z = np.meshgrid(*axes, indexing="ij")
    P = np.c_[X.ravel(), Y.ravel(), Z.ravel()]
    interior = np.all((P > 1e-9) & (P < np.array(L) - 1e-9), axis=1)
    P[interior] += rng.uniform(-jitter * h, jitter * h, (interior.sum(), 3))
    T = Delaunay(P).simplices
    m = Mesh(P, T, "tet")
    m.cells = T[m.volumes() > 1e-10 * h**3]
    m._topo = {}
    _tag_box(m, (0, 0, 0), L)
    return m


def tet_from_cad(path: str, h: float, scale: float | None = None) -> Mesh:
    """Tetrahedral mesh of the solid enclosed by a CAD surface (STL/OBJ/DXF/DWG)."""
    from eda.reuse_bio.geometry_solver.cad import load_cad, voxelize

    cm = load_cad(path, scale) if scale is not None else load_cad(path)
    lo, hi = cm.bbox
    n = tuple(int(max(2, np.ceil((hi[d] - lo[d]) / h))) for d in range(3))
    hcell = tuple((hi[d] - lo[d]) / n[d] for d in range(3))
    try:
        solid = voxelize(cm, lo, hcell, n)
    except (TypeError, ValueError) as e:
        raise InputDataError("CAD voxelisation failed", context={"path": path}) from e
    axes = [np.linspace(lo[d], hi[d], n[d] + 1) for d in range(3)]
    X, Y, Z = np.meshgrid(*axes, indexing="ij")
    P = np.c_[X.ravel(), Y.ravel(), Z.ravel()]
    T = Delaunay(P).simplices
    c = P[T].mean(1)
    idx = np.clip(((c - lo) / ((hi - lo) / n)).astype(int), 0, np.array(n) - 1)
    T = T[solid[idx[:, 0], idx[:, 1], idx[:, 2]]]
    used = np.unique(T)
    remap = -np.ones(len(P), int)
    remap[used] = np.arange(len(used))
    m = Mesh(P[used], remap[T], "tet")
    m.cells = m.cells[m.volumes() > 1e-12 * h**3]
    return m


def self_check() -> dict:
    sq = np.array([[0, 0], [2, 0], [2, 1], [0, 1]], float)
    hole = 0.2 * np.array([[np.cos(t), np.sin(t)] for t in np.linspace(0, 2 * np.pi, 24, endpoint=False)]) + [0.6, 0.5]
    m = polygon_tri(sq, 0.08, [hole])
    area = m.volumes().sum()
    t = tet_in_box((1, 1, 1), 0.2)
    hx = box3d((1, 2, 3), (2, 3, 4))
    return {
        "tri_cells": len(m.cells),
        "tri_area_error": float(abs(area - (2 - 0.5 * 24 * 0.04 * np.sin(2 * np.pi / 24)))),
        "tri_quality": m.quality(),
        "tet_volume_error": float(abs(t.volumes().sum() - 1)),
        "hex_volume_error": float(abs(hx.volumes().sum() - 6)),
    }
