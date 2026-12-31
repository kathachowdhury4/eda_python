"""Finite-volume geometry for unstructured tetrahedral meshes: unique faces with owner/neighbour, oriented area
vectors, cell centroids and volumes, boundary patches tagged by a user function of the face centroid."""

from __future__ import annotations

import itertools
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

from ..cfd_core.errors import InputDataError

_FACES = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))
_KUHN = [(0, 1, 3, 7), (0, 1, 5, 7), (0, 2, 3, 7), (0, 2, 6, 7), (0, 4, 5, 7), (0, 4, 6, 7)]


class MeshGeometryError(InputDataError):
    """Invalid finite-volume mesh."""


@dataclass
class FVMesh:
    nodes: np.ndarray
    tets: np.ndarray
    C: np.ndarray  # cell centroids
    V: np.ndarray  # cell volumes
    owner: np.ndarray
    neigh: np.ndarray  # -1 for boundary faces
    S: np.ndarray  # face area vectors, owner -> outside / neighbour
    cf: np.ndarray  # face centroids
    patch: np.ndarray  # patch name per face ("" for internal)

    @property
    def n_cells(self: FVMesh) -> int:
        return len(self.V)

    @classmethod
    def from_tets(cls: type[FVMesh], nodes: np.ndarray, tets: np.ndarray, tag: Callable[[np.ndarray], str]) -> FVMesh:
        nodes, tets = np.asarray(nodes, float), np.asarray(tets, int)
        p = nodes[tets]
        V = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0]) / 6
        if np.any(np.abs(V) < 1e-300):
            raise MeshGeometryError("degenerate tetrahedron (zero volume)")
        V = np.abs(V)
        C = p.mean(1)
        allf = np.vstack([np.sort(tets[:, list(f)], 1) for f in _FACES])
        cell_of = np.tile(np.arange(len(tets)), 4)
        uf, inv, cnt = np.unique(allf, axis=0, return_inverse=True, return_counts=True)
        if cnt.max() > 2:
            raise MeshGeometryError("non-manifold mesh: a face shared by more than two cells")
        order = np.argsort(inv, kind="stable")
        inv_s, cells_s = inv[order], cell_of[order]
        first = np.r_[True, inv_s[1:] != inv_s[:-1]]
        owner = cells_s[first]
        neigh = np.full(len(uf), -1)
        second = ~first
        neigh[inv_s[second]] = cells_s[second]
        q = nodes[uf]
        S = 0.5 * np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0])
        cf = q.mean(1)
        flip = np.einsum("ij,ij->i", S, cf - C[owner]) < 0
        S[flip] *= -1
        patch = np.array([""] * len(uf), dtype=object)
        b = neigh < 0
        patch[b] = [tag(c) for c in cf[b]]
        return cls(nodes, tets, C, V, owner, neigh, S, cf, patch)


def box_tets(n: tuple[int, int, int], size: tuple[float, float, float]) -> tuple[np.ndarray, np.ndarray]:
    """Box split into Kuhn tetrahedra (unstructured connectivity, conforming)."""
    nx, ny, nz = n
    g = [np.linspace(0, size[i], n[i] + 1) for i in range(3)]
    X = np.stack(np.meshgrid(*g, indexing="ij"), -1).reshape(-1, 3)
    idx = np.arange(len(X)).reshape(nx + 1, ny + 1, nz + 1)
    corners = [
        idx[b0 : nx + b0, b1 : ny + b1, b2 : nz + b2].ravel() for b0, b1, b2 in itertools.product((0, 1), repeat=3)
    ]
    cn = np.stack(corners, 1)
    return X, np.vstack([cn[:, list(k)] for k in _KUHN])


def cylinder_tets(radius: float, length: float, h: float) -> tuple[np.ndarray, np.ndarray]:
    """Circular cylinder (axis z): 2-D Delaunay triangulation of concentric rings, extruded in layers; each prism is
    split into 3 tetrahedra by the lowest-global-index rule, which makes every quad face split consistently
    (conforming mesh, no slivers)."""
    from scipy.spatial import Delaunay

    if radius <= 0 or length <= 0 or h <= 0:
        raise MeshGeometryError("radius, length and h must be positive")
    nr = max(2, int(round(radius / h)))
    pts = [np.zeros((1, 2))]
    for k in range(1, nr + 1):
        nk = max(6, int(round(2 * np.pi * radius * k / nr / h)))
        th = np.linspace(0, 2 * np.pi, nk, endpoint=False) + (k % 2) * np.pi / nk
        pts.append(radius * k / nr * np.stack([np.cos(th), np.sin(th)], 1))
    xy = np.vstack(pts)
    tri = Delaunay(xy).simplices
    e1, e2 = xy[tri[:, 1]] - xy[tri[:, 0]], xy[tri[:, 2]] - xy[tri[:, 0]]
    area = 0.5 * np.abs(e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0])
    tri = np.sort(tri[area > 1e-12 * h * h], axis=1)  # a < b < c by global index
    nz = max(2, int(round(length / (2 * h))))  # axial spacing 2h: fully developed flow varies slowly along z
    z = np.linspace(0, length, nz + 1)
    n2 = len(xy)
    nodes = np.vstack([np.c_[xy, np.full(n2, zk)] for zk in z])
    tets = []
    for k in range(nz):
        lo, hi = k * n2, (k + 1) * n2
        a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
        tets += [np.stack([a + lo, b + lo, c + lo, a + hi], 1), np.stack([b + lo, c + lo, a + hi, b + hi], 1),
                 np.stack([c + lo, a + hi, b + hi, c + hi], 1)]  # fmt: skip
    return nodes, np.vstack(tets)
