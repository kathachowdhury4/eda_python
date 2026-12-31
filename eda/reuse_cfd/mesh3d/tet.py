"""STL (ASCII and binary) reading/writing, point-in-solid test by ray casting (Moller-Trumbore intersection,
J. Graphics Tools 2 (1997)), and a lattice tetrahedral mesher: interior cubes split into 6 Kuhn tetrahedra
(conforming, positive volumes), boundary nodes projected onto the closest surface triangle point so the boundary
follows the STL. Honest label: lattice mesher with boundary projection, not a Delaunay/advancing-front mesher."""

from __future__ import annotations

import itertools
import struct
from pathlib import Path

import numpy as np

from eda.reuse_cfd.cfd_core.errors import InputDataError
from eda.reuse_cfd.cfd_core.logging_setup import get_logger

log = get_logger(__name__)


class MeshError(InputDataError):
    """Invalid geometry or mesh request."""


def read_stl(path: str | Path) -> np.ndarray:
    data = Path(path).read_bytes()
    if len(data) < 84:
        raise MeshError("file too short for STL")
    n = struct.unpack("<I", data[80:84])[0]
    if len(data) == 84 + 50 * n:
        rec = np.frombuffer(data[84:], dtype=np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]), count=n)
        return rec["v"].astype(float)
    txt = data.decode("ascii", errors="replace").split()
    vs = [[float(txt[i + 1]), float(txt[i + 2]), float(txt[i + 3])] for i, t in enumerate(txt) if t == "vertex"]
    if not vs or len(vs) % 3:
        raise MeshError("no valid facets in STL")
    return np.array(vs).reshape(-1, 3, 3)


def write_stl(path: str | Path, tris: np.ndarray) -> Path:
    t = np.asarray(tris, float)
    nrm = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    nrm /= np.linalg.norm(nrm, axis=1, keepdims=True) + 1e-300
    out = bytearray(b"platform-stl".ljust(80, b" ") + struct.pack("<I", len(t)))
    for k in range(len(t)):
        out += struct.pack("<12fH", *nrm[k], *t[k].ravel(), 0)
    Path(path).write_bytes(bytes(out))
    return Path(path)


def icosphere(radius: float = 1.0, level: int = 2) -> np.ndarray:
    g = (1 + 5**0.5) / 2
    v = [
        (-1, g, 0),
        (1, g, 0),
        (-1, -g, 0),
        (1, -g, 0),
        (0, -1, g),
        (0, 1, g),
        (0, -1, -g),
        (0, 1, -g),
        (g, 0, -1),
        (g, 0, 1),
        (-g, 0, -1),
        (-g, 0, 1),
    ]
    f = [
        (0, 11, 5),
        (0, 5, 1),
        (0, 1, 7),
        (0, 7, 10),
        (0, 10, 11),
        (1, 5, 9),
        (5, 11, 4),
        (11, 10, 2),
        (10, 7, 6),
        (7, 1, 8),
        (3, 9, 4),
        (3, 4, 2),
        (3, 2, 6),
        (3, 6, 8),
        (3, 8, 9),
        (4, 9, 5),
        (2, 4, 11),
        (6, 2, 10),
        (8, 6, 7),
        (9, 8, 1),
    ]
    V = [np.array(p, float) / np.linalg.norm(p) for p in v]
    for _ in range(level):
        cache: dict = {}

        def mid(a: int, b: int, cache: dict = cache) -> int:
            key = (min(a, b), max(a, b))
            if key not in cache:
                m = V[a] + V[b]
                V.append(m / np.linalg.norm(m))
                cache[key] = len(V) - 1
            return cache[key]

        f = [
            t
            for a, b, c in f
            for t in (
                (a, mid(a, b), mid(a, c)),
                (b, mid(b, c), mid(a, b)),
                (c, mid(a, c), mid(b, c)),
                (mid(a, b), mid(b, c), mid(a, c)),
            )
        ]
    return radius * np.array(V)[np.array(f)]


def inside(points: np.ndarray, tris: np.ndarray, chunk: int = 4000) -> np.ndarray:
    """Even-odd ray-cast along a fixed skewed direction (avoids hitting edges exactly)."""
    P = np.asarray(points, float)
    d = np.array([1.0, 0.1234567, 0.0765432])
    d /= np.linalg.norm(d)
    v0, e1, e2 = tris[:, 0], tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0]
    h = np.cross(d, e2)
    a = np.einsum("ij,ij->i", e1, h)
    ok = np.abs(a) > 1e-14
    v0, e1, e2, h, a = v0[ok], e1[ok], e2[ok], h[ok], a[ok]
    res = np.zeros(len(P), bool)
    for s in range(0, len(P), chunk):
        p = P[s : s + chunk]
        sv = p[:, None, :] - v0[None]
        u = np.einsum("ntj,tj->nt", sv, h) / a
        q = np.cross(sv, e1[None])
        v = np.einsum("j,ntj->nt", d, q) / a
        t = np.einsum("tj,ntj->nt", e2, q) / a
        hit = (u >= 0) & (v >= 0) & (u + v <= 1) & (t > 1e-12)
        res[s : s + chunk] = hit.sum(1) % 2 == 1
    return res


def _closest_on_tris(p: np.ndarray, tris: np.ndarray) -> np.ndarray:
    """Closest point on the triangle set (barycentric clamp on sampled candidates: exact for interior projections)."""
    a, b, c = tris[:, 0], tris[:, 1], tris[:, 2]
    best, bd = p.copy(), np.full(len(p), np.inf)
    for k in range(len(tris)):
        e0, e1 = b[k] - a[k], c[k] - a[k]
        n = np.cross(e0, e1)
        n /= np.linalg.norm(n) + 1e-300
        proj = p - np.outer((p - a[k]) @ n, n)
        G = np.array([[e0 @ e0, e0 @ e1], [e0 @ e1, e1 @ e1]])
        rhs = np.column_stack([(proj - a[k]) @ e0, (proj - a[k]) @ e1])
        uv = np.linalg.solve(G, rhs.T).T
        uv = np.clip(uv, 0, 1)
        s = uv.sum(1)
        uv[s > 1] /= s[s > 1, None]
        q = a[k] + uv[:, :1] * e0 + uv[:, 1:] * e1
        dist = np.linalg.norm(q - p, axis=1)
        m = dist < bd
        best[m], bd[m] = q[m], dist[m]
    return best


_KUHN = [(0, 1, 3, 7), (0, 1, 5, 7), (0, 2, 3, 7), (0, 2, 6, 7), (0, 4, 5, 7), (0, 4, 6, 7)]


def tet_mesh(tris: np.ndarray, h: float, project_boundary: bool = True) -> dict:
    tris = np.asarray(tris, float)
    if tris.ndim != 3 or tris.shape[1:] != (3, 3) or h <= 0:
        raise MeshError("tris must be (n, 3, 3) and h > 0")
    lo, hi = tris.reshape(-1, 3).min(0) - h, tris.reshape(-1, 3).max(0) + h
    ns = np.ceil((hi - lo) / h).astype(int) + 1
    if np.prod(ns) > 3_000_000:
        raise MeshError(f"lattice too large ({int(np.prod(ns))} nodes); increase h")
    g = [lo[i] + h * np.arange(ns[i]) for i in range(3)]
    X = np.stack(np.meshgrid(*g, indexing="ij"), -1).reshape(-1, 3)
    ins = inside(X, tris).reshape(ns)
    idx = np.arange(X.shape[0]).reshape(ns)
    centres = X.reshape(*ns, 3)[:-1, :-1, :-1] + 0.5 * h
    keep = inside(centres.reshape(-1, 3), tris)  # cubes whose centre is inside the solid
    cube_nodes = []
    for bits in itertools.product((0, 1), repeat=3):
        sl = tuple(slice(b, ns[i] - 1 + b) for i, b in enumerate(bits))
        cube_nodes.append(idx[sl])
    sel = np.where(keep)[0]
    cn = np.stack([c.ravel()[sel] for c in cube_nodes], 1)  # corner order: bits (x,y,z) -> 4x + 2y + z
    tets = np.vstack([cn[:, list(k)] for k in _KUHN])
    used, inv = np.unique(tets, return_inverse=True)
    nodes, tets = X[used].copy(), inv.reshape(-1, 4)
    node_in = ins.ravel()[used]

    def signed(nd: np.ndarray) -> np.ndarray:
        e1, e2, e3 = (nd[tets[:, k]] - nd[tets[:, 0]] for k in (1, 2, 3))
        return np.einsum("ij,ij->i", np.cross(e1, e2), e3) / 6

    orient = np.sign(signed(nodes))  # lattice orientation of each Kuhn tet before projection
    faces = np.sort(np.vstack([tets[:, [0, 1, 2]], tets[:, [0, 1, 3]], tets[:, [0, 2, 3]], tets[:, [1, 2, 3]]]), 1)
    uf, cnt = np.unique(faces, axis=0, return_counts=True)
    bnodes = np.unique(uf[cnt == 1])
    if project_boundary and len(bnodes):  # outside nodes snap onto the surface; inside boundary nodes snap if close
        target = _closest_on_tris(nodes[bnodes], tris)
        dist = np.linalg.norm(target - nodes[bnodes], axis=1)
        move = ~node_in[bnodes] | (dist < 0.5 * h)
        lattice = nodes.copy()
        nodes[bnodes[move]] = target[move]
        for _ in range(20):  # untangle: restore lattice positions of nodes of any inverted tet (lattice is valid)
            bad = signed(nodes) * orient <= 1e-3 * h**3 / 6  # inverted or sliver
            if not bad.any():
                break
            ids = np.unique(tets[bad])
            nodes[ids] = lattice[ids]
    vol = signed(nodes) * orient
    inverted = int((vol <= 0).sum())
    flip = signed(nodes) < 0
    tets[flip] = tets[flip][:, [0, 2, 1, 3]]
    vol = np.abs(vol)
    sv = tris
    surf_vol = float(abs(np.einsum("ij,ij->i", sv[:, 0], np.cross(sv[:, 1], sv[:, 2])).sum()) / 6)
    log.info("tet mesh: %d nodes, %d tets", len(nodes), len(tets))
    return {
        "nodes": nodes,
        "tets": tets,
        "volume": float(vol.sum()),
        "surface_volume": surf_vol,
        "min_volume": float(vol.min()) if len(vol) else 0.0,
        "inverted": inverted,
        "boundary_nodes": bnodes,
    }
