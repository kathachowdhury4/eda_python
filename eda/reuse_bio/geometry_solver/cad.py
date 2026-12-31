"""CAD import for the geometry solvers: STL (ASCII/binary), OBJ, DXF (3DFACE and polyface meshes) and DWG.

DWG is Autodesk's closed binary format; it is converted to DXF when an open converter is installed (LibreDWG
`dwg2dxf`, or the free ODA File Converter). Without one, the client is asked for DXF or STL. STEP/IGES need the
OpenCascade kernel and are not read here; ask for STL.

Provides geometric checks (watertightness, volume, surface area, bounding box, frontal area), voxelisation onto
the built-in 3D solver grid by ray parity, and ASCII STL export for OpenFOAM snappyHexMesh.
"""

from __future__ import annotations

import shutil
import struct
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from eda.reuse_bio.cfd_core.errors import InputDataError

CAD_SUFFIXES = (".stl", ".obj", ".dxf", ".dwg")


@dataclass
class CadMesh:
    triangles: np.ndarray  # (n, 3, 3) metres
    source: str

    @property
    def bbox(self: CadMesh) -> tuple[np.ndarray, np.ndarray]:
        pts = self.triangles.reshape(-1, 3)
        return pts.min(0), pts.max(0)


# ---- readers -------------------------------------------------------------------------------------------------------
def read_stl(path: Path) -> np.ndarray:
    data = Path(path).read_bytes()
    if len(data) >= 84:
        n = struct.unpack("<I", data[80:84])[0]
        if 84 + 50 * n == len(data):  # binary STL
            rec = np.frombuffer(data[84:], dtype=np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]))
            return rec["v"].astype(float)
    txt = data.decode("ascii", errors="ignore").split()
    verts = [float(txt[i + 1 : i + 4][k]) for i, w in enumerate(txt) if w == "vertex" for k in range(3)]
    if not verts or len(verts) % 9:
        raise InputDataError(f"{path}: not a valid STL file")
    return np.array(verts).reshape(-1, 3, 3)


def read_obj(path: Path) -> np.ndarray:
    v, tris = [], []
    for line in Path(path).read_text(errors="ignore").splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "v":
            v.append([float(x) for x in parts[1:4]])
        elif parts[0] == "f":
            idx = [int(p.split("/")[0]) for p in parts[1:]]
            idx = [i - 1 if i > 0 else len(v) + i for i in idx]
            for k in range(1, len(idx) - 1):  # fan triangulation
                tris.append([v[idx[0]], v[idx[k]], v[idx[k + 1]]])
    if not tris:
        raise InputDataError(f"{path}: OBJ file has no faces")
    return np.array(tris, float)


def read_dxf(path: Path) -> np.ndarray:
    """ASCII DXF: 3DFACE entities and POLYLINE polyface meshes (flag 64) are triangulated."""
    lines = Path(path).read_text(errors="ignore").splitlines()
    pairs = [(lines[i].strip(), lines[i + 1].strip()) for i in range(0, len(lines) - 1, 2)]
    tris: list = []
    i = 0
    while i < len(pairs):
        code, val = pairs[i]
        if code == "0" and val == "3DFACE":
            pts = {}
            i += 1
            while i < len(pairs) and pairs[i][0] != "0":
                c, v = pairs[i]
                if c in ("10", "20", "30", "11", "21", "31", "12", "22", "32", "13", "23", "33"):
                    pts[c] = float(v)
                i += 1
            q = [np.array([pts.get(f"1{k}", 0.0), pts.get(f"2{k}", 0.0), pts.get(f"3{k}", 0.0)]) for k in range(4)]
            tris.append([q[0], q[1], q[2]])
            if not np.allclose(q[2], q[3]):
                tris.append([q[0], q[2], q[3]])
            continue
        if code == "0" and val == "POLYLINE":
            verts, faces = [], []
            i += 1
            while i < len(pairs) and not (pairs[i][0] == "0" and pairs[i][1] == "SEQEND"):
                if pairs[i] == ("0", "VERTEX"):
                    rec = {}
                    i += 1
                    while i < len(pairs) and pairs[i][0] != "0":
                        rec[pairs[i][0]] = pairs[i][1]
                        i += 1
                    flag = int(rec.get("70", "0"))
                    if flag & 128 and not flag & 64:  # face record: 1-based vertex indices
                        ids = [abs(int(rec[k])) - 1 for k in ("71", "72", "73", "74") if k in rec and int(rec[k]) != 0]
                        faces.append(ids)
                    else:
                        verts.append([float(rec.get("10", 0)), float(rec.get("20", 0)), float(rec.get("30", 0))])
                    continue
                i += 1
            for f in faces:
                for k in range(1, len(f) - 1):
                    tris.append([verts[f[0]], verts[f[k]], verts[f[k + 1]]])
        i += 1
    if not tris:
        raise InputDataError(f"{path}: no 3D surface entities (3DFACE / polyface mesh) found in the DXF")
    return np.array(tris, float)


def dwg_to_dxf(path: Path) -> Path:
    """Convert DWG to DXF with LibreDWG (dwg2dxf) or the ODA File Converter, whichever is installed."""
    out_dir = Path(tempfile.mkdtemp(prefix="dwg2dxf_"))
    out = out_dir / (Path(path).stem + ".dxf")
    try:
        if shutil.which("dwg2dxf"):
            subprocess.run(["dwg2dxf", "-o", str(out), str(path)], check=True, capture_output=True, timeout=300)
        elif shutil.which("ODAFileConverter"):
            subprocess.run(
                [
                    "ODAFileConverter",
                    str(Path(path).parent),
                    str(out_dir),
                    "ACAD2018",
                    "DXF",
                    "0",
                    "1",
                    Path(path).name,
                ],
                check=True,
                capture_output=True,
                timeout=300,
            )
        else:
            raise InputDataError(
                "DWG received but no DWG converter is installed (LibreDWG dwg2dxf or ODA File "
                "Converter). Ask the client for DXF or STL, or install a converter."
            )
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired, OSError) as e:
        raise InputDataError(f"DWG conversion failed for {path}", context={"error": repr(e)}) from e
    if not out.exists():
        raise InputDataError(f"DWG conversion produced no DXF for {path}")
    return out


def load_cad(path: Path, scale: float | None = None) -> CadMesh:
    """Load a CAD surface in metres. `scale` converts file units (default: mm for DXF/DWG, metres otherwise,
    switching to mm automatically when the part is larger than 50 m, which is almost always a unit error)."""
    p = Path(path)
    suf = p.suffix.lower()
    if suf == ".stl":
        tris = read_stl(p)
    elif suf == ".obj":
        tris = read_obj(p)
    elif suf == ".dxf":
        tris = read_dxf(p)
    elif suf == ".dwg":
        tris = read_dxf(dwg_to_dxf(p))
    elif suf in (".step", ".stp", ".iges", ".igs"):
        raise InputDataError("STEP/IGES need the OpenCascade kernel, not available here: please supply STL")
    else:
        raise InputDataError(f"unsupported CAD format {suf}; accepted: {', '.join(CAD_SUFFIXES)}")
    if scale is None:
        ext = np.ptp(tris.reshape(-1, 3), axis=0).max()
        scale = 1e-3 if (suf in (".dxf", ".dwg") or ext > 50.0) else 1.0
    return CadMesh(tris * scale, str(p))


# ---- geometry checks ------------------------------------------------------------------------------------------------
def mesh_report(m: CadMesh) -> dict:
    t = m.triangles
    pts = t.reshape(-1, 3)
    keyed = np.round(pts / max(np.ptp(pts, axis=0).max(), 1e-12) * 1e9).astype(np.int64)
    _, inv = np.unique(keyed, axis=0, return_inverse=True)
    tri_ids = inv.reshape(-1, 3)
    edges = np.sort(np.concatenate([tri_ids[:, [0, 1]], tri_ids[:, [1, 2]], tri_ids[:, [2, 0]]]), axis=1)
    _, counts = np.unique(edges, axis=0, return_counts=True)
    cross = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    area = 0.5 * np.linalg.norm(cross, axis=1)
    volume = float(np.einsum("ij,ij->i", t[:, 0], np.cross(t[:, 1], t[:, 2])).sum() / 6.0)
    lo, hi = m.bbox
    return {
        "triangles": int(len(t)),
        "watertight": bool(np.all(counts == 2)),
        "open_edges": int((counts == 1).sum()),
        "non_manifold_edges": int((counts > 2).sum()),
        "surface_area_m2": float(area.sum()),
        "volume_m3": abs(volume),
        "bbox_min": lo.tolist(),
        "bbox_max": hi.tolist(),
        "length_m": float(hi[0] - lo[0]),
        "frontal_area_m2": frontal_area(m),
    }


def frontal_area(m: CadMesh, n: int = 200) -> float:
    """Area of the shadow projected along x (rasterised on an n x n grid over the y-z bounding box)."""
    lo, hi = m.bbox
    ys = np.linspace(lo[1], hi[1], n + 1)
    zs = np.linspace(lo[2], hi[2], n + 1)
    yc, zc = 0.5 * (ys[:-1] + ys[1:]), 0.5 * (zs[:-1] + zs[1:])
    Y, Z = np.meshgrid(yc, zc, indexing="ij")
    hit = np.zeros(Y.shape, bool)
    for tri in m.triangles:
        a, b, c = tri[:, 1:]
        d = (b[1] - c[1]) * (a[0] - c[0]) + (c[0] - b[0]) * (a[1] - c[1])
        if abs(d) < 1e-30:
            continue
        l1 = ((b[1] - c[1]) * (Y - c[0]) + (c[0] - b[0]) * (Z - c[1])) / d
        l2 = ((c[1] - a[1]) * (Y - c[0]) + (a[0] - c[0]) * (Z - c[1])) / d
        hit |= (l1 >= 0) & (l2 >= 0) & (l1 + l2 <= 1)
    return float(hit.sum() * (ys[1] - ys[0]) * (zs[1] - zs[0]))


def voxelize(m: CadMesh, origin: np.ndarray, h: tuple[float, float, float], n: tuple[int, int, int]) -> np.ndarray:
    """Solid mask on a Cartesian grid: a cell is solid when a ray along +x from the domain inlet crosses the
    surface an odd number of times before the cell centre (requires a closed surface)."""
    t = m.triangles
    yc = origin[1] + (np.arange(n[1]) + 0.5) * h[1]
    zc = origin[2] + (np.arange(n[2]) + 0.5) * h[2]
    xc = origin[0] + (np.arange(n[0]) + 0.5) * h[0]
    mask = np.zeros(n, bool)
    a, b, c = t[:, 0], t[:, 1], t[:, 2]
    e1, e2 = b - a, c - a
    for j, y in enumerate(yc):
        for k, z in enumerate(zc):
            o = np.array([origin[0] - 1.0, y, z])
            d = np.array([1.0, 0.0, 0.0])
            pv = np.cross(d, e2)
            det = np.einsum("ij,ij->i", e1, pv)
            ok = np.abs(det) > 1e-14
            inv = np.where(ok, 1.0 / np.where(ok, det, 1.0), 0.0)
            tv = o - a
            u = np.einsum("ij,ij->i", tv, pv) * inv
            qv = np.cross(tv, e1)
            v = (qv @ d) * inv
            s = np.einsum("ij,ij->i", e2, qv) * inv
            hits = np.sort(o[0] + s[ok & (u >= 0) & (v >= 0) & (u + v <= 1) & (s > 0)])
            hits = hits[np.concatenate([[True], np.diff(hits) > 1e-12])] if hits.size else hits
            mask[:, j, k] = (np.searchsorted(hits, xc) % 2) == 1
    return mask


def write_stl(m: CadMesh, path: Path) -> Path:
    t = m.triangles
    nrm = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    nrm /= np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-30)
    with Path(path).open("w") as f:
        f.write("solid asset\n")
        for tri, nn in zip(t, nrm):
            f.write(f"facet normal {nn[0]:.6e} {nn[1]:.6e} {nn[2]:.6e}\n outer loop\n")
            for p in tri:
                f.write(f"  vertex {p[0]:.9e} {p[1]:.9e} {p[2]:.9e}\n")
            f.write(" endloop\nendfacet\n")
        f.write("endsolid asset\n")
    return Path(path)


# ---- test geometry ---------------------------------------------------------------------------------------------------
def box_mesh(lo: tuple[float, float, float], hi: tuple[float, float, float]) -> CadMesh:
    x0, y0, z0 = lo
    x1, y1, z1 = hi
    v = np.array(
        [[x0, y0, z0], [x1, y0, z0], [x1, y1, z0], [x0, y1, z0], [x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]]
    )
    f = [
        (0, 2, 1),
        (0, 3, 2),
        (4, 5, 6),
        (4, 6, 7),
        (0, 1, 5),
        (0, 5, 4),
        (3, 7, 6),
        (3, 6, 2),
        (0, 4, 7),
        (0, 7, 3),
        (1, 2, 6),
        (1, 6, 5),
    ]
    return CadMesh(np.array([[v[i] for i in tri] for tri in f]), "box")


def sphere_mesh(r: float, n: int = 24, centre: tuple[float, float, float] = (0, 0, 0)) -> CadMesh:
    th = np.linspace(0, np.pi, n + 1)
    ph = np.linspace(0, 2 * np.pi, 2 * n + 1)
    P = np.stack(
        [np.outer(np.sin(th), np.cos(ph)), np.outer(np.sin(th), np.sin(ph)), np.outer(np.cos(th), np.ones_like(ph))], -1
    ) * r + np.array(centre)
    tris = []
    for i in range(n):
        for j in range(2 * n):
            a, b, c, d = P[i, j], P[i + 1, j], P[i + 1, j + 1], P[i, j + 1]
            if i > 0:
                tris.append([a, b, d])
            if i < n - 1:
                tris.append([b, c, d])
    return CadMesh(np.array(tris), "sphere")
