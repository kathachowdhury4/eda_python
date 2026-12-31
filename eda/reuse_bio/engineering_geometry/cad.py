"""CAD / geometry input for the engineering solvers.

Readers (shared with the CFD engine): STL (ASCII/binary), OBJ, DXF 3DFACE/polyface meshes, DWG via an open
converter (LibreDWG dwg2dxf or ODA File Converter). New for engineering:

* mass properties of a closed surface (volume, mass, centroid, inertia tensor about the centroid) by the
  divergence theorem on signed tetrahedra;
* 2D section properties (A, centroid, Ixx, Iyy, Ixy, principal axes, section moduli, radius of gyration) of a closed
  DXF LWPOLYLINE / POLYLINE profile (outer boundary plus holes) by Green's theorem, or of a slice through the 3D mesh;
* member idealisation: length along the principal axis, slenderness and a beam/column/plate classification, which
  feed structures, dynamics and thermal solvers directly.

STEP/IGES need OpenCascade and are not read: ask for STL or DXF.
"""

from __future__ import annotations

import math
import shutil
import struct
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np

CAD_SUFFIXES = (".stl", ".obj", ".dxf", ".dwg")


class InputDataError(ValueError):
    def __init__(self: InputDataError, msg: str, context: dict | None = None) -> None:
        super().__init__(msg)
        self.context = context or {}


@dataclass
class CadMesh:
    triangles: np.ndarray  # (n, 3, 3) metres
    source: str

    @property
    def bbox(self: CadMesh) -> tuple[np.ndarray, np.ndarray]:
        pts = self.triangles.reshape(-1, 3)
        return pts.min(0), pts.max(0)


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
    """Load a CAD surface in metres (DXF/DWG default mm; other formats m, switching to mm above 50 m extent)."""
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


# ---- 3D mass properties --------------------------------------------------------------------------------------------
def mass_properties(m: CadMesh, density: float = 1.0) -> dict:
    """Volume, centroid and inertia tensor (about the centroid) of a closed, consistently oriented surface."""
    t = m.triangles
    a, b, c = t[:, 0], t[:, 1], t[:, 2]
    v = np.einsum("ij,ij->i", a, np.cross(b, c)) / 6.0  # signed tetra volumes with apex at origin
    V = v.sum()
    if abs(V) < 1e-18:
        raise InputDataError("surface encloses no volume (open or inconsistently oriented)")
    sgn = math.copysign(1.0, V)
    v, V = v * sgn, abs(V)
    cen = (v[:, None] * (a + b + c) / 4).sum(0) / V
    # second moments  int x_i x_j dV over each tetra (origin, a, b, c): v/20 (sum_k p_k p_k^T + (sum p)(sum p)^T)
    s = a + b + c
    S = (
        np.einsum("n,ni,nj->ij", v, a, a)
        + np.einsum("n,ni,nj->ij", v, b, b)
        + np.einsum("n,ni,nj->ij", v, c, c)
        + np.einsum("n,ni,nj->ij", v, s, s)
    ) / 20.0
    S -= V * np.outer(cen, cen)
    I = (np.trace(S) * np.eye(3) - S) * density
    w, vec = np.linalg.eigh(I)
    return {
        "volume_m3": float(V),
        "mass_kg": float(V * density),
        "centroid_m": cen.tolist(),
        "inertia_kgm2": I.tolist(),
        "principal_moments": w.tolist(),
        "principal_axes": vec.T.tolist(),
    }


def member_idealisation(m: CadMesh) -> dict:
    """Length along the axis of least inertia, equivalent section, slenderness and member class."""
    mp = mass_properties(m)
    axis = np.array(mp["principal_axes"][0])
    pts = m.triangles.reshape(-1, 3) @ axis
    L = float(np.ptp(pts))
    A = mp["volume_m3"] / L
    # second moment of area from the transverse principal moments (unit density): I_t = (I_axis_perp - A L^3/12 ...)
    Ip = np.array(mp["principal_moments"])
    J_axis = Ip[0] / L  # polar moment of area
    I_min = max((Ip[1] - A * L**3 / 12) / L, 0.0)
    r = math.sqrt(I_min / A) if I_min > 0 else math.sqrt(J_axis / (2 * A))
    lo, hi = m.bbox
    dims = sorted(hi - lo)
    cls = (
        "plate/shell"
        if dims[0] < 0.1 * dims[1] and dims[1] > 0.3 * dims[2]
        else ("beam/column" if L / max(dims[1], 1e-12) > 5 else "solid/block")
    )
    return {
        "length_m": L,
        "area_m2": A,
        "I_min_m4": I_min,
        "J_m4": J_axis,
        "radius_of_gyration_m": r,
        "slenderness": L / r if r > 0 else float("inf"),
        "class": cls,
        "thickness_m": float(dims[0]),
    }


# ---- 2D section properties -----------------------------------------------------------------------------------------
def polygon_section(outer: np.ndarray, holes: list[np.ndarray] | None = None) -> dict:
    """Section properties of a polygon (outer boundary, optional holes) by Green's theorem."""

    def raw(p: np.ndarray) -> np.ndarray:
        x, y = p[:, 0], p[:, 1]
        x1, y1 = np.roll(x, -1), np.roll(y, -1)
        cr = x * y1 - x1 * y
        A = cr.sum() / 2
        Sx = ((y + y1) * cr).sum() / 6  # first moment about x axis
        Sy = ((x + x1) * cr).sum() / 6
        Ixx = ((y * y + y * y1 + y1 * y1) * cr).sum() / 12
        Iyy = ((x * x + x * x1 + x1 * x1) * cr).sum() / 12
        Ixy = ((x * y1 + 2 * x * y + 2 * x1 * y1 + x1 * y) * cr).sum() / 24
        return np.sign(A) * np.array([A, Sx, Sy, Ixx, Iyy, Ixy])

    tot = raw(np.asarray(outer, float))
    for h in holes or []:
        tot -= raw(np.asarray(h, float))
    A, Sx, Sy, Ixx, Iyy, Ixy = tot
    if A <= 0:
        raise InputDataError("section has no positive area")
    xc, yc = Sy / A, Sx / A
    Ixc, Iyc, Ixyc = Ixx - A * yc * yc, Iyy - A * xc * xc, Ixy - A * xc * yc
    avg, dif = (Ixc + Iyc) / 2, math.hypot((Ixc - Iyc) / 2, Ixyc)
    pts = np.asarray(outer, float)
    ymax = max(abs(pts[:, 1] - yc).max(), 1e-12)
    xmax = max(abs(pts[:, 0] - xc).max(), 1e-12)
    return {
        "A": A,
        "xc": xc,
        "yc": yc,
        "Ixx": Ixc,
        "Iyy": Iyc,
        "Ixy": Ixyc,
        "I1": avg + dif,
        "I2": avg - dif,
        "theta_deg": math.degrees(0.5 * math.atan2(-2 * Ixyc, Ixc - Iyc)),
        "Zx": Ixc / ymax,
        "Zy": Iyc / xmax,
        "r_min": math.sqrt((avg - dif) / A),
    }


def read_dxf_profiles(path: Path) -> list[np.ndarray]:
    """Closed LWPOLYLINE / POLYLINE profiles from a DXF (x, y in drawing units)."""
    lines = [s.strip() for s in Path(path).read_text(errors="ignore").splitlines()]
    pairs = list(zip(lines[0::2], lines[1::2]))
    out, cur, in_poly = [], [], None
    x = None
    for code, val in pairs:
        if code == "0":
            if in_poly == "LW" and len(cur) >= 3:
                out.append(np.array(cur))
            if val == "SEQEND" and in_poly == "PL" and len(cur) >= 3:
                out.append(np.array(cur))
            if val == "LWPOLYLINE":
                in_poly, cur = "LW", []
            elif val == "POLYLINE":
                in_poly, cur = "PL", []
            elif val not in ("VERTEX",) and in_poly == "LW":
                in_poly = None
            elif val == "SEQEND":
                in_poly = None
        elif in_poly and code == "10":
            x = float(val)
        elif in_poly and code == "20" and x is not None:
            cur.append((x, float(val)))
            x = None
    return [p for p in out if len(p) >= 3]


def dxf_section(path: Path, scale: float = 1e-3) -> dict:
    """Largest closed profile is the outer boundary; profiles inside it are holes."""
    profs = sorted(read_dxf_profiles(path), key=lambda p: -polygon_section(p)["A"])
    if not profs:
        raise InputDataError(f"{path}: no closed LWPOLYLINE/POLYLINE profile found")
    outer = profs[0] * scale
    holes = [p * scale for p in profs[1:]]
    return polygon_section(outer, holes)


def slice_section(m: CadMesh, axis: int = 0, at: float | None = None) -> dict:
    """Section properties of the cut through the mesh at coordinate `at` along `axis` (segments chained to loops)."""
    lo, hi = m.bbox
    at = 0.5 * (lo[axis] + hi[axis]) if at is None else at
    o = [i for i in range(3) if i != axis]
    segs = []
    for tri in m.triangles:
        d = tri[:, axis] - at
        pts = []
        for i in range(3):
            j = (i + 1) % 3
            if (d[i] > 0) != (d[j] > 0):
                s = d[i] / (d[i] - d[j])
                pts.append(tri[i, o] + s * (tri[j, o] - tri[i, o]))
        if len(pts) == 2:
            segs.append(pts)
    if not segs:
        raise InputDataError("slice plane does not cut the part")
    key = lambda p: (round(p[0], 9), round(p[1], 9))  # noqa: E731
    adj: dict = {}
    for a, b in segs:
        adj.setdefault(key(a), []).append(key(b))
        adj.setdefault(key(b), []).append(key(a))
    loops, seen = [], set()
    for start in adj:
        if start in seen:
            continue
        loop, prev, cur = [start], None, start
        seen.add(start)
        while True:
            nxt = [n for n in adj[cur] if n != prev and n not in seen]
            if not nxt:
                break
            prev, cur = cur, nxt[0]
            seen.add(cur)
            loop.append(cur)
        if len(loop) >= 3:
            loops.append(np.array(loop))
    loops.sort(key=lambda p: -abs((p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1]).sum()))
    return polygon_section(loops[0], loops[1:])


# ---- test shapes ---------------------------------------------------------------------------------------------------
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
        (2, 3, 7),
        (2, 7, 6),
        (1, 2, 6),
        (1, 6, 5),
        (3, 0, 4),
        (3, 4, 7),
    ]
    return CadMesh(np.array([[v[i] for i in t] for t in f]), "box")


def write_stl(m: CadMesh, path: Path) -> Path:
    with Path(path).open("w") as f:
        f.write("solid part\n")
        for t in m.triangles:
            n = np.cross(t[1] - t[0], t[2] - t[0])
            n = n / (np.linalg.norm(n) or 1)
            f.write(f"facet normal {n[0]} {n[1]} {n[2]}\nouter loop\n")
            for p in t:
                f.write(f"vertex {p[0]} {p[1]} {p[2]}\n")
            f.write("endloop\nendfacet\n")
        f.write("endsolid part\n")
    return Path(path)
