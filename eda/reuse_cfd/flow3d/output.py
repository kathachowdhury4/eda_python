"""Result files and compact binary blocks for the screen."""

from __future__ import annotations

import csv
import io
import json
import struct
from pathlib import Path

import numpy as np

from .geometry import Part
from .grid import PAD, Grid, _local
from .solver import Result, Solver

MAX_SURFACE = 160_000


def block(head: dict, arrays: dict[str, np.ndarray]) -> bytes:
    """4-byte length, JSON header (with the place of every array), then the numbers (little endian, 4-byte steps)."""
    at, info, parts = 0, {}, []
    for k, a in arrays.items():
        kind = {"f": "f4", "i": "i4", "u": "u2"}[np.asarray(a).dtype.kind]
        b = np.ascontiguousarray(a, dtype="<" + kind).tobytes()
        b += b"\0" * (-len(b) % 4)
        info[k] = {"type": kind, "at": at, "count": int(np.asarray(a).size), "shape": list(np.asarray(a).shape)}
        at += len(b)
        parts.append(b)
    h = json.dumps({**head, "arrays": info}).encode()
    h += b" " * (-(len(h) + 4) % 4)
    return struct.pack("<I", len(h)) + h + b"".join(parts)


def part_block(part: Part, extra: dict) -> bytes:
    size = float((part.high - part.low).max())
    head = {
        **extra,
        "title": part.title,
        "faces": part.face_table(),
        "low": part.low.tolist(),
        "high": part.high.tolist(),
        "size": size,
        "volume": abs(part.signed_volume()),
        "focus": None if part.focus is None else [part.focus[0].tolist(), part.focus[1].tolist()],
    }
    return block(
        head,
        {
            "points": part.points.astype(np.float32),
            "tris": part.tris.astype(np.int32),
            "face": part.face.astype(np.int32),
        },
    )


def inner_box(grid: Grid) -> tuple[slice, ...]:
    return tuple(slice(PAD, n - PAD) for n in grid.n)


def grid_arrays(grid: Grid) -> dict[str, np.ndarray]:
    box = inner_box(grid)
    return {
        "x": grid.centres(0)[box[0]].astype(np.float32),
        "y": grid.centres(1)[box[1]].astype(np.float32),
        "z": grid.centres(2)[box[2]].astype(np.float32),
        "phi": np.where(grid.zone[1::2, 1::2, 1::2] > 0, -np.abs(grid.centre_phi()), grid.centre_phi())[box].astype(
            np.float32
        ),
        "lx": grid.x[0][::2][PAD:-PAD].astype(np.float32),
        "ly": grid.x[1][::2][PAD:-PAD].astype(np.float32),
        "lz": grid.x[2][::2][PAD:-PAD].astype(np.float32),
    }


def _into_wall(grid: Grid, q: np.ndarray) -> np.ndarray:
    """Carry the values of the fluid cells into the first closed cells, so that pictures reach the wall smoothly."""
    from scipy.ndimage import distance_transform_edt

    dry = ~np.isfinite(q)
    far, at = distance_transform_edt(dry, return_indices=True)
    return np.where(dry & (far <= 2.0), q[tuple(at)], q)


def field_block(
    grid: Grid, speed: np.ndarray, p: np.ndarray, t: np.ndarray | None, head: dict, small: bool = False
) -> bytes:
    """Speed, pressure and temperature in the cells; small=True packs them in 16 bits (for the pictures in time)."""
    box = inner_box(grid)
    f = {"u": speed[0][box], "v": speed[1][box], "w": speed[2][box], "p": _into_wall(grid, p)[box]}
    if t is not None:
        f["t"] = _into_wall(grid, t)[box]
    if not small:
        return block(head, {**grid_arrays(grid), **{k: v.astype(np.float32) for k, v in f.items()}})
    pack, scale = {}, {}
    for k, v in f.items():
        ok = np.isfinite(v)
        lo, hi = (float(v[ok].min()), float(v[ok].max())) if ok.any() else (0.0, 0.0)
        step = (hi - lo) / 65000 or 1.0
        pack[k] = np.where(ok, np.round((np.nan_to_num(v) - lo) / step), 65535).astype(np.uint16)
        scale[k] = [lo, step]
    return block({**head, "scale": scale}, pack)


def surface_block(solver: Solver) -> bytes:
    """The walls in fine triangles with pressure, wall friction and temperature at every corner."""
    from scipy.spatial import cKDTree

    g, part = solver.g, solver.g.part
    opening = [o.face for o in g.openings]
    keep = ~np.isin(part.face, opening)
    if part.focus is not None:
        keep &= part.face >= 6
        if not keep.any():
            keep = ~np.isin(part.face, opening)
    soup, face = part.soup[keep], part.face[keep]
    fine, fface = _refine(soup, face, g)
    pts, inv = np.unique(fine.reshape(-1, 3).astype(np.float32), axis=0, return_inverse=True)
    w = solver.wall_values()
    if len(w["cell"]) == 0:
        raise ValueError("no wall cells")
    at = np.unravel_index(w["cell"], g.n)
    cen = np.stack([g.centres(a)[at[a]] for a in range(3)], 1)
    d, k = cKDTree(cen).query(pts, k=min(6, len(cen)))
    d, k = d.reshape(len(pts), -1), k.reshape(len(pts), -1)
    we = 1 / (d + 0.3 * d[:, :1] + 1e-12) ** 2
    we /= we.sum(1, keepdims=True)
    arr = {
        "points": pts,
        "tris": inv.reshape(-1, 3).astype(np.int32),
        "face": fface.astype(np.int32),
        "pressure": (w["pressure"][k] * we).sum(1).astype(np.float32),
        "friction": (w["friction"][k] * we).sum(1).astype(np.float32),
    }
    if solver.t is not None:
        arr["temperature"] = _wall_temperature(solver, w["cell"], k, we).astype(np.float32)
    return block({"names": g.names}, arr)


def _refine(soup: np.ndarray, face: np.ndarray, g: Grid) -> tuple[np.ndarray, np.ndarray]:
    """Split the wall triangles to about 1.5 cells, or coarser when that would give too many."""
    for size in (1.5, 2.5, 4.0, 7.0, 12.0):
        limit = size * _local(g.x, soup.mean(1)).min()
        e = np.linalg.norm(soup[:, [1, 2, 0]] - soup, axis=2).max(1)
        if (np.maximum(e / limit, 1) ** 1.3).sum() < MAX_SURFACE / 2:
            break
    s, f = soup, face
    while len(s) < MAX_SURFACE:
        e = np.linalg.norm(s[:, [1, 2, 0]] - s, axis=2)
        big = e.max(1) > limit
        if not big.any():
            break
        r = np.flatnonzero(big)
        k = e[r].argmax(1)
        a, b, c = s[r, k], s[r, (k + 1) % 3], s[r, (k + 2) % 3]
        m = 0.5 * (a + b)
        s = np.concatenate([s[~big], np.stack([a, m, c], 1), np.stack([m, b, c], 1)])
        f = np.concatenate([f[~big], f[r], f[r]])
    return s, f


def _wall_temperature(solver: Solver, cells: np.ndarray, k: np.ndarray, we: np.ndarray) -> np.ndarray:
    """Temperature of the wall itself: the given one, or the one that carries the given heat flux."""
    c = solver.c
    t = solver.t.ravel()[cells]  # type: ignore[union-attr]
    face = solver.wall_id
    given = np.array([np.nan if x is None or x.temperature is None else x.temperature for x in solver.cond] + [np.nan])
    flux = np.array([0.0 if x is None or x.heat_flux is None else x.heat_flux for x in solver.cond] + [0.0])
    gap = solver._wall_gap()
    tw = t + flux[face] * gap / c.conductivity
    if solver.turb != "none":
        from .walls import wall_conductance, wall_units

        sp = np.sqrt((solver._cell_speed() ** 2).sum(0)).ravel()[cells]
        pr = c.viscosity * c.heat_capacity / c.conductivity
        tw = t + flux[face] * gap / c.conductivity / wall_conductance(wall_units(sp, gap, c.nu), pr)
    tw = np.where(np.isfinite(given[face]), given[face], tw)
    return (tw[k] * we).sum(1)


def write_vtr(path: Path, res: Result) -> Path:
    """Result as a VTK rectilinear grid (text header, binary numbers), readable by common viewers."""
    g = res.grid
    box = inner_box(g)
    n = [s.stop - s.start for s in box]
    data: list[bytes] = []
    at = 0

    def add(a: np.ndarray) -> int:
        nonlocal at
        b = np.ascontiguousarray(a, "<f4").tobytes()
        data.append(struct.pack("<I", len(b)) + b)
        here, at = at, at + 4 + len(b)
        return here

    order = lambda a: np.nan_to_num(a[box]).transpose(2, 1, 0)  # noqa: E731
    uvw = np.stack([order(res.speed[a]) for a in range(3)], -1)
    arrays = [("speed", 3, uvw), ("pressure", 1, order(res.pressure)), ("wall_distance", 1, order(g.centre_phi()))]
    if res.temperature is not None:
        arrays.append(("temperature", 1, order(res.temperature)))
    cells = "".join(
        f'<DataArray type="Float32" Name="{k}" NumberOfComponents="{c}" format="appended" offset="{add(a)}"/>'
        for k, c, a in arrays
    )
    lines = "".join(
        f'<DataArray type="Float32" format="appended" offset="{add(g.x[a][::2][PAD:-PAD])}"/>' for a in range(3)
    )
    ext = f"0 {n[0]} 0 {n[1]} 0 {n[2]}"
    head = (
        '<?xml version="1.0"?><VTKFile type="RectilinearGrid" version="0.1" byte_order="LittleEndian">'
        f'<RectilinearGrid WholeExtent="{ext}"><Piece Extent="{ext}"><CellData>{cells}</CellData>'
        f'<Coordinates>{lines}</Coordinates></Piece></RectilinearGrid><AppendedData encoding="raw">_'
    )
    path.write_bytes(head.encode() + b"".join(data) + b"</AppendedData></VTKFile>")
    return path


def report_csv(answer: dict) -> str:
    """Report as a table: section, name, value, unit."""
    out = io.StringIO()
    w = csv.writer(out)
    w.writerow(["section", "name", "value", "unit"])
    r = answer["report"]
    for s in [*answer["decision"]["steps"], answer["release"]]:
        w.writerow(["pipeline", s["step"], s["text"], ""])
    units = {"flow": "m3/s", "pressure": "Pa", "temperature": "degC", "heat": "W"}
    for k, v in r["openings"].items():
        for q, x in v.items():
            w.writerow([f"opening {k}", q, f"{x:.8g}", units[q]])
    for k, u in (
        ("pressure_drop", "Pa"),
        ("top_speed", "m/s"),
        ("largest_friction", "Pa"),
        ("volume_balance", "-"),
        ("heat_balance", "-"),
        ("cells", "-"),
        ("steps", "-"),
        ("time", "s"),
        ("seconds", "s"),
    ):
        if k in r:
            w.writerow(["result", k.replace("_", " "), f"{r[k]:.8g}", u])
    for k, f in r["faces"].items():
        for part in ("pressure_force", "friction_force"):
            for ax, x in zip("xyz", f[part]):
                w.writerow([f"face {k}", f"{part.replace('_', ' ')} {ax}", f"{x:.8g}", "N"])
    for k, q in r.get("wall_heat", {}).items():
        w.writerow([f"face {k}", "heat into the fluid", f"{q:.8g}", "W"])
    for c in answer["release"]["changes"]:
        w.writerow(["core", c["name"], f"{c['core']:.8g}", ""])
        w.writerow(["released", c["name"], f"{c['released']:.8g}", ""])
    for m in answer.get("mesh_study", []):
        w.writerow(["mesh study", m["name"], f"{100 * m['error']:.3g}", "% expected error"])
    return out.getvalue()
