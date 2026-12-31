"""Incompressible flow with heat and turbulence on the automatic mesh of flow3d.grid.

    du/dt + (u . grad) u = -grad p / rho + div((nu + nu_t) grad u) - beta (T - T0) g,    div u = 0
    dT/dt + div(u T)     = div((a + nu_t / Pr_t) grad T)

Method: staggered grid, pressure correction (van Kan, SIAM J. Sci. Stat. Comput. 7 (1986)), convection explicit and
friction implicit with the two-step backward formula, multigrid conjugate gradients for the pressure.

Choices (core first, upgrade second; flow3d.selector decides):
  walls       "stepped"  walls follow the cell sides (stair steps)
              "cut"      open part of every cell side and true wall distance (Ng, Min and Gibou, J. Comput. Phys. 228
                         (2009))
  scheme      "first"    first-order upwind convection
              "second"   second-order upwind convection with a limiter (van Leer, J. Comput. Phys. 32 (1979))
  turbulence  "mixing"   mixing length from the wall distance
              "one_equation"  Spalart-Allmaras transport equation (terms from eda.reuse_cfd.fv3d.sa)
"""

from __future__ import annotations
from dataclasses import dataclass as _phase_dataclass
from typing import Any as _EDAAny

import math
import time
from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp

from eda.reuse_cfd.cfd_core.logging_setup import get_logger

from .case import FlowCase
from .errors import DivergedError, Flow3DError, MeshSizeError
from .grid import Grid, open_fraction
from .linear import Diagonal, Multigrid, bicgstab, cg
from .walls import KAPPA, layer_viscosity, wall_conductance, wall_units, wall_viscosity

log = get_logger(__name__)
IN, OUT, INNER, DRY = 1, 2, 3, 0
PR_T = 0.9
LEAST = 0.08  # smallest wall distance used, in cell sizes


def _sl(axis: int, s: slice) -> tuple:
    return tuple(s if a == axis else slice(None) for a in range(3))


def _between(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Effective viscosity or conductivity between two points: logarithmic mean, exact for a straight-line change."""
    q = b / a
    near = np.abs(q - 1) < 1e-3
    with np.errstate(divide="ignore", invalid="ignore"):
        m = (b - a) / np.log(q)
    return np.where(near, 0.5 * (a + b), m)


@dataclass
class Side:
    """Unknown speeds normal to one axis and their links to neighbours and walls."""

    axis: int
    open: np.ndarray  # speed point carries flow
    free: np.ndarray  # flat numbers of the unknown speeds
    copy_to: np.ndarray  # points behind an outlet
    copy_from: np.ndarray
    fixed: np.ndarray  # prescribed inlet speeds (flat numbers)
    row: np.ndarray
    col: np.ndarray
    link: np.ndarray  # area / distance of every link between two unknown speeds
    ext_row: np.ndarray  # links to prescribed speeds
    ext_node: np.ndarray
    ext_link: np.ndarray
    wall_row: np.ndarray  # links to walls
    wall_link: np.ndarray  # area / distance
    wall_dist: np.ndarray  # shortest distance to the wall
    wall_face: np.ndarray
    wall_speed: np.ndarray
    tangential: np.ndarray
    room: np.ndarray  # volume that belongs to each unknown speed
    order: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    ptr: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    idx: np.ndarray = field(default_factory=lambda: np.zeros(0, int))


@dataclass
class Result:
    speed: np.ndarray  # (3, nx, ny, nz) at the cell centres
    pressure: np.ndarray
    temperature: np.ndarray | None
    nut: np.ndarray | None
    report: dict
    history: list
    frames: list
    grid: Grid
    solver: Solver


class Solver:
    """One run. Use `run()`; `progress(step, info)` is called regularly and may raise CancelledError."""

    def __init__(
        self: Solver,
        grid: Grid,
        case: FlowCase,
        walls: str,
        scheme: str,
        turbulence: str,
        progress: Callable[[int, dict], None] | None = None,
    ) -> None:
        self.g, self.c = grid, case
        self.cut, self.second, self.turb = walls == "cut", scheme == "second", turbulence
        self.progress = progress
        shape = [tuple(-1 if b == a else 1 for b in range(3)) for a in range(3)]
        self.w = [grid.width(a).reshape(shape[a]) for a in range(3)]  # cell sizes
        self.gap = [grid.gap(a).reshape(shape[a]) for a in range(3)]  # distances between cell centres
        self.area = [self.w[1] * self.w[2], self.w[0] * self.w[2], self.w[0] * self.w[1]]
        self.vol = self.w[0] * self.w[1] * self.w[2]
        self.small = np.minimum(np.minimum(self.w[0], self.w[1]), self.w[2])
        self.cond = [case.faces.get(n) for n in grid.names]
        self._cells()
        self.sides = [self._side(a) for a in range(3)]
        self._pressure_matrix()
        self._scalars()

    # -------------------------------------------------------------------------------------------------- set-up
    def _cells(self: Solver) -> None:
        g = self.g
        pc, zc = g.centre_phi(), g.zone[1::2, 1::2, 1::2]
        kinds = np.array([DRY] + [IN if o.kind == "inlet" else OUT for o in g.openings])
        self.true_open = [open_fraction(g.phi, a) for a in range(3)]
        fluid = pc > 0
        if self.cut:
            node = [
                g.phi[tuple(slice(0, None, 2) if b == a else slice(1, None, 2) for b in range(3))] for a in range(3)
            ]
            carry = [(node[a] > 0) & (self.true_open[a] > 1e-9) for a in range(3)]
        else:
            carry = []
            for a in range(3):
                o = np.zeros([v + (b == a) for b, v in enumerate(g.n)], bool)
                o[_sl(a, slice(1, -1))] = fluid[_sl(a, slice(None, -1))] & fluid[_sl(a, slice(1, None))]
                carry.append(o)
        any_open = np.zeros(g.n, bool)
        for a in range(3):
            any_open |= carry[a][_sl(a, slice(None, -1))] | carry[a][_sl(a, slice(1, None))]
        kind = np.where(any_open, np.where(zc > 0, kinds[zc], INNER), DRY)
        self.kind = self._drop_pockets(kind, carry)
        for a in range(3):  # sides of removed pockets are closed
            wet = np.pad(self.kind != DRY, [(1, 1) if b == a else (0, 0) for b in range(3)])
            carry[a] &= wet[_sl(a, slice(None, -1))] | wet[_sl(a, slice(1, None))]
        self.carry = carry
        self.alpha = [np.where(carry[a], self.true_open[a] if self.cut else 1.0, 0.0) for a in range(3)]
        self.zone_c = zc
        self.dist = np.where(pc > 0, pc, 0.0)
        far = g.near[1::2, 1::2, 1::2] < 0
        if self.turb != "none" and far.any():  # distances beyond the exact band
            slip = self._slip_only()
            d = self._far_distance(slip)
            self.dist = np.where(far, np.maximum(d, pc), np.maximum(pc, 0))
            self.dist = np.where(self._near_slip(), np.maximum(d, self.dist), self.dist)

    def _far_distance(self: Solver, wall: np.ndarray) -> np.ndarray:
        """Distance of every cell to the nearest wall cell."""
        from scipy.spatial import cKDTree

        at = [self.g.centres(a) for a in range(3)]
        w = np.nonzero(wall & (np.abs(self.g.centre_phi()) < 1.2 * self.small * 2))
        out = np.full(self.g.n, np.inf)
        inner = np.nonzero(self.kind != DRY)
        if len(w[0]):
            tree = cKDTree(np.stack([at[a][w[a]] for a in range(3)], 1))
            out[inner] = tree.query(np.stack([at[a][inner[a]] for a in range(3)], 1))[0]
            out[inner] = np.maximum(out[inner] - 0.5 * np.broadcast_to(self.small, out.shape)[inner], 0)
        else:
            out[inner] = float(np.linalg.norm(self.g.part.high - self.g.part.low))
        return np.where(np.isfinite(out), out, 0)

    def _is_slip(self: Solver, faces: np.ndarray) -> np.ndarray:
        """True where the nearest face is an opening or a wall without friction."""
        smooth = np.array([c is not None and c.type in ("slip", "inlet", "outlet") for c in self.cond] + [False])
        return smooth[faces]

    def _slip_only(self: Solver) -> np.ndarray:
        near = self.g.near[1::2, 1::2, 1::2]
        return (self.kind == DRY) & (near >= 0) & ~self._is_slip(near)

    def _near_slip(self: Solver) -> np.ndarray:
        near = self.g.near[1::2, 1::2, 1::2]
        return (near >= 0) & self._is_slip(near)

    def _drop_pockets(self: Solver, kind: np.ndarray, carry: list[np.ndarray]) -> np.ndarray:
        """Keep the connected region that holds the openings, or the largest one in a closed space."""
        from scipy.sparse.csgraph import connected_components

        num = np.arange(kind.size).reshape(kind.shape)
        a_, b_ = [], []
        for a in range(3):
            o = carry[a][_sl(a, slice(1, -1))]
            a_.append(num[_sl(a, slice(None, -1))][o])
            b_.append(num[_sl(a, slice(1, None))][o])
        r, c = np.concatenate(a_), np.concatenate(b_)
        _, lab = connected_components(sp.coo_matrix((np.ones(len(r), np.int8), (r, c)), shape=(kind.size,) * 2), False)
        lab = lab.reshape(kind.shape)
        wet = kind != DRY
        if not wet.any():
            raise MeshSizeError("no fluid cells were found; ask for more cells")
        marks = kind == OUT
        if not marks.any():
            marks = kind == IN
        good = np.unique(lab[marks]) if marks.any() else np.array([np.bincount(lab[wet]).argmax()])
        out = np.where(np.isin(lab, good) & wet, kind, DRY)
        if (kind == IN).any() and not (out == IN).any():
            raise Flow3DError("the inlet and the outlet are not connected; check the part or ask for more cells")
        return out

    def _side(self: Solver, a: int) -> Side:
        g = self.g
        shape = self.carry[a].shape
        kind = np.pad(self.kind, [(1, 1) if b == a else (0, 0) for b in range(3)])
        k0, k1 = kind[_sl(a, slice(None, -1))], kind[_sl(a, slice(1, None))]
        opened = self.carry[a]
        fixed = opened & ((k0 == IN) | (k1 == IN))
        free = opened & ~fixed & ((k0 == INNER) | (k1 == INNER))
        copy = opened & ~fixed & ~free
        num = np.full(int(np.prod(shape)), -1)
        fr = np.flatnonzero(free)
        num[fr] = np.arange(len(fr))
        sel = tuple(slice(0, None, 2) if b == a else slice(1, None, 2) for b in range(3))
        phi, near = g.phi[sel].ravel(), g.near[sel].ravel()
        op, cp = opened.ravel(), copy.ravel()
        stride = (shape[1] * shape[2], shape[2], 1)
        rows, cols, links = [], [], []
        er, en, el = [], [], []
        wr, wl, wd, wf, wt = [], [], [], [], []
        me = np.arange(len(fr))
        slip = self._is_slip(near)
        ijk = np.unravel_index(fr, shape)
        flat = [w.ravel() for w in self.w]
        gaps = [w.ravel() for w in self.gap]
        size = [gaps[b][ijk[b]] if b == a else flat[b][ijk[b]] for b in range(3)]  # box around each speed point
        room = size[0] * size[1] * size[2]
        return _assemble_side_stencil(self, a, _SideGeometryState(g, shape, opened, fixed, copy, num, fr, phi, near, op, cp, stride, me, slip, ijk, flat, gaps, size, room), _SideSparseTerms(rows, cols, links, er, en, el, wr, wl, wd, wf, wt))

    def _pressure_matrix(self: Solver) -> None:
        kind = self.kind
        inner = kind == INNER
        self.p_num = np.full(kind.shape, -1)
        self.p_num[inner] = np.arange(int(inner.sum()))
        n = int(inner.sum())
        if n < 50:
            raise MeshSizeError("the mesh is too coarse: almost no fluid cells were found; ask for more cells")
        r, c, v = [], [], []
        diag = np.zeros(n)
        for a in range(3):
            sd = self.sides[a]
            f = np.zeros(sd.open.size, bool)
            f[sd.free] = True
            f = f.reshape(sd.open.shape)[_sl(a, slice(1, -1))]
            co = (self.alpha[a][_sl(a, slice(1, -1))] * self.area[a] / self.gap[a][_sl(a, slice(1, -1))])[f]
            i, j = self.p_num[_sl(a, slice(None, -1))][f], self.p_num[_sl(a, slice(1, None))][f]
            np.add.at(diag, i[i >= 0], co[i >= 0])
            np.add.at(diag, j[j >= 0], co[j >= 0])
            both = (i >= 0) & (j >= 0)
            r += [i[both], j[both]]
            c += [j[both], i[both]]
            v += [-co[both], -co[both]]
        self.closed_space = not (kind == OUT).any()
        if self.closed_space:
            diag[0] *= 2.0  # fixes the pressure level
        lone = diag <= 0
        diag[lone] = 1.0
        me = np.arange(n)
        self.L = sp.csr_matrix(
            (np.concatenate([*v, diag]), (np.concatenate([*r, me]), np.concatenate([*c, me]))), shape=(n, n)
        )
        self.mg = Multigrid(self.L, np.argwhere(inner))
        self.n_cells = n

    def _scalars(self: Solver) -> None:
        """Volume of the fluid in each cell, wall area vectors for forces and heat, start fields."""
        g, c = self.g, self.c
        ph = g.phi
        frac = np.zeros(g.n)
        half = 0.5 * self.small
        for w, off in ((8, (1, 1, 1)),) + tuple((1, (i, j, k)) for i in (0, 2) for j in (0, 2) for k in (0, 2)):
            s = tuple(slice(o, o + 2 * n, 2) for o, n in zip(off, g.n))
            frac += w * np.clip(0.5 + ph[s] / (2 * half), 0, 1)
        self.fill = np.clip(frac / 16, 0.02, 1) if self.cut else np.ones(g.n)
        op = self.true_open if self.cut else [o.astype(float) for o in self.carry]
        self._wall_pieces(op)
        self.u = [self.closed[a].copy() for a in range(3)]
        self.p = np.zeros(g.n)
        for i, o in enumerate(g.openings):
            if o.kind == "outlet":
                self.p[(self.zone_c == i + 1) & (self.kind == OUT)] = c.faces[o.name].pressure
        self._inlet_speeds()
        self.t = np.full(g.n, c.start_temperature) if c.heat else None
        if c.heat:
            for i, o in enumerate(g.openings):
                f = c.faces[o.name]
                self.t[self.zone_c == i + 1] = c.start_temperature if f.temperature is None else f.temperature
        self.nut = np.zeros(g.n)
        self.nt = np.zeros(g.n)
        nus = 3 * c.nu
        if self.turb == "one_equation":
            self.nt[self.kind != DRY] = nus
        self.nt_in = nus

    def _wall_pieces(self: Solver, op: list[np.ndarray]) -> None:
        """Wall area vector (out of the fluid) of every inner cell, one piece for each wall face that it touches."""
        g = self.g
        opening = [o.face for o in g.openings]
        inner = np.flatnonzero(self.kind == INNER)
        at = np.unravel_index(inner, g.n)
        main = g.near[1::2, 1::2, 1::2].ravel()[inner].astype(int)
        cell, face, vec = [], [], []
        for a in range(3):
            area = np.broadcast_to(self.area[a], g.n).ravel()[inner]
            for s in (0, 1):
                side = tuple(v + (s if b == a else 0) for b, v in enumerate(at))
                shut = (1 - op[a][side]) * area
                q = tuple(2 * v + (2 * s if b == a else 1) for b, v in enumerate(at))
                f = g.near[q].astype(int)
                f = np.where((f < 0) | np.isin(f, opening), main, f)
                use = shut > 1e-9 * area
                v = np.zeros((int(use.sum()), 3))
                v[:, a] = (2 * s - 1) * shut[use]
                cell.append(inner[use])
                face.append(f[use])
                vec.append(v)
        c, f, v = np.concatenate(cell), np.concatenate(face), np.concatenate(vec)
        f = np.where(np.isin(f, opening), -1, f)
        key, inv = np.unique(c * (len(g.names) + 2) + f + 1, return_inverse=True)
        total = np.stack([np.bincount(inv, v[:, a], len(key)) for a in range(3)])
        flat = np.bincount(inv, np.abs(v).sum(1), len(key))
        size = np.sqrt((total**2).sum(0)) if self.cut else flat  # stair steps: the real area of the closed sides
        keep = size > 1e-6 * np.broadcast_to(self.small, g.n).ravel()[key // (len(g.names) + 2)] ** 2
        self.wall_cells = (key // (len(g.names) + 2))[keep]
        self.wall_id = (key % (len(g.names) + 2) - 1)[keep]
        self.wall_vec, self.wall_area = total[:, keep], size[keep]

    def _inlet_speeds(self: Solver) -> None:
        self.q_in, self.a_open = {}, {}
        kind = self.kind
        for i, o in enumerate(self.g.openings):
            if o.kind != "inlet":
                continue
            f = self.c.faces[o.name]
            mean = f.flow / o.area if f.flow else float(f.speed or 0)
            got = 0.0
            parts = []
            for a in range(3):
                sd = self.sides[a]
                ijk = np.unravel_index(sd.fixed, sd.open.shape)
                lo = tuple(np.maximum(v - (b == a), 0) for b, v in enumerate(ijk))
                hi = tuple(np.minimum(v, self.g.n[b] - 1) for b, v in enumerate(ijk))
                mine = (self.zone_c[lo] == i + 1) | (self.zone_c[hi] == i + 1)
                node = sd.fixed[mine]
                val = np.full(len(node), -o.normal[a])
                if f.profile == "developed":
                    q = tuple(2 * v[mine] + (b != a) for b, v in enumerate(ijk))
                    val = val * self._developed(o, q)
                k0, k1 = kind[lo][mine], kind[hi][mine]
                sign = np.where(k0 == INNER, -1.0, 0.0) + np.where(k1 == INNER, 1.0, 0.0)
                got += float((sign * val * (self.alpha[a] * self.area[a]).ravel()[node]).sum())
                parts.append((a, node, val))
            if got <= 0:
                raise MeshSizeError(
                    "the mesh is too coarse to resolve an inlet; ask for more cells", context={"face": o.name}
                )
            scale = mean * o.area / got
            for a, node, val in parts:
                self.u[a].ravel()[node] = val * scale
            self.q_in[o.name] = mean * o.area
        self.u_ref = self._reference_speed()

    def _developed(self: Solver, o: object, q: tuple) -> np.ndarray:
        """Shape of a fully developed profile from the distance to the border of the opening."""
        from scipy.spatial import cKDTree

        part = self.g.part
        x = np.stack([self.g.x[b][q[b]] for b in range(3)], 1)
        x = x - np.outer((x - o.point) @ o.normal, o.normal)  # type: ignore[attr-defined]
        pts = []
        for lp in part.loops(o.face):  # type: ignore[attr-defined]
            a, b = part.points[lp], part.points[np.roll(lp, -1)]
            pts += [a + s * (b - a) for s in np.linspace(0, 1, 24, endpoint=False)]
        d = cKDTree(np.concatenate(pts)).query(x)[0]
        r = max(float(d.max()), 1e-300)
        s = np.clip(d / r, 0, 1)
        return 2 * s - s * s if self.turb == "none" else s ** (1 / 7)

    def _reference_speed(self: Solver) -> float:
        c, g = self.c, self.g
        v = [q / o.area for o in g.openings if (q := self.q_in.get(o.name))]
        v += [float(np.linalg.norm(f.velocity)) for f in c.faces.values() if f.velocity]
        ps = [f.pressure for f in c.faces.values() if f.type == "outlet"]
        if len(ps) > 1 and max(ps) > min(ps):
            v.append(math.sqrt(2 * (max(ps) - min(ps)) / c.density) * 0.5)
        if c.heat and any(c.gravity):
            t = [f.temperature for f in c.faces.values() if f.temperature is not None] + [c.start_temperature]
            size = float((g.part.high - g.part.low).max())
            dt = max(max(t) - min(t), 1.0)
            v.append(0.3 * math.sqrt(float(np.linalg.norm(c.gravity)) * c.expansion * dt * size))
        return max([x for x in v if x > 0] or [1e-6])

    # ------------------------------------------------------------------------------------------------- transport
    def _face_value(self: Solver, q: np.ndarray, flow: np.ndarray, axis: int, plain: np.ndarray | None = None) -> np.ndarray:
        """Value carried through the middle between neighbours along `axis`, taken from the upstream side.

        plain marks points that always use the first-order value (cells next to a turbulent wall, where the wall
        layer is modelled and second-order transport lets small waves grow)."""
        lo, hi = q[_sl(axis, slice(None, -1))], q[_sl(axis, slice(1, None))]
        up = flow >= 0
        v = np.where(up, lo, hi)
        if self.second:
            d = hi - lo
            before = np.zeros_like(d)
            before[_sl(axis, slice(1, None))] = d[_sl(axis, slice(None, -1))]
            after = np.zeros_like(d)
            after[_sl(axis, slice(None, -1))] = d[_sl(axis, slice(1, None))]
            far = np.where(up, before, after)
            m = np.minimum(np.minimum(np.abs(far), np.abs(d)), 0.25 * np.abs(far + d))
            if plain is not None:
                m[plain[_sl(axis, slice(None, -1))] | plain[_sl(axis, slice(1, None))]] = 0
            v = v + np.where(far * d > 0, np.where(up, np.sign(d), -np.sign(d)) * m, 0.0)
        return v

    def convection(self: Solver, a: int) -> np.ndarray:
        """(u . grad) u for the speed along axis a, at its unknown points."""
        q = self.u[a]
        out = np.zeros_like(q)
        plain = self._wall_points(a) if self.second and self.turb != "none" else None
        for e in range(3):  # the carrying flow counts only the open part of the cell sides
            if e == a:
                w = q * self.alpha[a]
                flow = 0.5 * (w[_sl(a, slice(None, -1))] + w[_sl(a, slice(1, None))])
            else:
                w = (self.u[e] * self.alpha[e])[_sl(e, slice(1, -1))]
                flow = np.zeros([q.shape[b] - (b == e) for b in range(3)])
                flow[_sl(a, slice(1, -1))] = 0.5 * (w[_sl(a, slice(None, -1))] + w[_sl(a, slice(1, None))])
            v = self._face_value(q, flow, e, plain)
            lo, hi = _sl(e, slice(None, -1)), _sl(e, slice(1, None))
            step = self.gap[e] if e == a else self.w[e]
            out[lo] += flow * (v - q[lo]) / step[lo]
            out[hi] -= flow * (v - q[hi]) / step[hi]
        return out.ravel()[self.sides[a].free]

    def _cell_speed(self: Solver) -> np.ndarray:
        return np.stack(
            [0.5 * (self.u[a][_sl(a, slice(None, -1))] + self.u[a][_sl(a, slice(1, None))]) for a in range(3)]
        )

    def _strain(self: Solver) -> tuple[np.ndarray, np.ndarray]:
        """Size of the strain rate and of the rotation rate in every cell."""
        uc = self._cell_speed()
        wet = self.kind != DRY
        g = np.zeros((3, 3, *self.g.n))
        for a in range(3):
            for e in range(3):
                d = g[a, e]
                q = uc[a]
                lo, mid, hi = _sl(e, slice(None, -2)), _sl(e, slice(1, -1)), _sl(e, slice(2, None))
                wl, wh = wet[lo], wet[hi]
                left = np.where(wl, q[mid] - q[lo], 0)
                right = np.where(wh, q[hi] - q[mid], 0)
                d[mid] = (left + right) / np.maximum(wl.astype(int) + wh, 1) / self.w[e][mid]
        s2, o2 = np.zeros(self.g.n), np.zeros(self.g.n)
        for a in range(3):
            for e in range(3):
                s2 += 0.5 * (g[a, e] + g[e, a]) ** 2
                o2 += 0.5 * (g[a, e] - g[e, a]) ** 2
        return np.sqrt(s2), np.sqrt(o2)

    def _turbulence(self: Solver, dt: float) -> None:
        if self.turb == "none":
            return
        nu = self.c.nu
        s, om = self._strain()
        inner = self.kind == INNER
        speed = np.sqrt((self._cell_speed() ** 2).sum(0))
        d = np.maximum(self.dist, LEAST * self.small)
        yp = wall_units(speed, d, nu)
        if self.turb == "mixing":
            far = float(self.dist[inner].max())
            r = np.clip(1 - d / far, 0, 1)
            length = far * (0.14 - 0.08 * r**2 - 0.06 * r**4)  # Nikuradse's pipe profile
            damp = 1 - np.exp(-yp / 26.0)
            self.nut = np.where(inner, (length * damp) ** 2 * math.sqrt(2) * s, 0)
            self._spread_out(self.nut)
            return
        from eda.reuse_cfd.fv3d.sa import SA, nu_t, source_terms

        prod, dest = source_terms(self.nt, om, d, nu)
        n = self.nt
        wet = self.kind != DRY
        cb2 = np.zeros(self.g.n)
        for e in range(3):
            lo, mid, hi = _sl(e, slice(None, -2)), _sl(e, slice(1, -1)), _sl(e, slice(2, None))
            gr = np.where(wet[lo] & wet[hi], (n[hi] - n[lo]) / (2 * self.w[e][mid]), 0)
            cb2[mid] += gr * gr
        src = prod + SA["cb2"] / SA["sigma"] * cb2
        ut = yp * nu / d
        fix = inner & (self.dist < 1.05 * self.small) & self._braked()
        val = KAPPA * ut * d
        self.nt = np.maximum(self._transport(n, dt, (nu + n) / SA["sigma"], src, dest, fix, val), 0)
        self._spread_out(self.nt)
        self.nut = np.where(wet, nu_t(self.nt, nu), 0)

    def _braked(self: Solver) -> np.ndarray:
        if not hasattr(self, "_brake"):
            near = self.g.near[1::2, 1::2, 1::2]
            self._brake = (near >= 0) & ~self._is_slip(near)
        return self._brake

    def _spread_out(self: Solver, q: np.ndarray) -> None:
        """Cells behind an outlet take the value of the nearest cell in front of it."""
        if not hasattr(self, "_behind"):
            from scipy.spatial import cKDTree

            to = np.flatnonzero(self.kind.ravel() == OUT)
            fr = np.flatnonzero(self.kind.ravel() == INNER)
            mid = [self.g.centres(a) for a in range(3)]
            at = lambda k: np.stack([mid[a][v] for a, v in enumerate(np.unravel_index(k, self.g.n))], 1)  # noqa: E731
            self._behind = (to, fr[cKDTree(at(fr)).query(at(to))[1]] if len(to) else to)
        to, fr = self._behind
        q.ravel()[to] = q.ravel()[fr]

    def _transport(
        self: Solver,
        q: np.ndarray,
        dt: float,
        diff: np.ndarray,
        src: np.ndarray,
        sink: np.ndarray,
        fix: np.ndarray | None = None,
        val: np.ndarray | None = None,
        wall: tuple | None = None,
    ) -> np.ndarray:
        """One implicit step of a cell quantity: storage, transport by the flow, spreading, source and sink."""
        num, n = self.p_num, self.n_cells
        inner = self.kind == INNER
        fill = (self.fill * self.vol)[inner]
        diag = fill / dt + np.maximum(sink[inner], 0) * fill
        rhs = fill / dt * q[inner] + src[inner] * fill
        r, c, v = [], [], []
        for a in range(3):
            s = _sl(a, slice(1, -1))
            lo, hi = _sl(a, slice(None, -1)), _sl(a, slice(1, None))
            al = self.alpha[a][s] * self.area[a]
            flow = al * self.u[a][s]
            spread = al * _between(diff[lo], diff[hi]) / self.gap[a][s]
            i, j = num[lo], num[hi]
            use = (al > 0) & ((i >= 0) | (j >= 0))
            out = (self.kind[lo] == OUT) | (self.kind[hi] == OUT)
            spread = np.where(out, 0, spread)
            f, w, i, j = flow[use], spread[use], i[use], j[use]
            ql, qh = q[lo][use], q[hi][use]
            fp, fm = np.maximum(f, 0), np.minimum(f, 0)
            corr = 0.0
            if self.second:
                corr = f * (self._face_value(q, flow, a)[use] - np.where(f >= 0, ql, qh))
            li, hj = i >= 0, j >= 0
            np.add.at(diag, i[li], (w - fm)[li])
            np.add.at(diag, j[hj], (w + fp)[hj])
            both = li & hj
            r += [i[both], j[both]]
            c += [j[both], i[both]]
            v += [(fm - w)[both], (-fp - w)[both]]
            only = li & ~hj
            np.add.at(rhs, i[only], ((w - fm) * qh)[only])
            only = hj & ~li
            np.add.at(rhs, j[only], ((w + fp) * ql)[only])
            if self.second:
                np.add.at(rhs, i[li], -corr[li])
                np.add.at(rhs, j[hj], corr[hj])
        if wall is not None:
            row, coef, gain = wall
            np.add.at(diag, row, coef)
            np.add.at(rhs, row, gain)
        r_, c_, v_ = np.concatenate(r), np.concatenate(c), np.concatenate(v)
        if fix is not None:
            f = fix[inner]
            v_ = np.where(f[r_], 0, v_)
            diag, rhs = np.where(f, 1.0, diag), np.where(f, val[inner], rhs)  # type: ignore[index]
            scale = np.where(f, float(np.median(diag[~f])) if (~f).any() else 1.0, 1.0)
            diag, rhs = diag * scale, rhs * scale
        me = np.arange(n)
        m = sp.csr_matrix((np.r_[v_, diag], (np.r_[r_, me], np.r_[c_, me])), shape=(n, n))
        inv = 1 / diag
        m = sp.diags(inv) @ m
        x, _ = bicgstab(m, rhs * inv, q[inner], lambda y: y, 1e-7 * max(float(np.abs(rhs * inv).max()), 1e-30))
        new = q.copy()
        new[inner] = x
        return new

    def _heat(self: Solver, dt: float) -> None:
        c = self.c
        a = c.conductivity / (c.density * c.heat_capacity)
        zero = np.zeros(self.g.n)
        self.t = self._transport(self.t, dt, a + self.nut / PR_T, zero, zero, wall=self._heat_walls())
        self._spread_out(self.t)

    def _heat_walls(self: Solver) -> tuple:
        """Wall heat links in units of (m3/s) and (m3/s K): rows, conductance, gain."""
        c = self.c
        k = c.conductivity / (c.density * c.heat_capacity)
        f = self.wall_id
        temp = np.array(
            [math.nan if x is None or x.temperature is None else x.temperature for x in self.cond] + [math.nan]
        )
        flux = np.array([0.0 if x is None or x.heat_flux is None else x.heat_flux for x in self.cond] + [0.0])
        area = self.wall_area
        d = self._wall_gap()
        cond = k * area / d
        if self.turb != "none":
            sp_ = np.sqrt((self._cell_speed() ** 2).sum(0)).ravel()[self.wall_cells]
            cond = cond * wall_conductance(wall_units(sp_, d, c.nu), c.nu / k)
        hot = np.isfinite(temp[f])
        row = self.p_num.ravel()[self.wall_cells]
        coef = np.where(hot, cond, 0)
        gain = np.where(hot, cond * np.nan_to_num(temp[f]), flux[f] * area / (c.density * c.heat_capacity))
        ok = row >= 0
        self._hw = (coef[ok], np.nan_to_num(temp[f])[ok], (flux[f] * area)[ok], self.wall_cells[ok], f[ok])
        return row[ok], coef[ok], gain[ok]

    def _wall_gap(self: Solver) -> np.ndarray:
        """Distance from the middle of the fluid in a wall cell to the wall."""
        if not self.cut:
            return 0.5 * np.broadcast_to(self.small, self.g.n).ravel()[self.wall_cells]
        w = self.wall_cells
        phi = self.g.centre_phi().ravel()[w]
        small = np.broadcast_to(self.small, self.g.n).ravel()[w]
        slab = 0.5 * (self.fill * self.vol).ravel()[w] / np.maximum(self.wall_area, 1e-300)
        return np.maximum(np.where(phi > 0.35 * small, phi, slab), LEAST * small)

    # --------------------------------------------------------------------------------------------------- stepping
    def _speed_step(self: Solver, a: int, lead: float, rhs_time: np.ndarray, conv: np.ndarray, tol: float) -> None:
        sd, c = self.sides[a], self.c
        n = len(sd.free)
        nu = c.nu
        q = self.u[a].ravel()
        if self.turb == "none":
            link, ext = nu * sd.link, nu * sd.ext_link
            wall = nu * sd.wall_link
        else:
            nn = np.zeros(sd.open.shape)
            nn[_sl(a, slice(1, -1))] = 0.5 * (self.nut[_sl(a, slice(None, -1))] + self.nut[_sl(a, slice(1, None))])
            nf = nn.ravel()[sd.free]
            link = _between(nu + nf[sd.row], nu + nf[sd.col]) * sd.link
            size = self._node_speed(a)
            dn, near = self._node_distance(a)
            step = np.abs(dn[sd.row] - dn[sd.col])  # only links that cross the layer, not those along the wall
            use = (near[sd.row] | near[sd.col]) & (step > 0.35 * np.maximum(dn[sd.row], dn[sd.col]))
            i, j = sd.row[use], sd.col[use]
            ut = 0.5 * (wall_units(size, dn, nu) / dn)  # friction speed over viscosity, from the law of the wall
            ut = ut[i] + ut[j]
            link[use] = nu * layer_viscosity(dn[i] * ut, dn[j] * ut) * sd.link[use]
            ext = (nu + nf[sd.ext_row]) * sd.ext_link
            speed = size[sd.wall_row]
            wall = np.where(sd.tangential | self.cut, wall_viscosity(speed, sd.wall_dist, nu), nu) * sd.wall_link
        self._wall_nu = getattr(self, "_wall_nu", {})
        self._wall_nu[a] = wall
        diag = lead * sd.room
        diag = diag + np.bincount(sd.row, link, n) + np.bincount(sd.ext_row, ext, n) + np.bincount(sd.wall_row, wall, n)
        m = sp.csr_matrix((np.r_[-link, diag][sd.order], sd.idx, sd.ptr), shape=(n, n))
        push = rhs_time - conv
        rhs = np.bincount(sd.ext_row, ext * q[sd.ext_node], n) + np.bincount(sd.wall_row, wall * sd.wall_speed, n)
        gp = np.zeros(sd.open.shape)
        gp[_sl(a, slice(1, -1))] = (self.p[_sl(a, slice(1, None))] - self.p[_sl(a, slice(None, -1))]) / self.gap[a][
            _sl(a, slice(1, -1))
        ]
        push -= gp.ravel()[sd.free] / c.density
        if self.t is not None and c.gravity[a]:
            tf = np.zeros(sd.open.shape)
            tf[_sl(a, slice(1, -1))] = 0.5 * (self.t[_sl(a, slice(None, -1))] + self.t[_sl(a, slice(1, None))])
            push -= c.gravity[a] * c.expansion * (tf.ravel()[sd.free] - c.start_temperature)
        rhs = rhs + push * sd.room
        x, _ = cg(m, rhs, q[sd.free], Diagonal(m), tol * lead * float(np.sqrt((sd.room**2).mean())))
        q[sd.free] = x

    def _node_speed(self: Solver, a: int) -> np.ndarray:
        """Size of the speed at the unknown points of axis a."""
        uc = self._cell_speed()
        sd = self.sides[a]
        total = self.u[a].ravel()[sd.free] ** 2
        for b in range(3):
            if b != a:
                n = np.zeros(sd.open.shape)
                n[_sl(a, slice(1, -1))] = 0.5 * (uc[b][_sl(a, slice(None, -1))] + uc[b][_sl(a, slice(1, None))])
                total += n.ravel()[sd.free] ** 2
        return np.sqrt(total)

    def _node_distance(self: Solver, a: int) -> tuple[np.ndarray, np.ndarray]:
        """Wall distance of the unknown points of axis a, and whether they lie in the first cells next to a wall."""
        keep = self.__dict__.setdefault("_nodes", {})
        if a not in keep:
            sd, g = self.sides[a], self.g
            sel = tuple(slice(0, None, 2) if b == a else slice(1, None, 2) for b in range(3))
            phi, near = g.phi[sel].ravel()[sd.free], g.near[sel].ravel()[sd.free]
            d = np.zeros(sd.open.shape)
            d[_sl(a, slice(1, -1))] = 0.5 * (self.dist[_sl(a, slice(None, -1))] + self.dist[_sl(a, slice(1, None))])
            small = np.zeros(sd.open.shape)
            small[_sl(a, slice(1, -1))] = np.broadcast_to(self.small, g.n)[_sl(a, slice(1, None))]
            small = small.ravel()[sd.free]
            wall = (near >= 0) & ~self._is_slip(near)
            dist = np.maximum(np.where(wall, phi, d.ravel()[sd.free]), LEAST * small)
            keep[a] = (dist, wall & (dist < 1.05 * small))
        return keep[a]

    def _wall_points(self: Solver, a: int) -> np.ndarray:
        """Speed points of axis a in the first cells next to a wall with friction."""
        keep = self.__dict__.setdefault("_first", {})
        if a not in keep:
            m = np.zeros(self.sides[a].open.size, bool)
            m[self.sides[a].free] = self._node_distance(a)[1]
            keep[a] = m.reshape(self.sides[a].open.shape)
        return keep[a]

    def _outflow(self: Solver) -> np.ndarray:
        """Volume that leaves every inner cell per second."""
        d = np.zeros(self.g.n)
        for a in range(3):
            q = self.alpha[a] * self.u[a] * self.area[a]
            d += q[_sl(a, slice(1, None))] - q[_sl(a, slice(None, -1))]
        return d[self.kind == INNER]

    def _correct(self: Solver, scale: float) -> int:
        """Make the flow free of sources: solve for the pressure change and correct the speeds. scale = dt / lead."""
        b = -self._outflow() * self.c.density / scale
        if self.closed_space:
            b -= b.mean()
        flow = max(self.u_ref * float(self.small.min()) ** 2 * 1e-5, 1e-30) * self.c.density / scale
        x, k = cg(self.L, b, np.zeros_like(b), self.mg, flow)
        dp = np.zeros(self.g.n)
        inner = self.kind == INNER
        dp[inner] = x
        for a in range(3):
            sd = self.sides[a]
            g = np.zeros(sd.open.shape)
            g[_sl(a, slice(1, -1))] = (dp[_sl(a, slice(1, None))] - dp[_sl(a, slice(None, -1))]) / self.gap[a][
                _sl(a, slice(1, -1))
            ]
            q = self.u[a].ravel()
            q[sd.free] -= scale / self.c.density * g.ravel()[sd.free]
            q[sd.copy_to] = q[sd.copy_from]
        self.p[inner] += x
        return k

    def _limit_dt(self: Solver) -> float:
        uc = self._cell_speed()
        rate = float(sum(np.abs(uc[a]) / self.w[a] for a in range(3)).max())
        c = self.c
        dt = c.courant / max(rate, 0.2 * self.u_ref / float(self.small.min()))
        if c.heat and any(c.gravity):
            t = self.t[self.kind == INNER]
            span = max(
                float(np.ptp(t)),
                1e-3,
                *(abs(f.temperature - c.start_temperature) for f in c.faces.values() if f.temperature is not None),
            )
            dt = min(
                dt, 0.7 * math.sqrt(float(self.small.min()) / (np.linalg.norm(c.gravity) * c.expansion * span + 1e-30))
            )
        return dt

    def run(self: Solver) -> Result:
        c = self.c
        t0 = time.perf_counter()
        size = float(abs(self.g.part.signed_volume()) ** (1 / 3))
        for a in range(3):  # the outlet copies start at rest, then a first correction gives the potential flow
            self.u[a].ravel()[self.sides[a].free] = 0.0
        self._correct(1.0)
        inner = self.kind == INNER
        self.p[inner] = 0.0
        dt = 0.3 * self._limit_dt()
        old_u = old_n = None
        old_dt = dt
        now, step, res = 0.0, 0, math.inf
        history, frames = [], []
        end = c.end_time if not c.steady else math.inf
        gap = (end / c.frames) if not c.steady else math.inf
        next_frame = gap
        settled, calm = 0, False
        while step < c.max_steps and now < end * (1 - 1e-9):
            want = self._limit_dt()
            if want < dt or want > 1.15 * dt:
                dt = min(0.95 * want, 1.2 * dt)
            use = min(dt, end - now, next_frame - now if next_frame > now else dt)
            conv = [self.convection(a) for a in range(3)]
            free = [self.u[a].ravel()[self.sides[a].free].copy() for a in range(3)]
            if old_u is None:
                lead, b1, b2, e1, e2 = 1.0, 1.0, 0.0, 1.0, 0.0
            else:
                w = use / old_dt
                lead, b1, b2 = (1 + 2 * w) / (1 + w), 1 + w, w * w / (1 + w)
                e1, e2 = 1 + w, w
            self._turbulence(use)
            for a in range(3):
                past = b1 * free[a] - (b2 * old_u[a] if b2 else 0)
                n = e1 * conv[a] - (e2 * old_n[a] if e2 else 0)
                self._speed_step(a, lead / use, past / use, n, 1e-6 * self.u_ref)
            its = self._correct(use / lead)
            warm = 0.0
            if self.t is not None:
                before = self.t[inner]
                self._heat(use)
                span = max(float(np.ptp(self.t[self.kind != DRY])), 1e-9)
                warm = float(np.sqrt(((self.t[inner] - before) ** 2).mean())) / span / use * size / self.u_ref
            now += use
            step += 1
            change = math.sqrt(
                sum(float(((self.u[a].ravel()[self.sides[a].free] - free[a]) ** 2).mean()) for a in range(3)) / 3
            )
            fast = max(self.u_ref, float(max(np.abs(self.u[a]).max() for a in range(3))))
            res = max(change / use * size / (self.u_ref * fast), 4 * warm)
            if not math.isfinite(res) or change > 1e4 * self.u_ref:
                raise DivergedError(
                    "the solution became infinite; use more cells or a smaller time step", context={"step": step}
                )
            old_u, old_n, old_dt = free, conv, use
            if step % 5 == 0 or now >= end or step == 1:
                info = {"step": step, "time": now, "change": res, "dt": use, "pressure_steps": its, **self.monitor()}
                history.append(info)
                if self.progress:
                    self.progress(step, info)
            if now >= next_frame * (1 - 1e-9):
                frames.append((now, *self.fields()))
                next_frame += gap
            settled = settled + 1 if res < c.tolerance else 0
            if (
                c.steady
                and step > 40
                and (
                    settled >= 10
                    or (
                        step % 10 == 0
                        and res < 100 * c.tolerance
                        and self._numbers_rest(history, 0.6 * size / self.u_ref, 2 * c.tolerance)
                    )
                )
            ):
                calm = True
                break
        rep = self.report(history)
        rep.update(
            steps=step,
            time=now,
            change=res,
            converged=calm or not c.steady,
            seconds=time.perf_counter() - t0,
            cells=self.n_cells,
        )
        log.info("flow3d: %d cells, %d steps, change %.2e, %.1f s", self.n_cells, step, res, rep["seconds"])
        sp_, p, t = self.fields()
        return Result(sp_, p, t, self.nut if self.turb != "none" else None, rep, history, frames, self.g, self)

    # ---------------------------------------------------------------------------------------------------- results
    def fields(self: Solver) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
        """Speed, pressure and temperature in the cells; dry cells hold zero speed."""
        u = self._cell_speed()
        dry = self.kind == DRY
        u[:, dry] = 0
        p = np.where(dry, np.nan, self.p)
        return (
            u.astype(np.float32),
            p.astype(np.float32),
            None if self.t is None else np.where(dry, np.nan, self.t).astype(np.float32),
        )

    def _opening_flows(self: Solver) -> dict:
        """Flow, mean pressure and mixed temperature on each inlet and outlet (flow into the region is positive)."""
        out = {}
        k = self.kind
        for i, o in enumerate(self.g.openings):
            z = (self.zone_c == i + 1) & (k != DRY)
            flow = press = heat = areas = 0.0
            for a in range(3):
                s = _sl(a, slice(1, -1))
                lo, hi = _sl(a, slice(None, -1)), _sl(a, slice(1, None))
                q = self.alpha[a][s] * self.u[a][s] * self.area[a]
                al = self.alpha[a][s] * self.area[a] * abs(o.normal[a])
                m1, m2 = z[lo] & (k[hi] == INNER), z[hi] & (k[lo] == INNER)
                flow += float(q[m1].sum() - q[m2].sum())
                for m, side, back, sg in ((m1, hi, lo, 1.0), (m2, lo, hi, -1.0)):
                    if o.kind == "outlet":
                        at = 0.5 * (self.p[side] + self.p[back])
                    else:  # carry the pressure over the half cell to the opening
                        deep = np.roll(self.p, -int(sg), axis=a)[side]
                        wet = np.roll(k == INNER, -int(sg), axis=a)[side]
                        at = self.p[side] + np.where(wet, 0.5 * (self.p[side] - deep), 0)
                    press += float((at * al)[m].sum())
                    areas += float(al[m].sum())
                    if self.t is not None:
                        heat += float((sg * q * self._face_value(self.t, q, a))[m].sum())
            row = {"flow": flow, "pressure": press / max(areas, 1e-300)}
            if self.t is not None:
                row["temperature"] = heat / flow if abs(flow) > 1e-300 else math.nan
                row["heat"] = heat * self.c.density * self.c.heat_capacity
            out[o.name] = row
        return out

    def forces(self: Solver) -> dict:
        """Force of the fluid on every wall face, in N: pressure part and friction part."""
        n = len(self.g.names)
        fp, fv = np.zeros((n, 3)), np.zeros((n, 3))
        w = self.wall_cells
        p = self.p.ravel()[w]
        ok = self.wall_id >= 0
        for a in range(3):
            fp[:, a] = np.bincount(self.wall_id[ok], (p * self.wall_vec[a])[ok], n)
            sd = self.sides[a]
            nuw = getattr(self, "_wall_nu", {}).get(a)
            if nuw is None:
                continue
            du = self.u[a].ravel()[sd.free][sd.wall_row] - sd.wall_speed
            f = self.c.density * nuw * du
            good = sd.wall_face >= 0
            fv[:, a] = np.bincount(sd.wall_face[good], f[good], n)
        return {"pressure": fp, "friction": fv}

    def monitor(self: Solver) -> dict:
        fl = self._opening_flows()
        out = {f"{k}: {q}": v for k, r in fl.items() for q, v in r.items()}
        inner = self.kind == INNER
        out["top speed"] = float(np.sqrt((self._cell_speed() ** 2).sum(0))[inner].max())
        body = [i for i, c in enumerate(self.cond) if c is None or c.type in ("wall", "moving")]
        f = self.forces()
        tot = (f["pressure"] + f["friction"])[body].sum(0)
        out["wall force x"], out["wall force y"], out["wall force z"] = (float(v) for v in tot)
        if self.t is not None:
            out["mean temperature"] = float(
                (self.t * self.fill * self.vol)[inner].sum() / (self.fill * self.vol)[inner].sum()
            )
            out["top temperature"] = float(self.t[inner].max())
        return out

    def wall_values(self: Solver) -> dict:
        """Pressure, friction stress and temperature in the wall cells (for colours on the surface)."""
        w = self.wall_cells
        uc = self._cell_speed().reshape(3, -1)[:, w]
        nrm = self.wall_vec / np.maximum(np.linalg.norm(self.wall_vec, axis=0), 1e-300)
        ut = uc - nrm * (uc * nrm).sum(0)
        speed = np.sqrt((ut**2).sum(0))
        d = self._wall_gap()
        nu = self.c.nu if self.turb == "none" else wall_viscosity(speed, d, self.c.nu)
        out = {"cell": w, "friction": self.c.density * nu * speed / d, "pressure": self.p.ravel()[w]}
        if self.turb != "none":
            out["wall_units"] = wall_units(speed, d, self.c.nu)
        return out

    @staticmethod
    def _numbers_rest(history: list, span: float, part: float) -> bool:
        """True when pressures, wall force, top speed and temperatures stayed within `part` during the time `span`."""
        now = history[-1]["time"]
        rows = [h for h in history if h["time"] >= now - span]
        if len(rows) < 8 or history[0]["time"] > now - span:
            return False
        for k in history[-1]:
            if k.endswith((": pressure", "force x", "force y", "force z", ": temperature")) or k.startswith(
                ("top", "mean")
            ):
                v = np.array([h[k] for h in rows])
                scale = max(
                    abs(h[q])
                    for h in rows[-1:]
                    for q in h
                    if q.split(" ")[-2:] == k.split(" ")[-2:]
                    or q == k
                    or (k.startswith("wall force") and q.startswith("wall force"))
                    or (k.endswith(": pressure") and q.endswith(": pressure"))
                )
                if "temperature" in k:  # openings are compared with the warming of the fluid, not with the hottest wall
                    end = ": temperature" if k.endswith(": temperature") else "temperature"
                    t = [h[q] for h in rows for q in h if q.endswith(end)]
                    scale = max(max(t) - min(t), 1e-9)
                if np.ptp(v) > part * max(scale, 1e-300):
                    return False
        return True

    def report(self: Solver, history: list) -> dict:
        c, fl = self.c, self._opening_flows()
        f = self.forces()
        qi = sum(r["flow"] for r in fl.values() if r["flow"] > 0)
        net = sum(r["flow"] for r in fl.values())
        rep: dict = {
            "openings": fl,
            "volume_balance": abs(net) / qi if qi > 0 else 0.0,
            "top_speed": history[-1]["top speed"] if history else 0.0,
            "reference_speed": self.u_ref,
            "faces": {
                n: {"pressure_force": f["pressure"][i].tolist(), "friction_force": f["friction"][i].tolist()}
                for i, n in enumerate(self.g.names)
                if self.cond[i] is None or self.cond[i].type in ("wall", "moving")
            },
        }
        ins = [r["pressure"] for k, r in fl.items() if c.faces[k].type == "inlet"]
        outs = [r["pressure"] for k, r in fl.items() if c.faces[k].type == "outlet"]
        if ins and outs:
            rep["pressure_drop"] = float(np.mean(ins) - np.mean(outs))
        wv = self.wall_values()
        rep["largest_friction"] = float(np.percentile(wv["friction"], 99.5)) if len(wv["friction"]) else 0.0
        if "wall_units" in wv and len(wv["wall_units"]):
            rep["wall_units"] = [float(np.percentile(wv["wall_units"], p)) for p in (5, 50, 95)]
        if self.t is not None and hasattr(self, "_hw"):
            coef, tw, given, cells, face = self._hw
            q = coef * (tw - self.t.ravel()[cells]) * c.density * c.heat_capacity + given
            tot = np.bincount(face[face >= 0], q[face >= 0], len(self.g.names))
            rep["wall_heat"] = {n: float(tot[i]) for i, n in enumerate(self.g.names) if abs(tot[i]) > 0}
            moved = sum(r["heat"] for r in fl.values())
            big = max(sum(abs(v) for v in rep["wall_heat"].values()), 1e-30)
            rep["heat_balance"] = abs(moved + sum(rep["wall_heat"].values())) / big if rep["wall_heat"] else 0.0
        return rep


@_phase_dataclass(frozen=True)
class _SideGeometryState:
    """Explicit data contract for a numerical execution phase."""
    g: _EDAAny
    shape: tuple[int, ...]
    opened: np.ndarray
    fixed: np.ndarray
    copy: np.ndarray
    num: np.ndarray
    fr: np.ndarray
    phi: np.ndarray
    near: np.ndarray
    op: np.ndarray
    cp: np.ndarray
    stride: tuple[int, int, int]
    me: np.ndarray
    slip: np.ndarray
    ijk: tuple[np.ndarray, ...]
    flat: list[np.ndarray]
    gaps: list[np.ndarray]
    size: list[np.ndarray]
    room: np.ndarray


@_phase_dataclass(frozen=True)
class _SideSparseTerms:
    """Explicit data contract for a numerical execution phase."""
    rows: list[np.ndarray]
    cols: list[np.ndarray]
    links: list[np.ndarray]
    er: list[np.ndarray]
    en: list[np.ndarray]
    el: list[np.ndarray]
    wr: list[np.ndarray]
    wl: list[np.ndarray]
    wd: list[np.ndarray]
    wf: list[np.ndarray]
    wt: list[np.ndarray]


def _assemble_side_stencil(self: Solver, a: int, geometry: _SideGeometryState, terms: _SideSparseTerms) -> Side:
    g, shape, opened, fixed, copy, num, fr, phi, near, op, cp, stride, me, slip, ijk, flat, gaps, size, room = geometry.g, geometry.shape, geometry.opened, geometry.fixed, geometry.copy, geometry.num, geometry.fr, geometry.phi, geometry.near, geometry.op, geometry.cp, geometry.stride, geometry.me, geometry.slip, geometry.ijk, geometry.flat, geometry.gaps, geometry.size, geometry.room
    rows, cols, links, er, en, el, wr, wl, wd, wf, wt = terms.rows, terms.cols, terms.links, terms.er, terms.en, terms.el, terms.wr, terms.wl, terms.wd, terms.wf, terms.wt
    for e in range(3):
        across = room / size[e]
        for s in (-1, 1):
            if e == a:
                dist = flat[a][ijk[a] - (s < 0)]
                stop = dist
            else:
                dist = gaps[e][ijk[e] + (s > 0)]
                stop = 0.5 * flat[e][ijk[e]]
            nb = fr + s * stride[e]
            o = op[nb]
            inner = num[nb] >= 0
            rows.append(me[inner])
            cols.append(num[nb][inner])
            links.append((across / dist)[inner])
            pre = o & ~inner & ~cp[nb]
            er.append(me[pre])
            en.append(nb[pre])
            el.append((across / dist)[pre])
            w = ~o
            if self.cut:
                pc, pn = phi[fr[w]], np.minimum(phi[nb[w]], 0)
                d = np.clip(pc / np.maximum(pc - pn, 1e-300), LEAST, 1.0) * dist[w]
            else:
                d = stop[w]
            keep = ~(slip[nb[w]] & (e != a))  # a wall without friction does not brake the speed along it
            wr.append(me[w][keep])
            wl.append((across[w] / d)[keep])
            straight = np.clip(phi[fr[w]], LEAST * dist[w], None) if self.cut else d
            wd.append(np.minimum(straight, d)[keep])
            wf.append(near[nb[w]][keep])
            wt.append(np.full(int(keep.sum()), e != a))
    cat = np.concatenate
    wface = cat(wf).astype(int)
    speed = np.array(
        [c.velocity[a] if c is not None and c.type == "moving" and c.velocity else 0.0 for c in self.cond] + [0.0]
    )
    ct = np.flatnonzero(copy)
    cf = ct
    if len(ct):
        from scipy.spatial import cKDTree

        at = [g.x[b][0 if b == a else 1 :: 2] for b in range(3)]
        where = lambda k: np.stack([at[b][v] for b, v in enumerate(np.unravel_index(k, shape))], 1)  # noqa: E731
        cf = fr[cKDTree(where(fr)).query(where(ct))[1]]
    sd = Side(
        a,
        opened,
        fr,
        ct,
        cf,
        np.flatnonzero(fixed),
        cat(rows),
        cat(cols),
        cat(links),
        cat(er),
        cat(en),
        cat(el),
        cat(wr),
        cat(wl),
        cat(wd),
        wface,
        speed[wface],
        cat(wt),
        room,
    )
    n = len(fr)
    r, c = np.r_[sd.row, me], np.r_[sd.col, me]
    sd.order = np.lexsort((c, r))
    sd.ptr = np.r_[0, np.cumsum(np.bincount(r, minlength=n))]
    sd.idx = c[sd.order]
    # value kept at closed points: speed of a moving wall, else zero
    base = np.zeros(num.size)
    moving = speed[near] * ~op
    base[:] = moving
    self.__dict__.setdefault("closed", {})[a] = base.reshape(shape)
    return sd


