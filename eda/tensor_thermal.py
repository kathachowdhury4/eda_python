"""3-D P1 tensor conduction with nonlinear radiative boundaries.

Cellwise symmetric positive definite conductivity (W/m/K), constant source
(W/m3), Dirichlet nodal temperature (K), and lumped surface radiation. A
residual-controlled Newton line search enforces positive temperatures. No
view-factor/shadowing model: each radiating face sees a fixed environment.
"""
from typing import Any as _EDAAny
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from scipy.sparse.csgraph import connected_components

from .errors import NumericalError
from .geometry import geo, mesh
from .mesh_solver import assemble, coeffs, tetra_data
from .observability import instrument
from .spec import require, result

STEFAN_BOLTZMANN = 5.670374419e-8


@instrument("tensor_thermal")
def tensor_thermal(vertices: '_EDAAny', tetrahedra: '_EDAAny', conductivity_tensor: '_EDAAny', source: '_EDAAny', dirichlet: '_EDAAny',
                   radiation: '_EDAAny'=None, tolerance: 'float | int'=1e-9, max_iterations: 'int'=50) -> '_EDAAny':
    """Solve -div(K grad T)=q; radiation uses vertex-lumped face quadrature."""
    require(type(max_iterations) is int and 1 <= max_iterations <= 100,
            "Newton iteration budget")
    require(type(tolerance) in (int, float) and 1e-12 <= tolerance <= 1e-4,
            "Newton tolerance")
    v, t, volume, grad, boundary = tetra_data(vertices, tetrahedra)
    count = len(t)
    k = np.asarray(conductivity_tensor, dtype=float)
    if k.shape == (3, 3):
        k = np.broadcast_to(k, (count, 3, 3))
    require(k.shape == (count, 3, 3) and np.isfinite(k).all(), "Tensor shape")
    require(np.allclose(k, k.transpose(0, 2, 1), rtol=1e-12, atol=0),
            "Conductivity must be symmetric")
    eig = np.linalg.eigvalsh(k)
    require(np.all(eig[:, 0] > 0) and np.all(eig[:, -1] / eig[:, 0] <= 1e8),
            "Positive definite, bounded conductivity required")
    q = coeffs(source, count, False)
    matrix = assemble(t, np.einsum('tia,tab,tjb->tij', grad, k, grad)
                      * volume[:, None, None], len(v))
    load = np.zeros(len(v))
    np.add.at(load, t.ravel(), np.repeat(q * volume / 4, 4))
    fixed = {}
    for node, value in dirichlet:
        require(type(node) is int and 0 <= node < len(v) and node not in fixed
                and type(value) in (int, float) and 0 < value <= 5000,
                "Unique positive Kelvin Dirichlet condition")
        fixed[node] = float(value)
    require(bool(fixed), "Dirichlet anchor required")
    fixed_nodes = np.array(sorted(fixed), dtype=int)
    free = np.setdiff1d(np.arange(len(v)), fixed_nodes)
    require(len(free) > 0, "No free degrees of freedom")
    n_components, labels = connected_components(matrix, directed=False)
    require(set(labels[fixed_nodes]) == set(range(n_components)),
            "Unanchored connected mesh component")
    radiative = np.zeros(len(v))
    environment = np.zeros(len(v))
    used = set()
    for row in radiation or []:
        require(isinstance(row, dict) and set(row) == {'face', 'emissivity', 'ambient'},
                "Radiation boundary schema")
        face = tuple(sorted(row['face']))
        e, a = row['emissivity'], row['ambient']
        require(face in boundary and face not in used and type(e) in (int, float)
                and 0 <= e <= 1 and type(a) in (int, float) and 0 < a <= 5000,
                "Invalid radiation face or material")
        used.add(face)
        xyz = v[list(face)]
        area = np.linalg.norm(np.cross(xyz[1] - xyz[0], xyz[2] - xyz[0])) / 2
        weight = STEFAN_BOLTZMANN * e * area / 3
        radiative[list(face)] += weight
        environment[list(face)] += weight * a**4
    return _solve_radiation_and_report(v, t, volume, grad, count, k, q, matrix, load, fixed, fixed_nodes, free, radiative, environment, max_iterations, tolerance)


def radiating_slab(n: 'int'=4) -> '_EDAAny':
    """Bounded example: hot lower face, radiating upper face, insulated sides."""
    require(type(n) is int and 2 <= n <= 10, "Slab mesh resolution")
    width, thickness = .02, .004
    v, t, *_ = mesh(width, width, [{'name': 'die', 'thickness': thickness,
                                   'conductivity': 1.5}], n, n, n)
    top = [face for face in geo(v, t)['surface_triangles']
           if np.all(v[list(face), 2] == thickness)]
    bc = [[int(i), 600.] for i in np.flatnonzero(v[:, 2] == 0)]
    faces = [dict(face=list(face), emissivity=.85, ambient=300.) for face in top]
    return tensor_thermal(v, t, [[5., 1., 0.], [1., 4., 0.], [0., 0., 1.5]],
                          0., bc, faces)


def _solve_radiation_and_report(v: '_EDAAny', t: '_EDAAny', volume: '_EDAAny', grad: '_EDAAny', count: '_EDAAny', k: '_EDAAny', q: '_EDAAny', matrix: '_EDAAny', load: '_EDAAny', fixed: '_EDAAny', fixed_nodes: '_EDAAny', free: '_EDAAny', radiative: '_EDAAny', environment: '_EDAAny', max_iterations: '_EDAAny', tolerance: '_EDAAny') -> 'dict[str, _EDAAny]':
    temperature = np.full(len(v), np.mean(list(fixed.values())))
    temperature[fixed_nodes] = [fixed[i] for i in fixed_nodes]

    def residual(temp: '_EDAAny') -> '_EDAAny':
        return matrix @ temp + radiative * temp**4 - environment - load

    history = []
    scale = max(np.linalg.norm(load, np.inf), np.linalg.norm(environment, np.inf),
                np.linalg.norm(matrix @ temperature, np.inf), 1e-12)
    # Include the size of constrained forcing, avoiding an overly weak scale
    # due to cancellation of a constant initial state.
    scale = max(scale, np.linalg.norm(matrix[free][:, fixed_nodes]
                                      @ temperature[fixed_nodes], np.inf))
    for iteration in range(max_iterations + 1):
        r = residual(temperature)
        norm = float(np.linalg.norm(r[free], np.inf))
        history.append(norm)
        if norm <= tolerance * scale:
            break
        if iteration == max_iterations:
            raise NumericalError("Radiative Newton iteration limit")
        jac = matrix[free][:, free] + diags(4 * radiative[free] * temperature[free]**3)
        delta = spsolve(jac.tocsc(), -r[free])
        if not np.isfinite(delta).all():
            raise NumericalError("Nonfinite Newton step")
        for power in range(25):
            candidate = temperature.copy()
            candidate[free] += (0.5**power) * delta
            if (np.all((candidate > 0) & (candidate <= 5000)) and
                    np.linalg.norm(residual(candidate)[free], np.inf) < norm):
                temperature = candidate
                break
        else:
            raise NumericalError("No acceptable Newton line-search step")
    outward = float(np.sum(radiative * temperature**4 - environment))
    generated = float(load.sum())
    reaction = float(residual(temperature)[fixed_nodes].sum())
    imbalance = abs(outward - generated - reaction)
    balance_scale = max(abs(outward), abs(generated), abs(reaction), 1e-12)
    if imbalance > 1e-7 * balance_scale + 1e-10:
        raise NumericalError("Thermal energy balance failed")
    gradient = np.einsum('tia,ti->ta', grad, temperature[t])
    flux = -np.einsum('tab,tb->ta', k, gradient)
    return result(dict(nodes=len(v), cells=count, minimum_k=temperature.min(),
                       maximum_k=temperature.max(), outward_radiation_w=outward,
                       source_w=generated, dirichlet_reaction_w=reaction,
                       energy_imbalance_w=imbalance, newton_iterations=iteration,
                       free_residual_w=history[-1]),
                  geometry=geo(v, t), field=dict(name="Temperature", unit="K",
                      nodal_values=temperature, cell_heat_flux_w_m2=flux),
                  residual_history=history,
                  scope="3D tensor P1 conduction with fixed-environment surface radiation; not package signoff")


