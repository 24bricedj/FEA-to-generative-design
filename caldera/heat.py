"""
Heat in a solid part: the steady temperature field, and the load and the stress that it causes.

This is phase3-thermal/ in 3D, in its notation. A linear tet takes the place of the triangle, a volume that of the area.

1. The temperatures (H1)

    K T = F         k_e = B^T B k V         B = [grad N_1 ... grad N_4], 3x4         (Phase 3: B^T B k A, 2x3)

Known temperatures move to the right side, F_i -= K_ij T_j, as derived there. New are surfaces that heat flows through. A flux q
is a load, shared out like a force. Convection brings in h (T_inf - T) per area: its T_inf is a load too, but its T is unknown,
so that part moves to the left side and makes K stiffer. A surface with none of these is insulated, without any code.

2. The thermal load and the thermal stress (H2)

    K_el u = F_ext + F_th       f_th = B^T D eps_th V       eps_th = alpha dT [1, 1, 1, 0, 0, 0]
    sigma = D (B u - eps_th)    dT = mean of the 4 corner temperatures - T_ref

Here B is the 6x12 strain matrix of the elastic tet. A warm tet wants to grow the same in all directions. What it cannot grow,
because its neighbours or a support hold it back, is stress.

Units: mm, mW and degrees C. One W/(m K) is one mW/(mm K), so a conductivity keeps the number of its data sheet.
"""
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp

from .element import all_gradients, element_dofs, element_stress, iso_D_3d, mises, signed_volumes, tet_B, tet_gradients
from .loads import nodal_areas, triangle_areas
from .problem import ProblemError
from .solver import Factorization, SolveError

BALANCE = 1e-8              # heat in and heat out may differ by this share of the heat that comes in


# ------------------------------------------------------------------------ the conductivity matrix
def element_conductivity_tet(coords, k):
    """4x4 conductivity matrix of one tet, k_e = B^T B k V. Kept as the readable reference; conductivity_matrices does the
    same thing for all elements at once."""
    V, B = tet_gradients(coords)
    return B.T @ B*k*V


def conductivity_matrices(nodes, tets, k):
    """element_conductivity_tet for every element, (ne, 4, 4)."""
    V, B = all_gradients(nodes, tets)
    return np.matmul(B.transpose(0, 2, 1), B)*(k*V)[:, None, None]


def _assemble(cells, matrices, n):
    """Add the small matrix of every cell into one (n, n) matrix. One unknown per node, so its rows are the node numbers."""
    c = cells.shape[1]
    rows, columns = np.repeat(cells, c, axis=1), np.tile(cells, (1, c))
    return sp.csr_matrix((matrices.ravel(), (rows.ravel(), columns.ravel())), shape=(n, n))


def assemble_conductivity(nodes, tets, k):
    """The conductivity matrix K of the whole mesh."""
    return _assemble(tets, conductivity_matrices(nodes, tets, k), len(nodes))


# ------------------------------------------------------------------------ surfaces that heat flows through
def flux_load(nodes, faces, q):
    """The load of a heat flux q (mW/mm^2) into the part: every corner of a triangle gets a third of q A."""
    return q*nodal_areas(nodes, faces)


def film_matrices(nodes, faces, h):
    """(faces, 3, 3): T is linear on a triangle, so h T goes to its corners as the integral of h N_i N_j, which is h A/12 off the
    diagonal and h A/6 on it."""
    return (h*triangle_areas(nodes, faces)/12)[:, None, None]*(np.ones((3, 3)) + np.eye(3))


def convection(nodes, faces, h, T_inf):
    """A fluid of temperature T_inf brings in h (T_inf - T) per area. Returns what that adds to K and to F."""
    return _assemble(faces, film_matrices(nodes, faces, h), len(nodes)), flux_load(nodes, faces, h*T_inf)


# ------------------------------------------------------------------------ the temperatures
def solve_temperature(K, F, fixed, Tbar):
    """Solve K T = F with the nodes `fixed` held at the temperatures Tbar. These are the three steps of Phase 3: move the known
    temperatures to the right side, solve for the free nodes, and put both together again."""
    T = np.zeros(len(F))
    T[fixed] = Tbar
    free = np.setdiff1d(np.arange(len(F)), fixed)
    if len(free):
        T[free] = Factorization(sp.triu(K[free][:, free], format="csr")).factor().solve((F - K @ T)[free])
    return T


@dataclass
class TemperatureField:
    T: np.ndarray                 # temperature of every node, degrees C
    flow: list                    # heat that comes in through each surface, mW. Negative: it leaves the part there


def steady_heat(nodes, tets, regions, k, surfaces):
    """The temperatures once nothing changes any more, and the heat that flows through every surface.

    Parameters
    ----------
    regions : dict
        name -> Region (faces and nodes on this mesh).
    k : float
        Conductivity, W/(m K).
    surfaces : list of problem.HeatSurface

    Heat in must equal heat out to BALANCE, or SolveError is raised.
    """
    held = held_nodes(len(nodes), regions, surfaces)
    fixed = np.where(held >= 0)[0]
    # Only differences of temperature move heat. Counted from one of the given temperatures, a part without
    # differences has no flow at all, and not the round-off of large numbers that cancel.
    zero = next(t for s in surfaces for t in (s.temperature, s.fluid) if t is not None)
    K, F = assemble_conductivity(nodes, tets, k), np.zeros(len(nodes))
    for s in surfaces:
        if s.flux is not None:
            F += flux_load(nodes, regions[s.region].faces, s.flux)
        elif s.convection is not None:
            H, f = convection(nodes, regions[s.region].faces, s.convection, s.fluid - zero)
            K, F = K + H, F + f
    T = solve_temperature(K, F, fixed, np.array([surfaces[i].temperature - zero for i in held[fixed]]))

    into, flow = K @ T - F, []                              # at a held node: the heat that keeps it at its temperature
    for i, s in enumerate(surfaces):
        faces = regions[s.region].faces
        area = triangle_areas(nodes, faces)
        flow.append(float(into[held == i].sum() if s.temperature is not None else s.flux*area.sum() if s.flux is not None
                          else s.convection*(area @ (s.fluid - zero - T[faces].mean(axis=1)))))
    total = sum(q for q in flow if q > 0)
    if not abs(sum(flow)) <= BALANCE*total:
        raise SolveError(f"heat in and heat out differ by {abs(sum(flow)):.3g} mW, and {total:.3g} mW flow in: the temperatures are not accurate")
    return TemperatureField(T + zero, flow)


def held_nodes(n, regions, surfaces):
    """For every node the number of the surface that holds its temperature, or -1. Refuses heat that has no steady state or no
    clear meaning."""
    if all(s.temperature is None and s.convection is None for s in surfaces):
        raise ProblemError("nothing holds the temperature: with a heat flux alone the part gets hotter or colder for ever. "
                           "Give at least one surface a temperature or convection")
    held = np.full(n, -1)
    for i, s in enumerate(surfaces):
        if s.temperature is None:
            continue
        mine = regions[s.region].nodes
        for j in np.unique(held[mine]):
            if j >= 0 and surfaces[j].temperature != s.temperature:
                raise ProblemError(f"the surfaces {surfaces[j].region!r} and {s.region!r} touch, but one is held at {surfaces[j].temperature:g} and the other at "
                                   f"{s.temperature:g} °C. At their common edge the heat flow would have no limit. Leave a gap between them, or use convection")
        held[mine[held[mine] < 0]] = i
    for s in surfaces:
        if s.temperature is None and (held[regions[s.region].nodes] >= 0).all():
            raise ProblemError(f"every node of the surface {s.region!r} is held at a temperature already, so the part never feels the "
                               + ("flux" if s.flux is not None else "convection") + " there")
    return held


# ------------------------------------------------------------------------ the thermal load and the thermal stress
def temperature_change(T, tets, T_ref):
    """dT of every tet: the mean of its four corners, minus the temperature at which the part has no thermal stress."""
    return T[tets].mean(axis=1) - T_ref


def _held_back(T, tets, T_ref, E, nu, alpha):
    """D eps_th of every tet, (ne, 6): the stress that it would take to undo its thermal strain."""
    eps_th = np.outer(alpha*temperature_change(T, tets, T_ref), [1, 1, 1, 0, 0, 0])
    return eps_th @ iso_D_3d(E, nu).T


def assemble_thermal_load(nodes, tets, T, T_ref, E, nu, alpha):
    """The thermal load F_th, (3 nodes,): the forces that would stretch every tet by its thermal strain."""
    f_th = np.einsum("eai,ea->ei", tet_B(nodes, tets), _held_back(T, tets, T_ref, E, nu, alpha))*signed_volumes(nodes, tets)[:, None]
    return np.bincount(element_dofs(tets).ravel(), f_th.ravel(), minlength=3*len(nodes))


def thermal_stress(nodes, tets, u, T, T_ref, E, nu, alpha):
    """The 6 stresses of every element, sigma = D (B u - eps_th). The displacement u must come from a load that contains F_th."""
    return element_stress(nodes, tets, u, E, nu) - _held_back(T, tets, T_ref, E, nu, alpha)


# ------------------------------------------------------------------------ the heat of a problem file
@dataclass
class HeatedPart:
    field: TemperatureField
    alone: float                  # highest von Mises stress of the heat alone, MPa, where stress is read
    peak: dict                    # hot load case -> the same, together with the loads of that case


def heat_solid_part(model):
    """The completely solid design space with the heat of its problem file, as model.check_targets analyses it with the loads."""
    p, m = model.problem, model.problem.material
    field = steady_heat(model.nodes, model.tets, model.regions, m.conductivity, p.heat.surfaces)
    known = field.T, p.heat.reference, m.E, m.nu, m.expansion
    F_th = assemble_thermal_load(model.nodes, model.tets, *known)
    model.solver.factor(np.ones(len(model.V)))
    U = model.solver.solve(np.column_stack([F_th, F_th[:, None] + model.F[:, model.hot]]))
    alone, *peaks = (float((model.weight*mises(thermal_stress(model.nodes, model.tets[model.measured], u, *known))).max()) for u in U.T)
    return HeatedPart(field, alone, dict(zip(p.heat.hot, peaks)))
