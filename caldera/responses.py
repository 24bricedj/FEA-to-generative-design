"""
The objective, every constraint, and their gradients, for one design.

Each response is a number g(rho_b, u) that depends on the physical density directly and
through the displacements of one load case. The adjoint method (derived in Phases 5 and 9)
gives its whole gradient for one extra linear solve:

    K lam = dg/du           d g / d rho_b = (direct part) - E'(rho_b) lam_e^T K_e u_e

    response        direct part              dg/du
    volume          V_e                      0
    compliance      0                        F, so lam = u and no extra solve is needed
    displacement    0                        L, a unit force spread over the region
    stress p-norm   w q rho^(q-1) vm         see stress.py
    overhang        (none: it depends on the filtered density at the nodes, see overhang.py)
    temperature     0                        0, but dg/dT, see coupled.py

In a hot load case u also contains what the part grows, and every gradient gets two more terms (coupled.py). lam of the compliance is
then not u but the displacement under the forces alone.

All cases share one factorization, and all adjoint loads go into one solve. Then the
design chain carries every gradient back from rho_b to the design variable.
Constraints are scaled as value/limit - 1, so 0.02 always means 2% over the limit.
"""
from dataclasses import dataclass

import numpy as np

from .coupled import fields
from .model import E_MIN, displacement_load
from .overhang import Undersides

HOTTEST = 20            # exponent of the p-norm that stands for the highest temperature. A temperature field is smooth, so it can be sharper than that of the stress


@dataclass
class Evaluation:
    """The objective and all limits for one design, in the form MMA wants: minimize f0, with every f <= 0."""
    f0: float               # objective, scaled to order 1
    df0: np.ndarray         # (ne,)
    names: list             # names of the constraints
    f: np.ndarray           # (m,) satisfied when <= 0
    df: np.ndarray          # (m, ne)
    rho_b: np.ndarray       # the physical density
    info: dict              # mass, compliance, peak stress, ... for people to read


class Responses:
    """Evaluates designs of one model.

    correction : (cases,) array
        Peak stress / p-norm, one per case. A p-norm overestimates the peak, so the
        constraint uses correction * p-norm. The factor follows the design with a damping
        of 0.5 (Phase 9); set `freeze` to hold it still, as a finite-difference check must.
    hottest : float
        The same for the highest temperature.
    """

    def __init__(self, model, chain):
        self.model, self.chain, self.freeze = model, chain, False
        self.correction = self.hottest = None
        self.last = None                                # the last design solved: (rho, beta, rt, rb, U, V, T)
        p, X = model.problem, model.nodes
        self.total = model.V.sum()
        c = p.constraints
        limits = [v for v in (c.max_volume, c.volume_fraction and c.volume_fraction*self.total) if v]
        self.max_volume = min(limits) if limits else None
        # one row per displacement limit: the three load vectors that average x, y and z
        self.L = [np.column_stack([displacement_load(X, model.regions[d.region], e) for e in np.eye(3)])
                  for d in c.max_displacement]
        self.under = Undersides(X, model.tets, p.manufacturing.build_direction) if c.max_overhang else None
        if p.objective == "compliance":                 # measured against the solid part, without heat: with it F.u can be zero
            model.solver.factor(np.ones(len(model.V)))
            self.c_solid = np.einsum("ij,ij->j", model.F, model.solver.solve(model.F))

    def solve(self, rho):
        """Physical density, displacements and temperatures of a design (coupled.fields). Asking again for the design
        that was solved last costs nothing, and its factorizations are still loaded for the adjoints."""
        beta = self.chain.proj.beta if self.chain.proj else None
        if self.last is None or self.last[1] != beta or not np.array_equal(self.last[0], rho):
            self.last = None                            # the factorization is about to change
            rt, rb = self.chain.forward(rho)
            self.last = (rho.copy(), beta, rt, rb, *fields(self.model, rb))
        return self.last[2:]

    def evaluate(self, rho, gradients=True):
        """Every response of a design. With gradients=False, df0 and df are None and no
        adjoint is solved; the optimizer uses that to check a step before accepting it."""
        m, p = self.model, self.model.problem
        c, s = p.constraints, p.settings
        rt, rb, U, V, T = self.solve(rho)
        slope = s.penalty*(1 - E_MIN)*rb**(s.penalty - 1)                          # E'(rho_b)
        KU = [np.matmul(m.KE, U[m.edof, i][:, :, None])[:, :, 0] for i in range(len(m.cases))] if gradients else None
        energy = lambda lam, i: np.einsum("ei,ei->e", lam[m.edof], KU[i])          # lam_e^T K_e u_e

        volume = rb @ m.V
        compliance = np.einsum("ij,ij->j", m.F, U)
        dcomp = [-slope*energy(V[:, i], i) if gradients else np.zeros(1) for i in range(len(m.cases))]
        for i in np.where(m.hot)[0] if gradients else []:
            if p.objective == "compliance" or m.cases[i] in c.max_compliance:
                dcomp[i] = dcomp[i] + self._heat(rb, slope, T, V[:, [i]])[:, 0]
        info = dict(mass=volume*p.material.density, volume=volume, displacement=[], peak={},
                    compliance=dict(zip(m.cases, compliance.tolist())),
                    gray=float(((rb > 0.1) & (rb < 0.9)) @ m.V/self.total))

        names, f, direct, loads = [], [], [], []       # loads: (constraint, case, factor, dg/du)
        if self.max_volume:
            names.append("mass limit")
            f.append(volume/self.max_volume - 1)
            direct.append(m.V/self.max_volume)
        if c.max_stress:
            self._stress(rb, U, info, names, f, direct, loads, gradients)
        for case, limit in c.max_compliance.items():
            i = m.cases.index(case)
            names.append(f"compliance {case}")
            f.append(compliance[i]/limit - 1)
            direct.append(dcomp[i]/limit)
        for d, L in zip(c.max_displacement, self.L):
            info["displacement"].append({})
            for i, case in enumerate(m.cases):
                if d.case in (None, case):
                    u = L.T @ U[:, i]                   # average displacement vector of the region
                    size = abs(d.direction @ u) if d.direction is not None else np.linalg.norm(u)
                    way = np.sign(d.direction @ u)*d.direction if d.direction is not None else u/max(size, 1e-300)
                    info["displacement"][-1][case] = float(size)
                    names.append(f"displacement {d.region} {case}")
                    f.append(size/d.limit - 1)
                    direct.append(np.zeros(len(rb)))
                    loads.append((len(f) - 1, i, 1/d.limit, L @ way))

        if self.under:
            inside, outside, dphi = self.under.areas(self.chain.filt.nodal(rho))
            info["overhang"] = inside + outside
            names.append("overhang")
            f.append(info["overhang"]/c.max_overhang - 1)
            direct.append(np.zeros(len(rb)))
        if T is not None:
            info["temperature"] = float(m.warmth.zero + T.max())
            if c.max_temperature is not None:
                self._temperature(rb, slope, T, names, f, direct, gradients)

        f0 = volume/self.total if p.objective == "mass" else float(np.mean(compliance/self.c_solid))
        if not gradients:
            return Evaluation(float(f0), None, names, np.array(f), None, rb, info)
        if loads:                                      # every adjoint in one solve
            Lam = m.solver.solve(np.column_stack([l[3] for l in loads]))
            for k, (j, i, factor, _) in enumerate(loads):
                direct[j] = direct[j] - factor*slope*energy(Lam[:, k], i)
            warm = [k for k, l in enumerate(loads) if m.hot[l[1]]]
            if warm:
                for k, more in zip(warm, self._heat(rb, slope, T, Lam[:, warm]).T):
                    direct[loads[k][0]] = direct[loads[k][0]] + loads[k][2]*more

        d0 = m.V/self.total if p.objective == "mass" else np.mean([d/c0 for d, c0 in zip(dcomp, self.c_solid)], axis=0)
        back = self.chain.backward(rt, np.column_stack([d0] + direct))
        if self.under:
            back[:, 1 + names.index("overhang")] = self.chain.filt.backward_nodal(dphi)/c.max_overhang
        return Evaluation(float(f0), back[:, 0], names, np.array(f), back[:, 1:].T, rb, info)

    def _heat(self, rb, slope, T, lam, dg_dT=0.0):
        """What heat adds to the gradients of responses with the adjoints lam, one per column: (ne, columns)."""
        w, E = self.model.warmth, E_MIN + (1 - E_MIN)*rb**self.model.problem.settings.penalty
        return w.slope(slope, rb, T, lam, w.adjoint(E, dg_dT, lam))

    def _temperature(self, rb, slope, T, names, f, direct, gradients):
        """One p-norm over every node, for the highest temperature anywhere. Counted from the coldest given temperature, because how large a temperature is
        depends on where its scale starts. Forces do not warm the part, so this limit has no load case."""
        w, limit = self.model.warmth, self.model.problem.constraints.max_temperature
        t = np.maximum(T, 0)
        top = t.max()
        pn = top*np.sum((t/top)**HOTTEST)**(1/HOTTEST) if top > 0 else 0.0
        ratio = top/pn if top > 0 else 1.0
        if self.hottest is None:
            self.hottest = ratio
        elif gradients and not self.freeze:
            self.hottest = 0.5*self.hottest + 0.5*ratio
        scale = self.hottest/(limit - w.zero)
        names.append("temperature")
        f.append(scale*pn - 1)
        direct.append(np.zeros(len(rb)))
        if gradients and top > 0:
            dpn_dT = (t/pn)**(HOTTEST - 1)
            direct[-1] = self._heat(rb, slope, T, np.zeros((self.model.ndof, 1)), scale*dpn_dT[:, None])[:, 0]

    def _stress(self, rb, U, info, names, f, direct, loads, gradients):
        """One p-norm constraint per load case, over every measured element."""
        m, limit, S = self.model, self.model.problem.constraints.max_stress, self.model.measured
        k = m.weight if m.kappa is None else m.weight*m.kappa                      # (nS,) or (cases, nS)
        out = [m.stress.evaluate(np.maximum(rb[S], 1e-6), U[:, i], k if k.ndim == 1 else k[i])
               for i in range(len(m.cases))]
        ratio = np.array([o[1].max()/o[0] for o in out])
        if self.correction is None:
            self.correction = ratio
        elif gradients and not self.freeze:             # a trial step must not move the goalposts
            self.correction = 0.5*self.correction + 0.5*ratio
        for i, (case, (pn, sig, _, dpn_du, part)) in enumerate(zip(m.cases, out)):
            info["peak"][case] = float(sig.max())
            scale = self.correction[i]/limit
            g = np.zeros(len(rb))
            g[S] = scale*part
            names.append(f"stress {case}")
            f.append(scale*pn - 1)
            direct.append(g)
            loads.append((len(f) - 1, i, scale, dpn_du))
