"""
Every step of the optimizer on disk, for films and for a page that scrolls through them (`caldera run --frames`).

It only looks. What it writes was solved for the step anyway, so the design and the part are the same to the last bit with and without it
(tests/test_frames.py).

    frames/round1/mesh.npz          nodes (mm), tets, keep: the elements that always stay solid
    frames/round1/step_0000.npz     iteration, beta, mass (g)
                                    density      per element, 1 solid, 0 empty: what the physics sees
                                    nodal        per node, filtered and not yet sharpened by the projection. Smooth, so a surface is drawn from it
                                    stress       per element, MPa: von Mises, highest of all load cases, times density^q as the optimizer counts it
                                    temperature  per node, °C, if the problem has heat

These are the optimizer's own coarse numbers, on the mesh of the design space. They show how a design grows. They are no check of a part.
The last step is the design that was handed over.
"""
import os
from pathlib import Path

import numpy as np

from .element import iso_D_3d, tet_B
from .stress import M3


class Frames:
    """Writes one file per step into a folder."""

    def __init__(self, folder, model):
        self.folder, self.model = Path(folder), model
        self.DB = None

    def begin(self, first):
        """`first`: the iteration that comes next. A run from the start clears the steps of an older one, a run that goes on keeps what is there."""
        m = self.model
        self.folder.mkdir(parents=True, exist_ok=True)
        for f in self.folder.glob("step_*.npz"):
            if int(f.stem.split("_")[1]) >= first:
                f.unlink()
        self._write("mesh", nodes=m.nodes, tets=m.tets, keep=m.keep)

    def save(self, iteration, beta, nodal, solved, mass):
        """`solved`: what Responses.solve gives, (rho_t, rho_b, U, V, T)."""
        m, (_, rb, U, _, T) = self.model, solved
        out = dict(iteration=iteration, beta=beta, mass=mass, density=rb.astype(np.float32), nodal=nodal.astype(np.float32),
                   stress=self.stress(rb, U).astype(np.float32))
        if T is not None:
            out["temperature"] = (m.warmth.zero + T).astype(np.float32)
        self._write(f"step_{iteration:04d}", **out)

    def stress(self, rb, U):
        """As in stress.py, but in every element, also beside supports and loads. The heat adds the same to all three normal stresses, which von Mises does not see."""
        m = self.model
        if self.DB is None:
            self.DB = np.matmul(iso_D_3d(m.problem.material.E, m.problem.material.nu), tet_B(m.nodes, m.tets))
        s = np.einsum("eij,ejc->eci", self.DB, U[m.edof])
        return (np.maximum(rb, 1e-6)**m.problem.settings.relaxation)*np.sqrt(np.einsum("eci,ij,ecj->ec", s, M3, s).max(axis=1))

    def _write(self, name, **what):
        tmp = self.folder/(name + ".tmp.npz")
        np.savez(tmp, **what)
        os.replace(tmp, self.folder/(name + ".npz"))
