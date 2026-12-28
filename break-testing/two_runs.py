"""
Why does one and the same small plate weigh 5.9 g on one processor and 8.3 g on another? Where two runs part ways, step by step.

    python break-testing/two_runs.py run t2                      design the plate of tests/test_end_to_end.py under the settings of the environment, and keep every step as `t2`
    python break-testing/two_runs.py run signs --cure signs      the same with one or more of the cures below (in this script only, the program is not changed)
    python break-testing/two_runs.py compare t2 t3               how far the two runs are apart at every step, and what each step decided differently
    ... --full                                                   with the check of the part and all further rounds (some ten minutes). Without it: until the first finished part
    ... --code ../..                                             use the caldera/ and the plate of another folder

CALDERA_THREADS=3 or OPENBLAS_CORETYPE=Nehalem stand in for another processor: the same sums in another order, so with another last digit.
Writes results/verifier-3/two_runs/<name>.npz and .txt.
"""
import argparse
import os
import sys
import tempfile
import time
from pathlib import Path

os.environ.setdefault("CALDERA_THREADS", "2")
ROOT = Path(sys.argv[sys.argv.index("--code") + 1] if "--code" in sys.argv else Path(__file__).parents[1]).resolve()
sys.path[:0] = [str(ROOT), str(ROOT/"tests"), str(Path(__file__).parent)]
import numpy as np                                                                              # noqa: E402
from folders import RESULTS                                                                     # noqa: E402

import caldera.optimize as optimizer                                                            # noqa: E402

OUT = RESULTS/"verifier-3"/"two_runs"
KEYS = "CALDERA_THREADS", "MKL_CBWR", "OPENBLAS_CORETYPE", "NPY_DISABLE_CPU_FEATURES"


class Traced(optimizer.GCMMA):
    """The optimizer's own step. It only writes down what goes in and what comes out."""
    steps = []

    def step(self, x, f0, df0, f, df, values, locked=None):
        before = self.x1, self.x2
        new = super().step(x, f0, df0, f, df, values, locked=locked)
        sign = np.zeros(len(x)) if before[1] is None else (x - before[0])*(before[0] - before[1])          # what decides in `asymptotes` whether a wall comes closer
        Traced.steps.append(dict(x=x.copy(), new=new.copy(), f0=float(f0), df0=np.array(df0), f=np.array(f), df=np.array(df), sign=sign, tries=self.tries, first=before[0] is None))
        return new


class First(Exception):
    """Stops a run when its first part is there."""


def run(name, cures, shift, full=False, **changes):
    from test_end_to_end import write_problem

    import caldera.pipeline as pipeline
    optimizer.GCMMA = Traced
    for cure in cures:
        optimizer.GCMMA = CURES[cure](optimizer.GCMMA)
    lines, t = [], time.time()
    if shift:                                                                                   # another start, off by this much at random. It has to end as the same part
        start = optimizer.start_design
        optimizer.start_design = lambda model: np.clip(start(model) + shift*np.random.default_rng(0).uniform(-1, 1, len(model.V)), 0.001, 1)
    if not full:
        make, parts = pipeline.make_part, []

        def first(*a, **k):
            parts.append(make(*a, **k))
            raise First
        pipeline.make_part = first
    with tempfile.TemporaryDirectory() as d:
        try:
            r = pipeline.run(write_problem(Path(d), **changes), Path(d)/"out", log=lambda *a, **k: lines.append(" ".join(map(str, a))))
            mass, says = r.part.mass, f"at most {r.checked.peak:.3f} MPa, limits met: {r.ok}, {len(r.rounds)} rounds"
        except First:
            mass, says = parts[0].mass, "the first part, not checked"
    rounds = [q for q in lines if q.startswith("round")]
    text = f"{name}: {mass:.4f} g, {says}, {len(Traced.steps)} steps, {time.time() - t:.0f} s  " + " ".join(f"{k}={os.environ[k]}" for k in KEYS if k in os.environ)
    OUT.mkdir(parents=True, exist_ok=True)
    keep = {k: np.array([s[k] for s in Traced.steps]) for k in ("x", "new", "f0", "df0", "f", "df", "sign", "tries", "first")}
    np.savez_compressed(OUT/f"{name}.npz", mass=mass, **keep)
    (OUT/f"{name}.txt").write_text("\n".join([text, *lines]), encoding="utf-8")
    print(text, *rounds, sep="\n    ", flush=True)


# ------------------------------------------------------------------- cures, in this script only
def signs(kind):
    """An element that has moved by less than a millionth in one of the last two steps has no direction. Its walls stay where they are."""
    class Calm(kind):
        def asymptotes(self, x):
            moved = self.x2
            if moved is not None:
                self.x2 = np.where((np.abs(x - self.x1) < 1e-6) | (np.abs(self.x1 - moved) < 1e-6), self.x1, moved)
            super().asymptotes(x)
            self.x2 = moved
    return Calm


def rounded(grid):
    """The design is rounded after every step, and so are the two numbers that one step hands to the next. What differs in the last digit is the same again after it, unless it lies right between two."""
    digits = lambda a, n=4: a if a is None else np.where(np.asarray(a) == 0, 0.0, np.round(np.asarray(a, float), 12) if n is None else np.array([float(f"{q:.{n}g}") for q in np.atleast_1d(a)]))

    def cure(kind):
        class Rounded(kind):
            def step(self, x, *a, locked=None, **k):
                new = np.clip(np.round(super().step(x, *a, locked=locked, **k)/grid)*grid, self.xmin, self.xmax)
                if locked is not None:
                    new[locked] = x[locked]
                self.lam, self.raa = digits(self.lam), digits(self.raa)
                return new
        return Rounded
    return cure


def smooth(kind):
    """The walls of an element follow its last two moves without a switch: MMA's factors 1.2 (same direction) and 0.7 (the other one) are only reached by moves well above a thousandth. In between
    the factor goes through 1."""
    class Smooth(kind):
        def asymptotes(self, x):
            if self.x2 is None:
                return super().asymptotes(x)
            L, U, before = self.L.copy(), self.U.copy(), self.x1
            super().asymptotes(x)                                                               # only for its own limits on how near and how far the walls may be
            R, s = self.xmax - self.xmin, (x - self.x1)*(self.x1 - self.x2)
            r = s/(np.abs(s) + 1e-6*R**2)
            grow = 1 + 0.2*np.maximum(r, 0) + 0.3*np.minimum(r, 0)
            low, high = 0.01*R, 10*R
            self.L, self.U = x - np.clip(grow*(before - L), low, high), x + np.clip(grow*(U - before), low, high)
    return Smooth


def arithmetic(kind):
    """The same sums in the same order everywhere: PARDISO always gets 4 threads, whatever CALDERA_THREADS or the computer says. With MKL_CBWR=AVX2 and OPENBLAS_CORETYPE=Haswell, which are
    read when the libraries start. PARDISO's own settings for this (iparm 2 and 34) changed no bit on this plate, and 2 and 3 threads still gave two results."""
    import caldera.solver as solver
    assert os.environ.get("MKL_CBWR") == "AVX2" and os.environ.get("OPENBLAS_CORETYPE") == "Haswell"
    make = solver._new_pardiso

    def same():
        handle = make()
        handle.libmkl.MKL_Set_Dynamic(0)
        handle.libmkl.MKL_Set_Num_Threads(4)
        return handle
    solver._new_pardiso = same
    return kind


def few(kind):
    """Not in the optimizer but between the rounds: only places that miss their limit, or that have no bound, get more material. Now every place above the margin gets it, so above 95% of the
    limit, and on a part that is fully stressed that is one place more or less at every change of a percent."""
    from dataclasses import replace

    from scipy.spatial import cKDTree

    import caldera.pipeline as pipeline
    every = pipeline.repair

    def only(model, part, checked, before=()):
        fix, rising = every(model, part, checked, before), pipeline.unsettled(checked.checks)
        bad = [k.x for k in checked.checks if k.limit and (k.upper > k.limit or any(k is q for q in rising))]
        if fix is None or not bad:
            return fix
        keep = cKDTree(np.array(bad)).query(fix.places)[0] <= 1.5*model.mesh.size
        return replace(fix, places=fix.places[keep], radius=fix.radius[keep], added=fix.added[keep]) if keep.any() else fix
    pipeline.repair = only
    return kind


CURES = {"few": few, "signs": signs, "smooth": smooth, "rounded_1e-4": rounded(1e-4), "rounded_1e-3": rounded(1e-3), "arithmetic": arithmetic}


def compare(one, two):
    a, b = (np.load(OUT/f"{n}.npz") for n in (one, two))
    n = min(len(a["f0"]), len(b["f0"]))
    print(f"{one}: {a['mass']:.3f} g in {len(a['f0'])} steps. {two}: {b['mass']:.3f} g in {len(b['f0'])} steps")
    print("step  design in   objective   its slopes  limit       its slopes  other sign  (of them moved < 1e-6)  tries  design out")
    off = lambda k, i: np.abs(a[k][i] - b[k][i]).max()/max(np.abs(a[k][i]).max(), 1e-300)
    last = 0
    for i in range(n):
        out = np.abs(a["new"][i] - b["new"][i]).max()
        other = np.sign(a["sign"][i]) != np.sign(b["sign"][i])
        if i < 6 or i % 10 == 0 or out > 3*last or a["first"][i]:
            small = np.maximum(np.abs(a["sign"][i]), np.abs(b["sign"][i])) < 1e-12
            print(f"{i:4d}{'*' if a['first'][i] else ' '} {np.abs(a['x'][i] - b['x'][i]).max():9.1e}   {off('f0', i):9.1e}   {off('df0', i):9.1e}   {off('f', i):9.1e}   {off('df', i):9.1e}   {other.sum():6d}      {(other & small).sum():6d}               "
                  f"{a['tries'][i]}/{b['tries'][i]}   {out:9.1e}")
        last = max(last, out)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("what", choices=["run", "compare"])
    p.add_argument("names", nargs="+")
    p.add_argument("--cure", choices=list(CURES), nargs="+", default=[])
    p.add_argument("--shift", type=float, default=0.0)
    p.add_argument("--full", action="store_true")
    p.add_argument("--code")
    a = p.parse_args()
    run(a.names[0], a.cure, a.shift, a.full) if a.what == "run" else compare(*a.names)
