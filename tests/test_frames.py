"""--frames: every step of the optimizer on disk, for films. It only looks: the design and the part stay the same to the last bit."""
import numpy as np
import pytest
from test_coupled import warm_plate
from test_end_to_end import write_problem
from test_optimize import model

from caldera.__main__ import main
from caldera.frames import Frames
from caldera.optimize import optimize
from caldera.pipeline import run

quiet = lambda *a, **k: None
LIMITS = {"max_stress": 14}


def steps(folder):
    out = []
    for f in sorted(folder.glob("step_*.npz")):
        with np.load(f) as z:
            out.append({k: z[k] for k in z.files})
    return out


def test_every_step_is_there_and_the_design_is_the_same(tmp_path):
    m = model(constraints=LIMITS)
    plain = optimize(m, quick=True, log=quiet)
    d = optimize(m, quick=True, log=quiet, frames=Frames(tmp_path/"f", m))
    assert np.array_equal(d.rho, plain.rho) and np.array_equal(d.nodal, plain.nodal) and len(d.history) == len(plain.history)
    S = steps(tmp_path/"f")
    assert [int(s["iteration"]) for s in S] == list(range(len(d.history) + 1))                      # and the design that is handed over
    assert np.allclose([float(s["mass"]) for s in S], [h["mass"] for h in d.history] + [d.info["mass"]])
    assert np.allclose(S[-1]["density"], d.rho_b, atol=1e-6) and np.allclose(S[-1]["nodal"], d.nodal, atol=1e-6)
    with np.load(tmp_path/"f"/"mesh.npz") as z:
        assert np.array_equal(z["tets"], m.tets) and np.allclose(z["nodes"], m.nodes) and np.array_equal(z["keep"], m.keep)


def test_the_stress_is_the_one_of_the_optimizer(tmp_path):
    """Where the optimizer measures the stress, its highest value is the peak that it logs. Elsewhere it is there as well."""
    m = model(constraints=LIMITS)
    d = optimize(m, quick=True, log=quiet, frames=Frames(tmp_path/"f", m))
    for s, h in zip(steps(tmp_path/"f"), d.history):
        assert np.isclose(s["stress"][m.measured].max(), h["peak"]["down"], rtol=1e-5) and s["stress"].shape == (len(m.tets),)
        assert "temperature" not in s


def test_the_temperature_is_in_degrees(tmp_path):
    m = warm_plate({"max_temperature": 85, "max_stress": 25}, max_iterations=4)
    d = optimize(m, log=quiet, frames=Frames(tmp_path/"f", m))
    S = steps(tmp_path/"f")
    assert len(S) == 5 and np.allclose([s["temperature"].max() for s in S[:4]], [h["temperature"] for h in d.history]) and S[0]["temperature"].min() > 19.9


def test_a_run_that_is_started_again_goes_on_recording(tmp_path):
    whole, cut = Frames(tmp_path/"whole", model(constraints=LIMITS)), Frames(tmp_path/"cut", model(constraints=LIMITS))
    optimize(model(constraints=LIMITS), quick=True, log=quiet, frames=whole)

    class PowerCut(Exception):
        pass

    def off(text):
        if str(text).startswith("it  17 "):
            raise PowerCut
    with pytest.raises(PowerCut):
        optimize(model(constraints=LIMITS), quick=True, checkpoint=tmp_path/"run.npz", log=off, frames=cut)
    optimize(model(constraints=LIMITS), quick=True, checkpoint=tmp_path/"run.npz", log=quiet, frames=cut)
    a, b = steps(tmp_path/"whole"), steps(tmp_path/"cut")
    assert len(a) == len(b) and all(np.array_equal(p[k], q[k]) for p, q in zip(a, b) for k in p)


def test_a_new_run_does_not_keep_the_steps_of_an_old_one(tmp_path):
    m = model(constraints=LIMITS, settings={"max_iterations": 3})
    optimize(m, log=quiet, frames=Frames(tmp_path/"f", m))
    np.savez(tmp_path/"f"/"step_0099.npz", iteration=99)
    (tmp_path/"f"/"note.txt").write_text("mine")
    optimize(m, log=quiet, frames=Frames(tmp_path/"f", m))
    assert len(steps(tmp_path/"f")) == 4 and (tmp_path/"f"/"note.txt").exists()


def test_the_finished_part_is_the_same_file_with_and_without(tmp_path):
    """Through the command line, as a user would do it: the STL is the same, byte for byte. Off by default."""
    for name, more in (("plain", []), ("filmed", ["--frames"])):
        (tmp_path/name).mkdir()
        f = write_problem(tmp_path/name, constraints=LIMITS)
        assert main(["preview", str(f), "-o", str(tmp_path/name/"out"), *more]) == 0
    a, b = tmp_path/"plain"/"out", tmp_path/"filmed"/"out"
    assert (a/"part.stl").read_bytes() == (b/"part.stl").read_bytes()
    assert not (a/"frames").exists() and len(steps(b/"frames"/"round1")) > 20


def test_run_takes_the_option_too(monkeypatch):
    got = {}
    monkeypatch.setattr("caldera.__main__.run", lambda *a, **k: got.update(k) or type("R", (), {"ok": True}))
    assert main(["run", "x.yaml", "--frames"]) == 0 and got["frames"] is True
    assert main(["run", "x.yaml"]) == 0 and got["frames"] is False


def test_it_says_so_when_nothing_was_left_to_record(tmp_path):
    f, lines = write_problem(tmp_path, constraints=LIMITS), []
    run(f, tmp_path/"out", preview=True, log=quiet)
    run(f, tmp_path/"out", preview=True, log=lines.append, frames=True)
    assert any("nothing is recorded" in str(s) for s in lines)
