"""The command line: clear answers, clear errors, honest exit codes."""
import subprocess
import sys
from types import SimpleNamespace

from test_pipeline import write_problem

from caldera.__main__ import main


def test_check_says_what_was_understood(tmp_path, capsys):
    assert main(["check", str(write_problem(tmp_path))]) == 0
    out = capsys.readouterr().out
    assert "2880 elements" in out and "wall" in out and "10.37 g" in out and "down" in out


def test_check_shows_where_each_piece_is_and_what_the_loads_add_up_to(tmp_path, capsys):
    """Two bolts were listed at the point between them, where nothing is. And a load with a wrong sign could not be seen at all."""
    corners = [{"box": [[x, 0, 0], [x + 4, 4, 0]]} for x in (28, 36)]
    f = write_problem(tmp_path, regions={"wall": {"plane": {"normal": "x", "offset": 0}}, "tip": {"plane": {"normal": "x", "offset": 40}}, "pads": corners},
                      load_cases={"down": [{"region": "tip", "force": [0, 0, -100]}, {"region": "pads", "force": [30, 0, 40], "moment": [0, 0, "2 N*m"]}]},
                      constraints={"max_stress": 200})
    assert main(["check", str(f)]) == 0
    out = capsys.readouterr().out
    assert "pads: 2 surfaces, 32 mm^2 in all, at [30, 2, 0] and [38, 2, 0]: load in down" in out
    assert "tip: 96 mm^2 around [40, 2, 12]: load in down" in out
    # the tip: (40, 2, 12) x (0, 0, -100) = (-200, 4000, 0). The pads: (34, 2, 0) x (30, 0, 40) = (80, -1360, -60), and 2000 about z
    assert "down: force [30, 0, -60] N, moment about the origin [-0.12, 2.64, 1.94] N m" in out


def test_check_warns_of_a_part_that_will_not_fit_into_memory(tmp_path, capsys, monkeypatch):
    """The verifier refuses such a part, but that is after the optimization: hours later."""
    f = str(write_problem(tmp_path))
    assert main(["check", f]) == 0 and "memory" not in capsys.readouterr().out
    monkeypatch.setattr("caldera.pipeline.installed_memory_gb", lambda: 0.05)
    assert main(["check", f]) == 0
    note = next(l for l in capsys.readouterr().out.splitlines() if "memory" in l)
    assert note.startswith("note: ") and "this computer has 0.05" in note and "part_mesh_size: " in note
    larger = float(note.split("part_mesh_size: ")[1].split()[0])
    f = str(write_problem(tmp_path, settings={"filter_radius": 4.0, "part_mesh_size": larger}))
    assert main(["check", f]) == 0 and "memory" not in capsys.readouterr().out                    # the advice helps


def test_mistakes_in_the_file_are_explained_without_a_traceback(tmp_path, capsys):
    f = write_problem(tmp_path, constraints={"max_stres": 14})
    assert main(["check", str(f)]) == 2
    err = capsys.readouterr().err
    assert "did you mean 'max_stress'?" in err and "Traceback" not in err
    assert main(["run", str(tmp_path/"nothing.yaml")]) == 2
    assert "does not exist" in capsys.readouterr().err


def test_a_preview_from_the_command_line(tmp_path, capsys):
    f = write_problem(tmp_path)
    assert main(["preview", str(f), "-o", str(tmp_path/"out")]) == 0
    assert "preview only" in capsys.readouterr().out
    page = (tmp_path/"out"/"report.html").read_text(encoding="utf-8")
    assert "Preview: from a coarse mesh, not verified" in page and "8 to 61% higher" in page         # what round 1 of the three examples was off


def test_a_design_from_a_file_reaches_the_pipeline(tmp_path, monkeypatch):
    asked = {}
    monkeypatch.setattr("caldera.__main__.run", lambda *a, **k: asked.update(k) or SimpleNamespace(ok=True))
    assert main(["run", "part.yaml", "--design", "rho.npy"]) == 0 and asked["design"] == "rho.npy"
    assert main(["run", "part.yaml"]) == 0 and asked["design"] is None


def test_a_design_file_that_is_not_there_is_reported_at_once(tmp_path, capsys):
    assert main(["run", str(write_problem(tmp_path)), "-o", str(tmp_path/"out"), "--design", str(tmp_path/"nothing.npy")]) == 2
    both = capsys.readouterr()
    assert "nothing.npy" in both.err and "elements" not in both.out                     # before the geometry is read


def test_it_can_be_started_as_a_module():
    r = subprocess.run([sys.executable, "-m", "caldera", "--help"], capture_output=True, text=True)
    assert r.returncode == 0 and all(w in r.stdout for w in ("run", "preview", "check", "verify"))


def test_a_log_file_grows_while_it_works(tmp_path):
    """Python keeps the output back when it goes to a file, so a long run would seem to hang."""
    code = f"import sys; from caldera.__main__ import main; main(['check', r'{write_problem(tmp_path)}']); print(sys.stdout.line_buffering)"
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert out.stdout.strip().endswith("True"), out.stderr
