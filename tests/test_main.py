"""The command line: clear answers, clear errors, honest exit codes."""
import subprocess
import sys
from types import SimpleNamespace

import pytest
from test_pipeline import write_problem

from caldera.__main__ import main


def test_check_says_what_was_understood(tmp_path, capsys):
    assert main(["check", str(write_problem(tmp_path))]) == 0
    out = capsys.readouterr().out
    assert "2880 elements" in out and "wall" in out and "10.37 g" in out and "down" in out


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
    assert (tmp_path/"out"/"report.html").exists() and "preview only" in capsys.readouterr().out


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
