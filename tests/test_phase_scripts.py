"""
The phase scripts, run as they are: their reference numbers and their own checks.

    pytest -m slow tests/test_phase_scripts.py

The package is 3D only, so the 2D reference numbers cannot come from it. These tests keep the originals
alive: a new version of a library must not change what they find.
"""
import re
import subprocess
import sys

import numpy as np
import pytest
from conftest import ROOT

pytestmark = pytest.mark.slow


def script(name, *args, folder):
    """Run a script in `folder`, so that its pictures and meshes land there, and return what it prints."""
    done = subprocess.run([sys.executable, str(ROOT/name), *args], cwd=folder, capture_output=True, text=True, timeout=600)
    assert done.returncode == 0, done.stderr[-2000:]
    return done.stdout


def test_the_2d_beam_with_mma_and_with_oc(tmp_path):
    """MMA's last steps wander between designs that differ by 0.1%, and the last digits decide where it stops:
    at 202.41 after 123 steps with NumPy 2.3.5, at 202.24 after 155 steps with NumPy 2.5.5."""
    script("phase7-mesh-input/mesh_mbb.py", "0.05", folder=tmp_path)
    out = script("phase9-mma/optimize_mma.py", "mbb.msh", folder=tmp_path)
    found = {name: float(c) for name, c in re.findall(r"^\s*(\S+): c = +([\d.]+) after", out, re.M)}
    assert np.isclose(found["OC"], 202.77, atol=0.01)
    assert np.isclose(found["MMA"], 202.41, atol=0.2) and found["MMA"] < found["OC"]


def test_the_2d_l_bracket_at_its_stress_limit(tmp_path):
    script("phase9-mma/mesh_lbracket.py", "1.0", folder=tmp_path)
    out = script("phase9-mma/optimize_stress.py", "lbracket.msh", folder=tmp_path)
    volume, peak = (float(v) for v in re.search(r"^A: min volume.*?([\d.]+) +[\d.]+ +(\d+) MPa", out, re.M).groups())
    assert np.isclose(volume, 0.311, atol=0.002) and np.isclose(peak, 200, atol=4)


@pytest.mark.parametrize("name, mesh", [("phase10-printability/check_heaviside.py", None), ("phase9-mma/check_stress_grad.py", "4.0"),
                                        ("phase9-mma/check_stress_grad_3d.py", None)])
def test_the_phases_own_checks_pass(name, mesh, tmp_path):
    if mesh:
        script("phase9-mma/mesh_lbracket.py", mesh, folder=tmp_path)
    out = script(name, *(["lbracket.msh"] if mesh else []), folder=tmp_path)
    assert "PASS" in out and "FAIL" not in out
