"""The scripts in break-testing/ that run the long calculations and put their numbers side by side. The jobs and the numbers here are invented."""
import importlib
import json
import os
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import yaml

from caldera.problem import load_problem

SCRIPTS = Path(__file__).resolve().parents[1]/"break-testing"
PART, BOLTS = "max_stress (MPa)", "max_stress near bolts (MPa)"


@pytest.fixture
def script(monkeypatch):
    """Import a script of break-testing/ by its name."""
    monkeypatch.syspath_prepend(str(SCRIPTS))
    return importlib.import_module


# --------------------------------------------------------------------------------- the queue
@pytest.fixture
def queue(script, monkeypatch, tmp_path):
    """Run the queue with other jobs. Gives back what it has noted about every job."""
    overnight = script("overnight")

    def run(jobs, **settings):
        for name, value in {**dict(OUT=tmp_path/"overnight", JOBS=jobs, awake=lambda on: None, PROOF={}, AGAIN=()), **settings}.items():
            monkeypatch.setattr(overnight, name, value, raising=False)
        monkeypatch.setattr(sys, "argv", ["overnight.py"])
        overnight.main()
        return json.loads((tmp_path/"overnight"/"state.json").read_text(encoding="utf-8"))
    return run


def test_the_list_of_jobs_has_no_slip(script):
    """A slip of the pen here would only show after hours."""
    q, before = script("overnight"), set()
    for name, folder, args, fine, needs in q.JOBS:
        assert name not in before and set(needs) <= before and 0 in fine, name
        if args[0] == "-m":                                                    # caldera run problem.yaml ...
            assert (q.ROOT/args[1]/"__main__.py").is_file() and (q.ROOT/args[3]).is_file(), name
        else:
            assert folder != q.ROOT or (q.ROOT/args[0]).is_file(), name
        assert fine == (0,) or name in q.PROOF, name
        before.add(name)
    assert set(q.PROOF) | set(q.AGAIN) <= before


def test_a_crash_is_not_a_finished_piston(queue, tmp_path):
    """The designed piston ends with exit 1, because its closed oil gallery counts as a cavity. A crash ends with exit 1 too. Only a new summary tells them apart."""
    proof = tmp_path/"summary.json"
    works = f"import pathlib, sys; pathlib.Path(r'{proof}').write_text('new'); sys.exit(1)"
    finished = lambda code: queue([("piston", tmp_path, ["-c", code], (0, 1), [])], PROOF={"piston": proof})["piston"]["ok"]
    assert not finished("raise MemoryError")
    proof.write_text("from an older run")
    os.utime(proof, (1, 1))
    assert not finished("raise MemoryError")
    assert finished(works)


def test_a_table_is_made_again_at_every_start(queue, tmp_path):
    """A table that was made while a number was missing stayed like that, also after the failed job had been repeated."""
    write = lambda name: ["-c", f"open('{name}.txt', 'a').write('x')"]
    jobs = [("number", tmp_path, write("number"), (0,), []), ("table", tmp_path, write("table"), (0,), [])]
    for _ in range(2):
        queue(jobs, AGAIN=("table",))
    assert (tmp_path/"number.txt").read_text() == "x" and (tmp_path/"table.txt").read_text() == "xx"


def test_a_change_in_the_folder_of_a_job_opens_it_again(queue, tmp_path):
    """The piston has a folder with code of its own. The queue looked only at the code next to itself, so a job with changed code counted as done."""
    code, jobs = tmp_path/"caldera"/"heat.py", [("piston", tmp_path, ["-c", "open('runs.txt', 'a').write('x')"], (0,), [])]
    code.parent.mkdir()
    code.write_text("old")
    for _ in range(2):
        queue(jobs)
    assert (tmp_path/"runs.txt").read_text() == "x"
    code.write_text("new")
    queue(jobs)
    assert (tmp_path/"runs.txt").read_text() == "xx"


# ------------------------------------------------------------------------- old and new numbers
def test_a_number_is_only_used_again_if_the_same_code_has_found_it(script):
    """Numbers were recognised by verify.py alone. After a change in the solver the old ones would have passed as new."""
    f = script("folders")
    assert f.ours(dict(verifier=f.JUDGE, code=f.CODE)) and f.ours(dict(verifier=f.JUDGE))
    assert not f.ours(dict(verifier=f.JUDGE, code="other")) and not f.ours(dict(verifier=f.FIRST, code=f.CODE)) and not f.ours({}) and not {f.FIRST, f.SECOND} & {f.JUDGE}


def test_what_the_first_verifier_found_is_neither_skipped_nor_overwritten(script, monkeypatch, tmp_path):
    """robustness.py skipped every part that had a file, whoever had judged it."""
    study, judged = script("robustness"), []
    v = SimpleNamespace(limits=[], bounded=True, compliance={}, places=0, needed=1.0, stiffness_error=0.0, notes=[])
    part = SimpleNamespace(nodes=np.zeros((1, 3)), tets=np.zeros((1, 4), int), regions={}, mass=1.0)
    for name, value in dict(OUT=tmp_path/"break", NEW=tmp_path/"new", the_part=lambda name: (SimpleNamespace(load_cases={}), SimpleNamespace(exclude=1.0), part),
                            with_loads=lambda problem, loads: problem, results=lambda v: {}, verify=lambda *a, **k: judged.append(1) or v).items():
        monkeypatch.setattr(study, name, value, raising=False)
    old = tmp_path/"break"/"ours_as_made.json"
    old.parent.mkdir()
    old.write_text("{}")
    for _ in range(2):
        study.main("ours", ["as_made"])
    assert len(judged) == 1 and old.read_text() == "{}"


@pytest.fixture
def side_by_side(script, monkeypatch, tmp_path):
    """(store numbers as the scripts do, the last column of every row in the table of old and new numbers)"""
    module = script("old_and_new")
    for name, value in dict(OLD=tmp_path/"first", NUMBERS=tmp_path/"second", SECOND="first", ours=lambda v: v.get("verifier") == "second").items():
        monkeypatch.setattr(module, name, value, raising=False)

    def store(run, limits, mass=296.9, verifier=None, tilt=None, rising=None):
        """limits: name -> (value, met). With a tilt: what tilt_study.py writes, otherwise final_numbers.py."""
        out = dict(part="bracket", mass=mass, verifier=verifier or run, rising=rising or {})
        if tilt is None:
            file, out = tmp_path/run/"final"/"numbers.json", {"bracket": out | dict(limits=[dict(name=n, value=v, limit=706.0, met=ok) for n, (v, ok) in limits.items()])}
        else:
            file, out = tmp_path/run/"tilt"/f"bracket_{tilt:g}.json", out | dict(angle=tilt, stress=[(n, v, 706.0, ok) for n, (v, ok) in limits.items()])
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_text(json.dumps(out), encoding="utf-8")
    return store, lambda: [line.strip("| ").split(" | ")[-1] for line in module.tables().split("## Final")[1].splitlines() if line.startswith("| bracket")]


def test_the_table_leaves_out_the_numbers_of_any_other_verifier(side_by_side):
    store, verdicts = side_by_side
    for tilt in (None, 5.0):
        store("first", {PART: (690, True)}, tilt=tilt)
        store("second", {PART: (650, True)}, tilt=tilt, verifier="a third one")
    assert verdicts() == ["not calculated yet"]*2


def test_the_table_stops_when_a_tilt_was_calculated_for_another_part(side_by_side):
    store, verdicts = side_by_side
    store("first", {PART: (690, True)}, tilt=5.0)
    store("second", {PART: (650, True)}, tilt=5.0, mass=311.0)
    with pytest.raises(SystemExit, match="not the same part"):
        verdicts()


def test_less_than_one_percent_to_spare_is_marginal_and_no_change_is_hidden(side_by_side, script):
    """A stress of 699.5 of 706 MPa was called a pass. And a verdict that gets better has to stand out as much as one that gets worse."""
    store, verdicts = side_by_side
    for old, new, says in (((690, True), (700, True), "passes -> marginal"), ((700, True), (690, True), "marginal -> passes"), ((700, True), (707, False), "marginal -> misses"),
                           ((710, False), (690, True), "misses -> passes"), ((700, True), (701, True), "same"), ((698, True), (698.9, True), "same")):
        store("first", {PART: old})
        store("second", {PART: new})
        (row,) = verdicts()
        assert says in row and ("look closer" in row) == (new[0] < old[0])
    module = script("old_and_new")
    assert module.state((698.9, True, None), 706.0) == "passes" and module.state((699.0, True, None), 706.0) == "marginal" and module.state((500, False, 480), 706.0) == "misses"


def test_a_limit_on_the_stiffness_can_change_the_verdict_too(side_by_side, script):
    store, verdicts = side_by_side
    stiff = "max_compliance torsion (N mm)"
    store("first", {PART: (600, True), stiff: (650, True)})
    store("second", {PART: (600, True), stiff: (705, True)})
    assert verdicts() == ["same", "**passes -> marginal**"]


def test_the_new_density_is_not_another_part(side_by_side):
    store, verdicts = side_by_side
    store("first", {PART: (690, True)}, mass=98.1417)
    store("second", {PART: (690, True)}, mass=98.1417*2.796/2.81)
    assert verdicts() == ["same"]


def test_the_table_says_where_the_new_verifier_sees_less(side_by_side):
    """A limit that is no longer checked, a much lower stress and a stress that no longer rises: each can mean that something is overlooked now."""
    store, verdicts = side_by_side
    store("first", {PART: (690, False), BOLTS: (500, True)})
    store("second", {PART: (300, False)})
    lower, gone = verdicts()
    assert "look closer" in lower and "no longer checked" in gone
    store("first", {PART: (671, False)}, rising={PART: 560})
    store("second", {PART: (668, False)})
    assert "look closer" in verdicts()[0]
    store("second", {PART: (668, False)}, rising={PART: 560})
    assert verdicts() == ["same"]


def test_the_chart_only_takes_numbers_of_this_verifier_and_of_one_part(script, monkeypatch, tmp_path):
    chart = script("tilt_chart")
    monkeypatch.setattr(chart, "ours", lambda v: v.get("verifier") == "second", raising=False)

    def store(verifier, tilted=297.9):
        for file, out in {"final/numbers.json": {"ge_tilt5": dict(mass=297.9, verifier=verifier, limits=[dict(name=PART, value=650, limit=706, met=True)])},
                          "tilt/allowed_ge_tilt5.json": dict(mass=297.9, verifier=verifier, passes=5.0, fails=5.3),
                          "tilt/ge_tilt5_5.json": dict(mass=tilted, verifier=verifier, stress=[(PART, 700, 706, True)])}.items():
            (tmp_path/file).parent.mkdir(exist_ok=True)
            (tmp_path/file).write_text(json.dumps(out), encoding="utf-8")
        return chart.collect(tmp_path/"tilt", tmp_path/"final")
    assert [sorted(r["at"]) for r in store("second")] == [[0, 5]]
    assert store("a third one") == []
    with pytest.raises(SystemExit, match="ge_tilt5"):
        store("second", tilted=311.0)


def test_the_second_look_takes_the_load_as_the_tilt_study_tilted_it(script, monkeypatch, tmp_path):
    look = script("second_look")
    monkeypatch.setattr(look, "NUMBERS", tmp_path)
    problem = load_problem(yaml.safe_load((SCRIPTS.parent/"examples/ge_bracket_tilt5.yaml").read_text(encoding="utf-8")))       # as text: the mesh of the envelope is GE's and not in git
    way, turned = [0.6, 0.0, 0.8], [0.0, 0.6, 0.8]
    saved = dict(verifier=look.JUDGE, scan={"diagonal": {"direction": [0, 0, 1], "direction (bolts)": way}, "torsion": {"direction": turned}})
    (tmp_path/"tilt").mkdir()
    file = tmp_path/"tilt/ge_tilt5_5.json"
    file.write_text(json.dumps(saved), encoding="utf-8")
    straight, = problem.load_cases["diagonal"]
    load, = look.leaning(problem, "ge_tilt5", "diagonal (bolts)", 5).load_cases["diagonal (bolts)"]
    assert np.allclose(load.force, np.array(way)*np.linalg.norm(straight.force)) and load.region == straight.region
    moment, = look.leaning(problem, "ge_tilt5", "torsion", 5).load_cases["torsion"]
    assert np.allclose(moment.moment, np.array(turned)*np.linalg.norm(problem.load_cases["torsion"][0].moment)) and not np.any(moment.force)
    file.write_text(json.dumps(saved | dict(verifier="another one")), encoding="utf-8")
    with pytest.raises(SystemExit, match="another verifier"):
        look.leaning(problem, "ge_tilt5", "torsion", 5)


def test_the_study_of_the_upright_starts_from_the_loads_of_the_problem_file(monkeypatch):
    """It changes one estimate at a time. Without a change its formulas have to give the numbers that Dexter wrote into the file, to his rounding."""
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"break-testing"))
    study = importlib.import_module("gt3_study")
    p = load_problem(study.FILE)
    for case, rows in study.cases().items():
        for a, b in zip(p.load_cases[case], study.as_loads(rows), strict=True):
            assert a.region == b.region and np.allclose(a.force, b.force, atol=1) and np.allclose(a.moment, b.moment, atol=1000)
    assert len(study.variants()) == 21


def test_the_upright_for_grip_18_has_the_loads_that_dexter_checked(monkeypatch):
    """Dexter's numbers of 31 December for grip 1.8. The moments are in N mm about the middle of the bore, the totals in N m about the origin."""
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"break-testing"))
    study = importlib.import_module("gt3_study")
    p = load_problem(study.VERSIONS["grip18"][0])
    rows = study.cases(grip=1.8)
    both = study.as_loads(rows["cornering"], 0.7) + study.as_loads(rows["braking"], 0.7)
    middle = {"bearing": np.array([0, -0.038, 0]), "caliper": np.array([0.112, -0.006, 0])}
    total = lambda loads: (sum(a.force for a in loads), sum(np.cross(middle[a.region], a.force) + a.moment/1000 for a in loads))
    for case, loads in {**{k: study.as_loads(v) for k, v in rows.items()}, "cornering and braking at 70%": both}.items():
        for a, b in zip(total(p.load_cases[case]), total(loads), strict=True):
            assert np.allclose(a, b, atol=1.5), case
    force, moment = total(p.load_cases["cornering"])
    assert np.allclose(force, [0, -12965, 7203], atol=1) and np.allclose(moment, [-4084, 0, 389], atol=1)
    force, moment = total(p.load_cases["braking"])
    assert np.allclose(force, [-11746, 0, 6525], atol=1) and np.allclose(moment, [294, 3993, 529], atol=1)
    assert np.allclose(total(p.load_cases["inner"])[0], [0, 312, 174], atol=1)
    old = load_problem(study.FILE)
    assert all(np.array_equal(a.force, b.force) and np.array_equal(a.moment, b.moment) for a, b in zip(p.load_cases["kerb"], old.load_cases["kerb"], strict=True))
    assert p.constraints == old.constraints and "1.8" in " ".join(p.about["estimates"]) and "shot peened" in p.about["made_by"]
