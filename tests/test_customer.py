"""What a customer sees: the blank problem file with its questions, and the report on two sheets."""
import html
import json

import pytest
import yaml
from test_problem import GOOD

from caldera.__main__ import main
from caldera.customer import new, read_result, write_customer_report
from caldera.problem import ProblemError, load_problem

ABOUT = {"customer": "Example Ltd", "loads_from": "J. Doe, hand calculation of 2 May", "estimates": ["grip 1.5", "height of the centre of gravity"], "load_cycles": "2 million", "made_by": "laser printing"}


def result(folder, ok=True, about=ABOUT, **changes):
    """A results folder as `caldera run` leaves it, with numbers that are easy to find again."""
    folder.mkdir(parents=True, exist_ok=True)
    problem = {**GOOD, **({"about": about} if about else {})}
    top = 641.5 if ok else 733.25
    s = dict(name="test bracket", ok=ok, preview=False, verified=True, mass_g=123.456, created="2026-12-31T12:00:00", problem_file="p.yaml", caldera="0.1.0", notes=[],
             printing=[dict(check="one piece", found="yes", ok=True)], part=dict(thinnest_wall=2.25, size=[10.0, 20.0, 30.0]),
             peak_stress=dict(at_most=top, computed=600.0, bounded=True, checks=[dict(case="up", upper=top, limit=689.476, zone=""), dict(case="twist", upper=200.5, limit=689.476, zone="")]),
             limits=[dict(name="max_stress (MPa)", value=top, limit=689.476, met=ok)], displacement=[])
    s.update(changes)
    (folder/"summary.json").write_text(json.dumps(s), encoding="utf-8")
    (folder/"report.html").write_text('<img src="data:image/png;base64,AAAA"><img src="data:image/png;base64,BBBB"><img src="data:image/png;base64,CCCC">'
                                      f"<details><summary>The problem file</summary><pre>{html.escape(yaml.safe_dump(problem))}</pre></details>", encoding="utf-8")
    return folder


def page(folder, **options):
    return write_customer_report(folder, **options).read_text(encoding="utf-8")


def test_a_new_file_asks_everything_and_check_names_every_blank(tmp_path, capsys):
    path = new("rear bracket", tmp_path)
    text = path.read_text(encoding="utf-8")
    assert path.name == "rear_bracket.yaml" and yaml.safe_load(text)["name"] == "rear bracket"
    blanks = text.count("???") - sum(line.lstrip().startswith("#") and "???" in line for line in text.splitlines())
    with pytest.raises(ProblemError) as err:
        load_problem(path)
    said = str(err.value)
    assert f"{blanks} blanks" in said and blanks >= 10
    for where in ("geometry.file", "material.name", "material.yield", "supports[0].fix", "load_cases.first load[0].force", "constraints.max_stress", "about.loads_from", "about.load_cycles"):
        assert where in said
    assert main(["check", str(path)]) == 2 and "geometry.file" in capsys.readouterr().err
    with pytest.raises(ProblemError, match="exists already"):
        new("rear bracket", tmp_path)


def test_one_blank_left_is_named_alone(tmp_path):
    p = {**GOOD, "about": {**ABOUT, "load_cycles": "???"}}
    (tmp_path/"p.yaml").write_text(yaml.safe_dump(p))
    with pytest.raises(ProblemError, match="1 blank .*about.load_cycles"):
        load_problem(tmp_path/"p.yaml")
    with pytest.raises(ProblemError, match="2 blanks .*material.E, about.load_cycles"):         # rubbed out, but not answered
        load_problem({**p, "material": {**GOOD["material"], "E": None}})


def test_a_filled_file_works_and_the_about_block_is_kept(tmp_path):
    p = load_problem({**GOOD, "about": ABOUT})
    assert p.about["estimates"] == ABOUT["estimates"] and load_problem(GOOD).about == {}
    with pytest.raises(ProblemError, match="about: unknown key"):
        load_problem({**GOOD, "about": {"colour": "red"}})


def test_every_number_of_the_report_is_in_the_result_files(tmp_path):
    text = page(result(tmp_path/"r"))
    for wanted in ("PASSES", "123.5 g", "641.5", "689.5", "200.5", "J. Doe, hand calculation of 2 May", "grip 1.5", "height of the centre of gravity", "2 million", "35,586", "calculated, not tested"):
        assert wanted in text, wanted
    for missing in ("Fatigue", "Bolt preload", "Contact", "Buckling", "Vibration"):
        assert missing in text
    assert "DOES NOT PASS" not in text


def test_a_miss_is_as_large_as_a_pass_and_says_which(tmp_path):
    good, bad = page(result(tmp_path/"a")), page(result(tmp_path/"b", ok=False))
    assert "DOES NOT PASS" in bad and "733.3" in bad and "max_stress" not in bad.split("</header>")[0]
    banner = lambda text: text.split('class="verdict ')[1].split('"')[0]
    assert banner(good) == "pass" and banner(bad) == "miss"
    assert "highest stress" in bad.split("</header>")[0]


def test_other_ways_to_fail_are_told_too(tmp_path):
    hole = page(result(tmp_path/"a", ok=False, limits=[dict(name="max_stress (MPa)", value=95.27, limit=96.0, met=True)], printing=[dict(check="no closed cavities", found="1", ok=False)]))
    assert "DOES NOT PASS" in hole and "no closed cavities" in hole.split("</header>")[0]
    open_end = page(result(tmp_path/"b", ok=False, peak_stress=dict(at_most=640.0, computed=600.0, bounded=False, checks=[dict(case="up", upper=640.0, limit=689.476, zone="")])))
    assert "no upper bound" in open_end.split("</header>")[0]
    assert "NOT CHECKED" in page(result(tmp_path/"c", preview=True, verified=False, ok=False))


def test_without_an_about_block_the_report_says_that_nobody_stands_behind_the_loads(tmp_path):
    folder = result(tmp_path/"r", about=None)
    text = page(folder)
    assert "Nobody is named" in text and "No list of estimates" in text
    (tmp_path/"later.yaml").write_text(yaml.safe_dump({**GOOD, "about": ABOUT}))
    assert "J. Doe" in page(folder, about=tmp_path/"later.yaml")
    other = {**GOOD, "about": ABOUT, "load_cases": {"up": [{"region": "pin", "force": [0, 1, 0]}]}}
    (tmp_path/"other.yaml").write_text(yaml.safe_dump(other))
    with pytest.raises(ProblemError, match="other loads"):                      # nobody may sign for loads that were not calculated
        page(folder, about=tmp_path/"other.yaml")


def test_a_folder_without_results_is_explained(tmp_path, capsys):
    with pytest.raises(ProblemError, match="summary.json"):
        read_result(tmp_path)
    assert main(["report", str(tmp_path)]) == 2
    assert main(["report", str(result(tmp_path/"r"))]) == 0 and (tmp_path/"r"/"customer.html").exists()


def test_the_verdict_itself_says_that_it_rests_on_estimates(tmp_path):
    """Nobody should have to turn the page for that."""
    def top(name, **options):
        text = page(result(tmp_path/name, **options))
        return text[text.index('class="verdict'):text.index("</header>")]
    assert "rests on 2 estimates" in top("two") and "rests on 2 estimates" in top("miss", ok=False)
    assert "rests on 1 estimate," in top("one", about={**ABOUT, "estimates": ["grip 1.5"]})
    assert "estimate" not in top("none", about={**ABOUT, "estimates": []})
    assert "no list of estimates" in top("unknown", about=None)
