"""
Which 10 of SimJEB's other designs are checked. The rule was written down and committed before any result was seen.

All designs but the winner (566), sorted by their published mass, are cut into 10 groups of 38. The middle one of each group
(the 19th, counted from 0) is taken. No design is left out or exchanged because of what happens to it: one that cannot be
checked is reported as such.
"""
import csv
from pathlib import Path

TABLE = Path(__file__).resolve().parents[1]/"phase8-ge-benchmark"/"data"/"all_bracket_metadata.csv"


def chosen(table=TABLE):
    with open(table, newline="", encoding="utf-8") as f:
        rows = [r for r in csv.DictReader(f) if r["id"] != "566"]
    rows.sort(key=lambda r: (float(r["mass"]), int(r["id"])))
    assert len(rows) == 380
    return [rows[38*k + 19] for k in range(10)]


if __name__ == "__main__":
    for r in chosen():
        print(r["id"], r["category"], f"{1000*float(r['mass']):.0f} g")
