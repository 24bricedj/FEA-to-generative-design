"""
Where the scripts in this folder read finished parts and write new numbers.

RESULTS holds the finished parts and is not in the repository. A git worktree in results/worktrees has none of its own and uses that of the main folder.
NUMBERS holds what the second frozen verifier finds. The numbers of the first one stay in RESULTS/final and RESULTS/tilt, to be compared with (old_and_new.py).
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT.parents[1] if ROOT.parent.name == "worktrees" else ROOT/"results"
NUMBERS = RESULTS/"verifier-2"
