"""
Where the scripts in this folder read finished parts and write new numbers.

RESULTS holds the finished parts and is not in the repository. A git worktree in results/worktrees has none of its own and uses that of the main folder.
NUMBERS holds what the second frozen verifier finds. The numbers of the first one stay in RESULTS/final and RESULTS/tilt, to be compared with (old_and_new.py).
"""
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT.parents[1] if ROOT.parent.name == "worktrees" else ROOT/"results"
NUMBERS = RESULTS/"verifier-2"


def _fingerprint(*files):
    h = hashlib.sha256()
    for file in files:
        h.update(file.read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()[:12]


FIRST = "9ca5e5a6d5b5"                                      # the first frozen verifier
JUDGE = _fingerprint(ROOT/"caldera"/"verify.py")            # which verifier is here now, to the letter
CODE = _fingerprint(*sorted(f for f in ROOT.glob("caldera/*.py") if f.stem not in ("report", "__main__")))         # all code that can change a number


def ours(found):
    """Has the code that is here now found this number? Numbers without a `code` are from the first three hours of 27 December 2026, before it was kept."""
    return found.get("verifier") == JUDGE and found.get("code", CODE) == CODE
