# CALDERA

A problem file and a design space go in, a closed and checked part comes out. Read the top of STATUS.md first, nothing else until you need it.

## Commands (Windows, from the project folder)
- Fast tests: `.venv/Scripts/python -m pytest -n 8 -q`. One file: `.venv/Scripts/python -m pytest tests/test_x.py -q`
- Slow tests, only when asked: add `-m slow`
- A part: `.venv/Scripts/python -m caldera run examples/engine_mount.yaml`
- Long calculations: `.venv/Scripts/python break-testing/overnight.py`

## Rules without exceptions
- Never merge a pull request and never push to `main`.
- `caldera/verify.py` is frozen. A change needs Dexter's yes, and then all final numbers are calculated again.
- GE and SimJEB files, and shapes made from them, never go into git.
- Never loosen a check, a tolerance or a reference value to make something pass.
- When a check changes, every published number that came from it is calculated again before it is merged.
- Every number says what it is: calculated, not tested. Report failures first.
- The coupled heat gradient, fatigue and contact are derived by Dexter by hand before anything is built.

## How to work
- Run only the tests of the files you touched. Run the full fast suite once, at the end. Do not run passing tests again.
- A calculation longer than 20 minutes goes into the queue script in its own window, not into a background shell. Do not check on it.
- One heavy calculation at a time. A check can need 26 of the 31 GB of memory.
- The scripts in `break-testing/` read `caldera/` live. New code goes into a git worktree while they run.
- Keep command output short: the last 40 lines, or only the lines that matter.
- No subagents unless Dexter asks.
- STATUS.md stays under 120 lines. Old findings go to docs/HISTORY.md.
- New math gets a question in LEARNING.md and its solution in LEARNING_SOLUTIONS.md.
- If a decision is Dexter's, write it down, do the rest, and go on.
