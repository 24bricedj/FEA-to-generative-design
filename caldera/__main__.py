"""
The command line.

    caldera check   problem.yaml            is the problem complete, and possible at all? (seconds)
    caldera preview problem.yaml            a coarse design, not verified
    caldera run     problem.yaml            the finished, verified part
    caldera verify  part.stl problem.yaml   judge a part that was made elsewhere
    caldera fill    part.stl problem.yaml   before printing: fill the flat pits of a finished part. Verify it again afterwards

Exit code: 0 everything is fine, 1 a finished part misses a limit or a printing check, or a pit could not be filled,
2 the problem could not be solved, with the reason.
"""
import argparse
import sys

from . import __version__
from .pipeline import KNOWN, check, fill, run, verify_stl


def main(argv=None):
    """The command line. Returns the exit code: 0 if everything passes, 1 if a part came out but misses a limit
    or a check, 2 if the program could not go on."""
    ap = argparse.ArgumentParser(prog="caldera", description=__doc__.split("\n\n")[0].strip() + "\n\n" + "\n\n".join(__doc__.split("\n\n")[1:]),
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=f"caldera {__version__}")
    sub = ap.add_subparsers(dest="command", required=True, metavar="command")
    for name, text in (("check", "validate a problem file and show what was understood"), ("preview", "a coarse design in a fraction of the time, not verified"),
                       ("run", "problem file -> finished, verified part"), ("verify", "judge an STL by the loads and limits of a problem file"),
                       ("fill", "fill the flat pits of a finished part, before it is printed; `run` never does this")):
        p = sub.add_parser(name, help=text, description=text)
        if name in ("verify", "fill"):
            p.add_argument("stl", help="closed surface, in the same coordinates as the geometry file")
        p.add_argument("problem", help="problem file (.yaml)")
        if name != "check":
            p.add_argument("-o", "--out", help="results folder (default: results/<name>)")
        if name in ("run", "preview"):
            p.add_argument("--frames", action="store_true", help="save every step of the optimizer in the results folder, for a film (default: off)")
        if name == "run":
            p.add_argument("--design", metavar="RHO.npy", help="a density that exists already, one number per element of the mesh: it is made into a verified part and not optimized")
            p.add_argument("--rounds", type=int, default=4, help="corrections after a missed limit; the last two only add material to the best part (default: %(default)s)")
    a = ap.parse_args(argv)
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(line_buffering=True)            # so a log file grows while a long run works
    try:
        if a.command == "check":
            check(a.problem)
            return 0
        if a.command == "preview":
            run(a.problem, a.out, preview=True, frames=a.frames)
            return 0
        if a.command == "fill":
            return 0 if fill(a.problem, a.stl, a.out)[2] else 1
        r = run(a.problem, a.out, rounds=a.rounds, design=a.design, frames=a.frames) if a.command == "run" else verify_stl(a.problem, a.stl, a.out)
        return 0 if r.ok else 1
    except KNOWN as err:
        print(f"\ncaldera cannot go on: {err}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
