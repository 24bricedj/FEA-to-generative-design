"""
One film from start to end: its surfaces, all pictures, and both mp4 files. For the queue (break-testing/overnight.py), because a film takes about half an hour.

    .venv/Scripts/python films/make.py plate_grows                everything
    .venv/Scripts/python films/make.py plate_grows --look 0,150   only prepare it and render these pictures, to look at
    add --ready if the surfaces are there already, and --wide for 1920 x 1080 without words

Blender: winget install BlenderFoundation.Blender
"""
import argparse
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from scenes import CONTENT, FILMS, OUT                           # noqa: E402


def blender():
    found = sorted(Path(os.environ.get("ProgramFiles", "C:/Program Files")).glob("Blender Foundation/Blender*/blender.exe"))
    if not found:
        raise SystemExit("Blender is not installed. winget install BlenderFoundation.Blender")
    return str(found[-1])


def main():
    p = argparse.ArgumentParser()
    p.add_argument("film", choices=FILMS)
    p.add_argument("--look")
    p.add_argument("--ready", action="store_true")
    p.add_argument("--wide", action="store_true")
    a = p.parse_args()
    if not a.ready:
        FILMS[a.film]()
    clips = [CONTENT/"clips"/f"{a.film}{k}.mp4" for k in (("_wide",) if a.wide else ("", "_text"))]
    if not a.look:
        for c in clips:
            c.unlink(missing_ok=True)
    # --python-exit-code: otherwise Blender ends with 0 when the script has failed
    subprocess.run([blender(), "-b", "--python-exit-code", "1", "-P", str(HERE/"film.py"), "--", str(OUT/a.film), *(["--test", a.look] if a.look else []), *["--wide"]*a.wide], check=True)
    if not a.look:
        for c in clips:
            print(f"{c}: {c.stat().st_size/1e6:.1f} MB")


if __name__ == "__main__":
    main()
