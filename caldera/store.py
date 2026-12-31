"""
Saved results, so that a long run can go on where it stopped.

Arrays go into an .npz file as they are. Everything around them (dataclasses, dicts, lists,
numbers, text) becomes one JSON text in the same file. Python's pickle would do all this in
one line, but opening a pickle runs whatever code somebody put into it.
"""
import json
import os
from dataclasses import fields, is_dataclass
from pathlib import Path

import numpy as np

from .heat_check import HeatCheck
from .optimize import Design
from .part import Part
from .regions import Region
from .surface import Repair
from .verify import Check, Verification

CLASSES = {c.__name__: c for c in (Design, Part, Region, Repair, Check, Verification, HeatCheck)}
SKIP = {"shape"}                     # the grid of Part.shape: 300 MB, and only needed while the part is made


def _pack(x, arrays):
    if isinstance(x, np.ndarray):
        arrays.append(x)
        return {"@array": len(arrays) - 1}
    if is_dataclass(x):
        return {"@class": type(x).__name__, "fields": {f.name: _pack(getattr(x, f.name), arrays) for f in fields(x) if f.name not in SKIP}}
    if isinstance(x, dict):
        return {"@dict": [[_pack(k, arrays), _pack(v, arrays)] for k, v in x.items()]}
    if isinstance(x, tuple):
        return {"@tuple": [_pack(v, arrays) for v in x]}
    if isinstance(x, list):
        return [_pack(v, arrays) for v in x]
    return x.item() if isinstance(x, np.generic) else x


def _unpack(x, arrays):
    if isinstance(x, list):
        return [_unpack(v, arrays) for v in x]
    if not isinstance(x, dict):
        return x
    (kind, value), *more = x.items()
    if kind == "@array":
        return arrays[value]
    if kind == "@tuple":
        return tuple(_unpack(v, arrays) for v in value)
    if kind == "@class":
        saved, now = more[0][1], CLASSES[value]
        if set(saved) != {f.name for f in fields(now)} - SKIP:                # a default for a missing field would hide that nothing was saved
            raise KeyError(value)
        return now(**{k: _unpack(v, arrays) for k, v in saved.items()})
    return {_unpack(k, arrays): _unpack(v, arrays) for k, v in value}


def save(path, key, value):
    """Write `value` to a file. `key` says which problem it belongs to."""
    arrays, tmp = [], Path(str(path) + ".tmp.npz")
    text = json.dumps(_pack(value, arrays))
    np.savez(tmp, key=key, text=text, **{f"a{i}": a for i, a in enumerate(arrays)})
    os.replace(tmp, path)                       # a crash while writing must not leave half a file


def load(path, key):
    """The saved value, or None if there is none, if it belongs to another problem, or if a
    version of the package wrote it whose classes had other fields."""
    if not Path(path).exists():
        return None
    with np.load(path) as f:                    # allow_pickle stays off
        if str(f["key"]) != key:
            return None
        arrays = [f[f"a{i}"] for i in range(len(f.files) - 2)]
        try:
            return _unpack(json.loads(str(f["text"])), arrays)
        except (TypeError, KeyError):
            return None
