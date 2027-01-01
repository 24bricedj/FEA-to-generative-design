"""
The problem file: what the user writes, checked and converted to mm, N, MPa, g.

A minimal file:

    geometry: {file: part.step, mesh_size: 2.5}
    material: {name: Ti-6Al-4V, E: 113.8 GPa, nu: 0.342, density: 4.43 g/cm^3, yield: 827}
    regions:
      bolts: {cylinder: {axis: z, radius: 5.2, centers: [[0, 0], [74, 0]]}}
      pin:   {group: pin}
    keep: [bolts, {around: pin, thickness: 4}]
    supports: [{region: bolts, fix: xyz}]
    load_cases:
      vertical: [{region: pin, force: [0, 0, 8000 lbf]}]
    objective: mass
    constraints: {max_stress: 700}

Any number may carry its own unit ("8000 lbf"). Bare numbers use the `units` block, which
defaults to mm, N, MPa. Everything that can be checked without a mesh is checked here, and
each error names the place in the file and, where it can, the fix.
"""
import difflib
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .geometry import CAD


class ProblemError(ValueError):
    """Something in the problem file is missing, misspelled or impossible."""


# ----------------------------------------------------------------------------- units
IN, LBF, LB = 25.4, 4.4482216152605, 453.59237            # mm, N, g
UNITS = {
    "length": {"mm": 1, "cm": 10, "m": 1000, "um": 1e-3, "in": IN, "inch": IN, "ft": 12*IN},
    "force": {"N": 1, "kN": 1e3, "MN": 1e6, "lbf": LBF, "kip": 1e3*LBF, "kgf": 9.80665},
    "stress": {"MPa": 1, "Pa": 1e-6, "kPa": 1e-3, "GPa": 1e3, "bar": 0.1, "N/mm^2": 1,
               "psi": LBF/IN**2, "ksi": 1e3*LBF/IN**2, "Msi": 1e6*LBF/IN**2},
    "density": {"g/mm^3": 1, "g/cm^3": 1e-3, "g/cc": 1e-3, "kg/m^3": 1e-6, "lb/in^3": LB/IN**3},
    "mass": {"g": 1, "kg": 1e3, "mg": 1e-3, "lb": LB, "oz": LB/16},
    "acceleration": {"m/s^2": 1, "m/s2": 1, "km/s^2": 1e3, "mm/s^2": 1e-3, "g": 9.80665},
    "area": {"mm^2": 1, "cm^2": 100, "m^2": 1e6, "in^2": IN**2},
    "volume": {"mm^3": 1, "cm^3": 1e3, "cc": 1e3, "m^3": 1e9, "in^3": IN**3},
    # heat: mm, mW and degrees C. One W/(m K) is one mW/(mm K)
    "temperature": {"°C": 1, "degC": 1, "K": 1, "°F": 5/9, "degF": 5/9},                  # the size of a degree; _Reader.temperature moves the zero
    "conductivity": {"W/(m K)": 1, "W/m/K": 1, "W/(cm K)": 100, "W/(mm K)": 1e3},
    "convection": {"W/(m^2 K)": 1e-3, "W/m^2/K": 1e-3, "W/(cm^2 K)": 10, "W/(mm^2 K)": 1e3},
    "heat flux": {"W/m^2": 1e-3, "kW/m^2": 1, "MW/m^2": 1e3, "W/cm^2": 10, "W/mm^2": 1e3},
    "expansion": {"1/K": 1, "/K": 1, "1/°C": 1, "/°C": 1, "1/°F": 1.8, "/°F": 1.8, "um/(m K)": 1e-6, "um/m/K": 1e-6, "ppm/K": 1e-6},
}
SI = {"convection": 1e-3, "heat flux": 1e-3}               # bare numbers of heat are in W and m, as in tables, whatever the units block says
UNITS["moment"] = {f"{f}*{d}": a*b for f, a in UNITS["force"].items() for d, b in UNITS["length"].items()}
UNITS["energy"] = {**UNITS["moment"], "J": 1e3, "mJ": 1.0, "kJ": 1e6}


def _find_unit(unit, kind):
    """The factor that converts `unit` to the internal one, or None."""
    u = unit.strip().replace("·", "*").replace(" ", "").replace("²", "^2").replace("³", "^3").replace("**", "^")
    if kind in ("moment", "energy"):
        u = u.replace("-", "*")                                # lbf-in
        if u not in UNITS[kind] and u.count("*") == 1:
            u = "*".join(reversed(u.split("*")))               # in-lbf
    if kind in ("temperature", "conductivity", "convection", "heat flux", "expansion"):
        # W/(m K), W/(m*K), W/mK, W/m-K and W/m-°C are the same. There are two characters for micro
        plain = lambda name: re.sub(r"[()*\-° ]", "", name).replace("C", "K").replace("µ", "u").replace("\u03bc", "u")
        return {plain(name): factor for name, factor in UNITS[kind].items()}.get(plain(u))
    return UNITS[kind].get(u)


def quantity(value, kind, where, default=1.0):
    """A number with an optional unit -> a float in mm, N, MPa, g.

    `default` is the factor for bare numbers, from the `units` block."""
    if isinstance(value, bool) or not isinstance(value, (int, float, str)):
        raise ProblemError(f"{where}: expected a number like 12.5 or a text like '12.5 {next(iter(UNITS[kind]))}', "
                           f"got {value!r}")
    if not isinstance(value, str):
        return float(value)*default
    m = re.fullmatch(r"\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(.*?)\s*", value)
    if not m:
        raise ProblemError(f"{where}: cannot read {value!r} as a number with a unit")
    number, unit = float(m[1]), m[2]
    if not unit:
        return number*default
    factor = _find_unit(unit, kind)
    if factor is None:
        raise ProblemError(f"{where}: {unit!r} is not a unit of {kind} that I know. "
                           f"Use one of: {', '.join(list(UNITS[kind])[:12])}")
    return number*factor


# --------------------------------------------------------------- what a problem is made of
@dataclass
class Material:
    name: str
    E: float                     # MPa
    nu: float
    density: float               # g/mm^3
    yield_stress: float = None   # MPa
    # Only heat needs these two. They are not in the text of a material, because saved steps and rounds are found by that text, and
    # those without heat must still be found. With heat, optimize.fingerprint adds them.
    conductivity: float = field(default=None, repr=False)      # W/(m K) = mW/(mm K)
    expansion: float = field(default=None, repr=False)         # 1/K


# At room temperature, with a source for every value in materials/README.md. The yield stress is a minimum (A or S basis) for plate up to 2 in, not a typical
# value. Thicker plate is weaker, and a printed, cast or forged part is another material: a real part should use its supplier's data sheet.
MATERIALS = {
    "Ti-6Al-4V": Material("Ti-6Al-4V", 113_800, 0.342, 4.43e-3, 827, 6.7, 9.0e-6),
    "6061-T6": Material("6061-T6", 68_900, 0.33, 2.70e-3, 241, 167, 23.4e-6),
    "7075-T6": Material("7075-T6", 71_700, 0.33, 2.796e-3, 462, 130, 23.6e-6),
}


@dataclass
class Geometry:
    file: Path
    mesh_size: float = None      # mm; needed when the file is CAD or a surface
    scale: float = 1.0           # unit of a file that does not say its own (STL, meshes) -> mm
    refine: list = field(default_factory=list)     # [Refine]
    cut: list = field(default_factory=list)        # [(name, shape)] void zones to cut out of a CAD file


@dataclass
class Refine:
    region: str
    size: float                  # element size at the region
    distance: float              # keep that size this far out ...
    until: float                 # ... and be back at mesh_size here


@dataclass
class Zone:
    """Part of the volume: elements around a region, a mesh group, or a shape. A thickness
    of 0 refuses the solid layer that a support gets by default (see model.build_model)."""
    region: str = None
    thickness: float = None
    selector: dict = None


@dataclass
class Support:
    region: str
    axes: tuple                  # which of 0, 1, 2 (x, y, z) are held
    joint: str = "rigid"         # rigid: every point of the surface. ball: only its mean, so the surface can turn


@dataclass
class Load:
    region: str
    force: np.ndarray
    moment: np.ndarray
    pressure: float = 0.0
    spread: str = "area"         # area, equal or bearing


ABSOLUTE_ZERO = -273.15          # degrees C


@dataclass
class HeatSurface:
    """What happens to the heat on one region: its temperature is held, or a flux goes in, or a fluid touches it."""
    region: str
    temperature: float = None    # degrees C
    flux: float = None           # mW/mm^2, into the part
    convection: float = None     # the coefficient h, mW/(mm^2 K)
    fluid: float = None          # its temperature, degrees C


@dataclass
class Heat:
    surfaces: list               # [HeatSurface]; all other surfaces are insulated
    reference: float = 20.0      # degrees C: at this temperature the part has no thermal stress
    hot: list = field(default_factory=list)        # names of the load cases in which the part has this heat. In the others it is cold

    @property
    def given(self):
        """Every temperature that the file gives a surface or a fluid. Without cooling fluxes, nothing gets colder than the lowest one."""
        return [t for s in self.surfaces for t in (s.temperature, s.fluid) if t is not None]

    @property
    def held(self):
        """The temperatures at which surfaces are held. No part stays below the warmest of them. A fluid is no such floor: it may be a hot gas."""
        return [s.temperature for s in self.surfaces if s.temperature is not None]

    @property
    def zero(self):
        """Where a temperature is counted from when it is compared with a limit, in degrees C, because 0 °C is no zero: the coldest one that is given. A cooling flux can make a part
        colder than that, and then it is absolute zero."""
        return ABSOLUTE_ZERO if not self.given or any((s.flux or 0) < 0 for s in self.surfaces) else min(self.given)


@dataclass
class DisplacementLimit:
    region: str
    limit: float
    case: str = None             # None: every load case
    direction: np.ndarray = None # None: the size of the displacement, whatever its direction


@dataclass
class Constraints:
    max_stress: float = None
    margin: float = 0.0                # share of max_stress, and of the limits near joints, that the design does not use
    max_volume: float = None           # mm^3 (max_mass is converted with the density)
    volume_fraction: float = None      # of the whole design space
    max_compliance: dict = field(default_factory=dict)       # load case -> N mm
    max_displacement: list = field(default_factory=list)     # [DisplacementLimit]
    max_overhang: float = None         # mm^2 of undersides that need support in the build direction (overhang.py)
    max_temperature: float = field(default=None, repr=False)     # degrees C, anywhere. Out of the text for the same reason as in Material


@dataclass
class JointRule:
    region: str
    within: float
    max_stress: float


@dataclass
class StressRule:
    """Where stress is measured. Right next to a rigid support or a load patch the model
    is singular: the finer the mesh, the higher the number. `exclude` leaves that zone out,
    but only where the material is kept solid, or the optimizer would hide stress in it."""
    exclude: float = None              # mm from any support or load region
    joints: list = field(default_factory=list)               # [JointRule]


@dataclass
class Manufacturing:
    """What the printer can do. A length of None means no limit was given."""
    min_wall: float = None             # mm: thinner walls and rods are thickened to this
    min_gap: float = None              # mm: narrower holes and gaps are closed; None: twice min_wall,
                                       # or one element (they trap powder, and stress peaks in them)
    build_direction: np.ndarray = None


@dataclass
class Settings:
    """How to optimize. The defaults are the values Phase 10 settled on, except `move`: it used
    0.05, but now that every step is checked (mma.GCMMA) 0.1 is safe and quicker."""
    filter_radius: float = None        # mm; None: 3 element sizes
    max_iterations: int = 200
    move: float = 0.1                  # largest change of the physical density per iteration
    beta_max: float = 8.0              # finding 6: 16 oscillates on stress problems
    tolerance: float = 0.01            # stop when no density changes more than this
    penalty: float = 3.0
    relaxation: float = 0.5
    p_norm: float = 8.0
    solver: str = "auto"               # auto, direct or multigrid
    part_mesh_size: float = None       # mm, elements of the finished part; None: see part.part_size
    void_conductivity: float = 1e-6    # what empty elements conduct, as a share of the material. Only with heat


@dataclass
class Problem:
    """A checked problem file, all in mm, N, MPa and g."""
    name: str
    geometry: Geometry
    material: Material
    regions: dict
    supports: list
    load_cases: dict
    objective: str                     # "mass" or "compliance"
    constraints: Constraints
    keep: list = field(default_factory=list)
    void: list = field(default_factory=list)
    stress: StressRule = field(default_factory=StressRule)
    manufacturing: Manufacturing = field(default_factory=Manufacturing)
    settings: Settings = field(default_factory=Settings)
    source: Path = None
    heat: Heat = None                  # None: the problem has no heat
    about: dict = field(default_factory=dict)              # who stands behind the numbers, for the customer's report. Nothing is calculated with it
    acceleration: dict = field(default_factory=dict)       # load case -> m/s^2 of the whole part. Only the check knows it (heat_check), see refuse_acceleration


def refuse_acceleration(problem, who):
    """Stop with a sentence if one of the load cases accelerates the part, and `who` does not know that."""
    case = next((c for c in problem.load_cases if c in problem.acceleration), None)
    if case:
        raise ProblemError(f"load_cases.{case} has an acceleration, and {who}. Without a word the load would be missing. "
                           "Only the check of a finished part with a heat block knows it (heat_check)")


# ---------------------------------------------------------------------------- checking
def _hint(word, options):
    close = difflib.get_close_matches(str(word), [str(o) for o in options], n=1, cutoff=0.5)
    return f"; did you mean {close[0]!r}?" if close else f". Known: {', '.join(map(str, options))}"


def _table(d, where, required=(), optional=()):
    """`d` must be a mapping with these keys and no others."""
    if not isinstance(d, dict):
        raise ProblemError(f"{where}: expected 'key: value' pairs, got {d!r}")
    known = list(required) + list(optional)
    for k in d:
        if k not in known:
            raise ProblemError(f"{where}: unknown key {k!r}{_hint(k, known)}")
    for k in required:
        if d.get(k) is None:
            raise ProblemError(f"{where}: {k} is missing")
    return d


def _list(v, where):
    """A list, or a single item where a list of one is meant."""
    if v is None or v == [] or v == {}:
        raise ProblemError(f"{where} is empty")
    return v if isinstance(v, list) else [v]


def _choice(v, options, where):
    if v not in options:
        raise ProblemError(f"{where}: {v!r} is not an option{_hint(v, options)}")
    return v


def _positive(x, where):
    if not np.isfinite(x) or x <= 0:
        raise ProblemError(f"{where} must be positive, got {x:g}")
    return x


def blanks(value, where=""):
    """The places of a problem file that still have the ??? of `caldera new`, or nothing at all behind their name, as readable paths. A whole block may stay empty."""
    inside = value.items() if isinstance(value, dict) else enumerate(value) if isinstance(value, list) else ()
    here = lambda k: f"{where}[{k}]" if isinstance(value, list) else f"{where}.{k}" if where else str(k)
    return [where] if isinstance(value, str) and "???" in value or value is None and where.strip("abcdefghijklmnopqrstuvwxyz_") else [b for k, v in inside for b in blanks(v, here(k))]


class _Reader:
    """Reads one problem; holds the unit defaults and the names defined so far."""

    def __init__(self, raw, folder):
        self.raw, self.folder = raw, folder
        self.unit = {k: SI.get(k, 1.0) for k in UNITS}
        self.regions, self.cases, self.acceleration = {}, {}, {}

    # -- small converters
    def q(self, value, kind, where):
        return quantity(value, kind, where, self.unit[kind])

    def pos(self, value, kind, where):
        return _positive(self.q(value, kind, where), where)

    def vec(self, value, kind, where):
        if not isinstance(value, list) or len(value) != 3:
            raise ProblemError(f"{where} needs three numbers [x, y, z], got {value!r}")
        return np.array([self.q(v, kind, where) for v in value])

    def axis(self, value, where):
        from .regions import RegionError, direction
        try:
            return direction(value)
        except RegionError as err:
            raise ProblemError(f"{where}: {err}") from err

    def region(self, name, where):
        if name not in self.regions:
            raise ProblemError(f"{where}: region {name!r} is not defined{_hint(name, self.regions)}")
        return name

    # -- the blocks
    def units(self):
        """What bare numbers in this file mean: self.unit[kind] is the factor to mm, N, MPa or g."""
        u = _table(self.raw.get("units") or {}, "units", (), ("length", "force", "stress", "mass", "density"))
        for kind, name in u.items():
            factor = _find_unit(str(name), kind)
            if factor is None:
                raise ProblemError(f"units.{kind}: {name!r} is not a unit of {kind} that I know{_hint(name, UNITS[kind])}")
            self.unit[kind] = factor
        self.unit["moment"] = self.unit["energy"] = self.unit["force"]*self.unit["length"]
        self.unit["area"] = self.unit["length"]**2
        self.unit["volume"] = self.unit["length"]**3

    def geometry(self):
        """The file of the design space, and how finely it is meshed."""
        g = _table(self.raw["geometry"], "geometry", ("file",), ("mesh_size", "refine"))
        f = Path(g["file"])
        f = f if f.is_absolute() or self.folder is None else self.folder/f
        if f.suffix.lower() in (".sldprt", ".sldasm", ".ipt", ".prt", ".catpart", ".f3d"):
            raise ProblemError(f"geometry.file: {f.name} is a {f.suffix.lower()[1:]} file, which only its own CAD "
                               "program can open. Export the part as STEP (.step) and use that.")
        if self.folder is not None and not f.exists():
            raise ProblemError(f"geometry.file: {f} does not exist")
        size = self.pos(g["mesh_size"], "length", "geometry.mesh_size") if g.get("mesh_size") is not None else None
        refine = []
        for i, r in enumerate(g.get("refine") or []):
            w = f"geometry.refine[{i}]"
            _table(r, w, ("region", "size"), ("distance", "until"))
            s = self.pos(r["size"], "length", w + ".size")
            d = self.pos(r["distance"], "length", w + ".distance") if "distance" in r else 3*s
            u = self.pos(r["until"], "length", w + ".until") if "until" in r else d + 4*(size or s)
            refine.append(Refine(self.region(r["region"], w), s, d, u))
        return Geometry(f, size, self.unit["length"], refine)

    def material(self):
        """A material by its name, by its numbers, or by its name with some numbers replaced."""
        m = self.raw["material"]
        if isinstance(m, str):
            m = {"name": m}
        _table(m, "material", (), ("name", "E", "nu", "density", "yield", "conductivity", "expansion"))
        name = str(m.get("name", "unnamed"))
        base = MATERIALS.get(name)
        if base is None and not {"E", "nu", "density"} <= set(m):
            raise ProblemError(f"material {name!r} is not in the built-in list ({', '.join(MATERIALS)}): "
                               "give its E, nu, density and yield")
        E = self.pos(m["E"], "stress", "material.E") if "E" in m else base.E
        rho = self.pos(m["density"], "density", "material.density") if "density" in m else base.density
        nu = float(m["nu"]) if "nu" in m else base.nu
        sy = (self.pos(m["yield"], "stress", "material.yield") if "yield" in m
              else base.yield_stress if base else None)
        if not 0 <= nu < 0.49:
            raise ProblemError(f"material.nu = {nu:g}: Poisson's ratio must be between 0 and 0.49. At 0.5 the "
                               "material cannot change volume, and these elements lock up")
        if sy and sy > 0.1*E:
            raise ProblemError(f"material: E = {E:g} MPa with a yield stress of {sy:g} MPa would mean stretching "
                               f"{100*sy/E:.0f}% before yielding. Is E in GPa? Then write '{m.get('E', E)} GPa'")
        if not 1e-5 <= rho <= 0.0226:                         # aerogels to osmium
            bare = m.get("density")
            better = next((u for u, f in UNITS["density"].items()
                           if isinstance(bare, (int, float)) and 1e-5 <= bare*f <= 0.0226), None)
            raise ProblemError(f"material.density = {rho:g} g/mm^3 is outside anything solid (osmium, the densest, "
                               "is 0.0226)." + (f" Did you mean '{bare} {better}'?" if better else ""))
        k, alpha = (self.pos(m[key], key, f"material.{key}") if key in m else getattr(base, key, None) for key in ("conductivity", "expansion"))
        if alpha and alpha > 1e-3:
            raise ProblemError(f"material.expansion = {alpha:g} per degree: nothing solid grows that much. Did you mean '{alpha:g} um/(m K)'?")
        return Material(name, E, nu, rho, sy, k, alpha)

    def temperature(self, value, where):
        """Degrees C, from degrees C, K or °F."""
        t = self.q(value, "temperature", where)
        t -= {"K": 273.15, "F": 160/9}.get(value.strip()[-1], 0) if isinstance(value, str) else 0
        if t < -273.15:
            raise ProblemError(f"{where}: {t:g} °C is below absolute zero")
        return t

    def heat(self, material):
        """What happens to the heat at the surfaces, and at which temperature the part has no thermal stress."""
        h = _table(self.raw["heat"], "heat", ("surfaces",), ("reference",))
        for key in ("conductivity", "expansion"):
            if getattr(material, key) is None:
                raise ProblemError(f"heat needs material.{key}, for example " + {"conductivity": "conductivity: 120 W/(m K)", "expansion": "expansion: 21 um/(m K)"}[key])
        out = Heat([self.heat_surface(s, f"heat.surfaces[{i}]") for i, s in enumerate(_list(h["surfaces"], "heat.surfaces"))])
        if "reference" in h:
            out.reference = self.temperature(h["reference"], "heat.reference")
        return out

    def heat_surface(self, s, where):
        """One region that is held at a temperature, takes up a flux, or is touched by a fluid."""
        _table(s, where, ("region",), ("temperature", "flux", "convection", "fluid"))
        region, given = self.region(s["region"], where), [k for k in ("temperature", "flux", "convection") if k in s]
        if len(given) != 1:
            raise ProblemError(f"{where}: give one of temperature, flux and convection. If two of them act on {region!r}, list it twice")
        if "fluid" in s and "convection" not in s:
            raise ProblemError(f"{where}: fluid belongs to convection. A surface at a known temperature is temperature: ...")
        if "temperature" in s:
            return HeatSurface(region, temperature=self.temperature(s["temperature"], where + ".temperature"))
        if "flux" in s:
            q = self.q(s["flux"], "heat flux", where + ".flux")
            if not q:
                raise ProblemError(f"{where}: the flux is zero. A surface that is not listed is insulated already")
            return HeatSurface(region, flux=q)
        if "fluid" not in s:
            raise ProblemError(f"{where}: fluid, the temperature of the air or liquid, is missing")
        return HeatSurface(region, convection=self.pos(s["convection"], "convection", where + ".convection"), fluid=self.temperature(s["fluid"], where + ".fluid"))

    def selector(self, s, where):
        """Check a region selector and convert its lengths to mm."""
        kinds = ("group", "color", "cylinder", "plane", "box", "sphere", "all_of")
        if isinstance(s, list):
            return [self.selector(k, f"{where}[{i}]") for i, k in enumerate(s)]
        if not isinstance(s, dict) or len(s) != 1:
            raise ProblemError(f"{where}: expected one selector such as group: name or cylinder: {{...}}, got {s!r}")
        (kind, a), = s.items()
        if kind not in kinds:
            raise ProblemError(f"{where}: unknown selector {kind!r}{_hint(kind, kinds)}")
        w, L = f"{where}.{kind}", lambda v, k: self.q(v, "length", f"{where}.{kind}.{k}")
        if kind == "all_of":
            return {kind: [self.selector(k, f"{w}[{i}]") for i, k in enumerate(_list(a, w))]}
        if kind in ("group", "color"):
            return {kind: a}
        if kind == "box":
            if not isinstance(a, list) or len(a) != 2:
                raise ProblemError(f"{w} needs two corners: [[x0, y0, z0], [x1, y1, z1]]")
            corners = np.array([self.vec(c, "length", w) for c in a])
            return {kind: [corners.min(axis=0), corners.max(axis=0)]}
        if kind == "sphere":
            _table(a, w, ("center", "radius"))
            return {kind: dict(center=self.vec(a["center"], "length", w + ".center"), radius=L(a["radius"], "radius"))}
        if kind == "plane":
            _table(a, w, ("normal",), ("offset", "point"))
            out = dict(normal=self.axis(a["normal"], w + ".normal"))
            if "offset" in a:
                return {kind: dict(out, offset=L(a["offset"], "offset"))}
            if "point" in a:
                return {kind: dict(out, point=self.vec(a["point"], "length", w + ".point"))}
            raise ProblemError(f"{w} needs offset (distance from the origin along the normal) or point")
        _table(a, w, ("radius",), ("axis", "center", "centers", "range"))
        out = dict(axis=self.axis(a.get("axis", "z"), w + ".axis"), radius=_positive(L(a["radius"], "radius"), w + ".radius"))
        if "range" in a:
            out["range"] = [L(v, "range") for v in _list(a["range"], w + ".range")]
        centres = a.get("centers", [a["center"]] if "center" in a else None)
        if centres is not None:
            out["centers"] = [[L(v, "center") for v in _list(c, w + ".center")] for c in _list(centres, w + ".centers")]
        return {kind: out}

    def zone(self, z, where):
        """An entry of `keep` or `void`: the name of a region, {around: region, thickness: ...}, or a shape."""
        if isinstance(z, str):
            return Zone(region=self.region(z, where))
        if isinstance(z, dict) and "around" in z:
            _table(z, where, ("around",), ("thickness",))
            t = self.q(z["thickness"], "length", where + ".thickness") if "thickness" in z else None
            if t is not None and t < 0:
                raise ProblemError(f"{where}.thickness must not be negative, got {t:g}")
            return Zone(region=self.region(z["around"], where), thickness=t)
        return Zone(selector=self.selector(z, where))

    def support(self, s, where):
        _table(s, where, ("region",), ("fix", "joint"))
        fix = str(s.get("fix", "xyz"))
        if not fix or set(fix) - set("xyz"):
            raise ProblemError(f"{where}.fix: {fix!r} may only contain x, y and z")
        joint = _choice(s.get("joint", "rigid"), ("rigid", "ball"), where + ".joint")
        return Support(self.region(s["region"], where), tuple(k for k in range(3) if "xyz"[k] in fix), joint)

    def load(self, l, where):
        """One load on one region: a force, a moment, a pressure, or several of them."""
        _table(l, where, ("region",), ("force", "moment", "pressure", "spread"))
        F, M = np.zeros(3), np.zeros(3)
        if "force" in l:
            f = l["force"]
            if isinstance(f, dict):                          # {size: 9500 lbf, direction: [0, -0.67, 0.74]}
                _table(f, where + ".force", ("size", "direction"))
                F = self.q(f["size"], "force", where + ".force.size")*self.axis(f["direction"], where + ".force.direction")
            else:
                F = self.vec(f, "force", where + ".force")
        if "moment" in l:
            M = self.vec(l["moment"], "moment", where + ".moment")
        p = self.q(l["pressure"], "stress", where + ".pressure") if "pressure" in l else 0.0
        if not (np.any(F) or np.any(M) or p):
            raise ProblemError(f"{where}: the load is zero (give a force, a moment or a pressure)")
        spread = _choice(l.get("spread", "area"), ("area", "equal", "bearing"), where + ".spread")
        return Load(self.region(l["region"], where), F, M, p, spread)

    def constraints(self, material):
        """The limits. A largest mass becomes a volume here, because with one material they are the same limit."""
        c = _table(self.raw.get("constraints") or {}, "constraints", (),
                   ("max_stress", "margin", "max_mass", "max_volume", "volume_fraction", "max_compliance", "max_displacement", "max_overhang", "max_temperature"))
        out, w = Constraints(), "constraints."
        if "max_stress" in c:
            out.max_stress = self.pos(c["max_stress"], "stress", w + "max_stress")
            if material.yield_stress and out.max_stress > material.yield_stress:
                raise ProblemError(f"constraints.max_stress = {out.max_stress:g} MPa is above the material's yield stress "
                                   f"of {material.yield_stress:g} MPa. The analysis is linear, so it means nothing up there")
        if "margin" in c:
            try:
                text = str(c["margin"]).strip()
                out.margin = float(text[:-1])/100 if text.endswith("%") else float(text)
            except ValueError:
                raise ProblemError(f"constraints.margin: cannot read {c['margin']!r}. It is a share, such as 0.05 or 5%") from None
            if not 0 <= out.margin < 0.5:
                raise ProblemError(f"constraints.margin must be between 0 and 0.5, got {out.margin:g}. It is a share, such as 0.05 or 5%")
            if out.margin and not out.max_stress:
                raise ProblemError("constraints.margin is a share of the stress limits, so it needs max_stress")
        if "max_mass" in c:
            out.max_volume = self.pos(c["max_mass"], "mass", w + "max_mass")/material.density
        if "max_volume" in c:
            v = self.pos(c["max_volume"], "volume", w + "max_volume")
            out.max_volume = v if out.max_volume is None else min(v, out.max_volume)
        if "volume_fraction" in c:
            out.volume_fraction = float(c["volume_fraction"])
            if not 0 < out.volume_fraction < 1:
                raise ProblemError(f"constraints.volume_fraction must be between 0 and 1, got {out.volume_fraction:g}")
        if "max_overhang" in c:
            out.max_overhang = self.pos(c["max_overhang"], "area", w + "max_overhang")
        if "max_temperature" in c:
            out.max_temperature = self.temperature(c["max_temperature"], w + "max_temperature")
            if "heat" not in self.raw:
                raise ProblemError("constraints.max_temperature needs a heat block, which says what warms and what cools the part")
        if "max_compliance" in c:
            v = c["max_compliance"]
            v = v if isinstance(v, dict) else {name: v for name in self.cases}
            for name, limit in v.items():
                _choice(name, list(self.cases), w + "max_compliance")
                out.max_compliance[name] = self.pos(limit, "energy", f"{w}max_compliance.{name}")
        for i, d in enumerate(_list(c["max_displacement"], w + "max_displacement") if "max_displacement" in c else []):
            wd = f"{w}max_displacement[{i}]"
            _table(d, wd, ("region", "limit"), ("case", "direction"))
            if d.get("case") is not None:
                _choice(d["case"], list(self.cases), wd + ".case")
            out.max_displacement.append(DisplacementLimit(
                self.region(d["region"], wd), self.pos(d["limit"], "length", wd + ".limit"), d.get("case"),
                self.axis(d["direction"], wd + ".direction") if d.get("direction") is not None else None))
        return out

    def stress(self):
        """Where stress is not read, and where a lower limit applies than elsewhere."""
        s = _table(self.raw.get("stress") or {}, "stress", (), ("exclude", "joints"))
        out = StressRule()
        if "exclude" in s:
            out.exclude = self.pos(s["exclude"], "length", "stress.exclude")
        for i, j in enumerate(_list(s["joints"], "stress.joints") if "joints" in s else []):
            w = f"stress.joints[{i}]"
            _table(j, w, ("region", "within", "max_stress"))
            out.joints.append(JointRule(self.region(j["region"], w), self.pos(j["within"], "length", w + ".within"),
                                        self.pos(j["max_stress"], "stress", w + ".max_stress")))
        return out

    def settings(self):
        """The optimizer's constants, each with the default of Settings if the file does not name it."""
        s = _table(self.raw.get("settings") or {}, "settings", (), tuple(Settings.__dataclass_fields__))
        out = Settings()
        for k, v in s.items():
            w = "settings." + k
            if k == "solver":
                out.solver = _choice(v, ("auto", "direct", "multigrid"), w)
            elif k in ("filter_radius", "part_mesh_size"):
                setattr(out, k, self.pos(v, "length", w))
            else:
                try:
                    setattr(out, k, type(getattr(out, k))(_positive(float(v), w)))
                except (TypeError, ValueError) as err:
                    if isinstance(err, ProblemError):
                        raise
                    raise ProblemError(f"{w}: expected a number, got {v!r}") from err
        if out.void_conductivity >= 1:
            raise ProblemError(f"settings.void_conductivity = {out.void_conductivity:g}: it is a share of the conductivity of the material, such as 1e-6")
        return out

    def load_case(self, given, where):
        """The loads of one load case, and whether the part is hot in it (None: the file does not say).

        A list of loads, or {state: hot, acceleration: [0, 0, 9.81], loads: [...]}. A load case that is hot or has an acceleration may have no loads at all."""
        if not isinstance(given, dict) or not {"state", "loads", "acceleration"} & set(given):
            return [self.load(l, f"{where}[{i}]") for i, l in enumerate(_list(given, where))], None
        moves = "acceleration" in given
        _table(given, where, () if moves else ("state",), ("state", "loads", "acceleration") if moves else ("loads",))
        hot = _choice(given["state"], ("hot", "cold"), where + ".state") == "hot" if "state" in given else None
        if hot and "heat" not in self.raw:
            raise ProblemError(f"{where} is hot, but the file has no heat block that says what warms the part")
        if moves:
            self.acceleration[where.split(".", 1)[1]] = a = self.vec(given["acceleration"], "acceleration", where + ".acceleration")
            if not np.any(a):
                raise ProblemError(f"{where}: the acceleration is zero")
        none = (hot or moves) and not given.get("loads")
        return [] if none else [self.load(l, f"{where}[{i}]") for i, l in enumerate(_list(given.get("loads"), where))], hot

    def limits_with_heat(self, heat, c, objective):
        """Whether the limits make sense together with the heat."""
        if c.max_temperature is not None and heat.given:                          # without one, heat.held_nodes explains what is missing
            coldest, hottest = heat.zero, max(heat.held, default=-np.inf)
            if c.max_temperature <= coldest:
                raise ProblemError(f"constraints.max_temperature = {c.max_temperature:g} °C: nothing in the heat block is colder than {coldest:g} °C, so no part can be")
            if c.max_temperature < hottest:
                raise ProblemError(f"constraints.max_temperature = {c.max_temperature:g} °C, but the heat block holds a surface at {hottest:g} °C")
        for name, loads in self.cases.items():
            if objective == "compliance" and not loads:
                raise ProblemError(f"objective 'compliance': the load case {name!r} has no load, and compliance is the work of the loads")

    def about(self):
        """Who gave the numbers and what they are worth. Words only, and a list of the estimates."""
        a = _table(self.raw.get("about") or {}, "about", (), ("customer", "loads_from", "estimates", "load_cycles", "made_by"))
        return {k: [str(e) for e in (v if isinstance(v, list) else [v])] if k == "estimates" else str(v) for k, v in a.items() if v is not None}

    def read(self):
        """All blocks, in an order where each finds the names it refers to, and whether they make sense together."""
        top = ("name", "units", "geometry", "material", "regions", "keep", "void", "supports", "load_cases",
               "objective", "constraints", "stress", "manufacturing", "settings", "heat", "about")
        left = blanks(self.raw)
        if left:
            raise ProblemError(f"{len(left)} blank{'s are' if len(left) > 1 else ' is'} left (marked with ???, or empty): " + ", ".join(left))
        _table(self.raw, "problem file", ("geometry", "material", "regions", "supports", "load_cases", "objective"), top)
        self.units()
        material = self.material()
        for name, s in _table(self.raw["regions"], "regions", (), tuple(self.raw["regions"] or ())).items():
            self.regions[name] = self.selector(s, f"regions.{name}")
        geometry = self.geometry()
        supports = [self.support(s, f"supports[{i}]") for i, s in enumerate(_list(self.raw["supports"], "supports"))]
        if not isinstance(self.raw["load_cases"], dict) or not self.raw["load_cases"]:
            raise ProblemError("load_cases is empty: name at least one, such as vertical: [{region: pin, force: [0, 0, 1000]}]")
        heat = self.heat(material) if "heat" in self.raw else None
        for name, ls in self.raw["load_cases"].items():
            self.cases[name], hot = self.load_case(ls, f"load_cases.{name}")
            if heat and hot is None:
                raise ProblemError(f"load_cases.{name}: the file has a heat block, so every load case must say whether the part is hot or cold in it, for example "
                                   f"{name}: {{state: hot, loads: [...]}}. A part that starts cold carries its loads without thermal stress, and that can be the worse case")
            if hot:
                heat.hot.append(name)
        objective = _choice(self.raw["objective"], ("mass", "volume", "compliance"), "objective")
        c = self.constraints(material)
        if objective == "compliance":
            if c.max_volume is None and c.volume_fraction is None:
                raise ProblemError("objective 'compliance' needs a limit on material: constraints.max_mass, max_volume or "
                                   "volume_fraction. Without one the stiffest part is a solid block")
        elif c.max_stress is None and not c.max_compliance and not c.max_displacement and c.max_temperature is None:
            raise ProblemError(f"objective {objective!r} needs a limit to work against: constraints.max_stress, max_compliance, "
                               "max_displacement or max_temperature. Without one the lightest part is no part at all")
        if heat:
            self.limits_with_heat(heat, c, objective)
        m = _table(self.raw.get("manufacturing") or {}, "manufacturing", (), ("min_wall", "min_gap", "build_direction"))
        manufacturing = Manufacturing(
            self.pos(m["min_wall"], "length", "manufacturing.min_wall") if "min_wall" in m else None,
            self.pos(m["min_gap"], "length", "manufacturing.min_gap") if "min_gap" in m else None,
            self.axis(m["build_direction"], "manufacturing.build_direction") if "build_direction" in m else None)
        if c.max_overhang and manufacturing.build_direction is None:
            raise ProblemError("constraints.max_overhang needs manufacturing.build_direction, for example build_direction: z")
        void = [self.zone(z, f"void[{i}]") for i, z in enumerate(self.raw.get("void") or [])]
        if geometry.file.suffix.lower() in CAD:            # shapes can be cut out exactly, before there is a mesh
            shape = [bool(z.selector) and is_shape(z.selector) for z in void]
            geometry.cut = [(f"void[{i}]", z.selector) for i, z in enumerate(void) if shape[i]]
            void = [z for i, z in enumerate(void) if not shape[i]]
        return Problem(
            name=str(self.raw.get("name", "part")), geometry=geometry, material=material, regions=self.regions,
            supports=supports, load_cases=self.cases, objective="compliance" if objective == "compliance" else "mass",
            constraints=c, stress=self.stress(), manufacturing=manufacturing, settings=self.settings(),
            keep=[self.zone(z, f"keep[{i}]") for i, z in enumerate(self.raw.get("keep") or [])],
            void=void, heat=heat, acceleration=self.acceleration, about=self.about())


def is_shape(selector):
    """Does this selector describe a shape in space, or only a group of a mesh?"""
    if isinstance(selector, list):
        return all(map(is_shape, selector))
    (kind, a), = selector.items()
    return all(map(is_shape, a)) if kind == "all_of" else kind in ("box", "sphere", "cylinder")


def load_problem(source):
    """Read a problem file (or an already parsed dict) into a Problem.

    Parameters
    ----------
    source : path or dict
        Paths inside the file are relative to the file itself. With a dict, the geometry
        file is not required to exist yet.
    """
    if isinstance(source, dict):
        return _Reader(source, None).read()
    import yaml
    path = Path(source)
    if not path.exists():
        raise ProblemError(f"{path} does not exist")
    try:
        raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    except yaml.YAMLError as err:
        at = getattr(err, "problem_mark", None)
        raise ProblemError(f"{path.name} is not valid YAML" + (f" near line {at.line + 1}" if at else "")
                           + f": {getattr(err, 'problem', err)}") from err
    if not isinstance(raw, dict):
        raise ProblemError(f"{path.name} is empty or is not a list of 'key: value' settings")
    p = _Reader(raw, path.resolve().parent).read()
    p.source = path.resolve()
    return p
