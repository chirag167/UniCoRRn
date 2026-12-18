"""STARLIB format (Sallaska et al. 2013, ApJS 207, 18), as checked against
the published library file starlib_v610_120222.dat:

Each reaction is one 70-character header line followed by 60 data lines.

Header (1-based columns):
    1-2    chapter (REACLIB chapter numbers 1-11), left-aligned
    3-5    blank
    6-35   six 5-character nuclide fields, names right-aligned
           (entrance species, then exit species, each sorted by mass
           number A then charge Z, as in the library file)
    36-43  blank
    44-47  reference label, right-aligned
    48     flag: blank, v (reverse rate from detailed balance),
           w (weak interaction) or g (gamma-ray transition)
    49-52  blank
    53-64  Q-value in MeV, %12.5e
    65-70  blank

Data lines: T9 (%.2E), rate (%.3E), factor uncertainty f.u. (%.3E),
separated by 5 spaces, on the fixed 60-point grid STARLIB_GRID. Rates are
lognormal: the rate column is the recommended (median) rate and
f.u. = exp(sigma). Rates below 1e-99 are written as 0.000E+00 with
f.u. 1.000E+00, as the library file itself does.

How UniCoRRn fills the grid from a measured table (see regrid):
    - inside the measured T9 range: rate interpolated linearly in
      log(rate) vs log(T9); sigma_low and sigma_high interpolated the
      same way, then f.u. = sqrt(high / low). The rate column is the
      measured value, not sqrt(low * high).
    - grid points that depend on a row without both bounds get the
      user-set f.u. (--extra-fu).
    - outside the measured range: the caller fills the rate (from the
      REACLIB fit) and the f.u. is the user-set value.
"""

import bisect
import math
import re

from unicorrn.reaclib_fit import nuclide_z_a
from unicorrn.reaction import STARLIB_FLAGS

STARLIB_GRID = (
    0.001, 0.002, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009,
    0.010, 0.011, 0.012, 0.013, 0.014, 0.015, 0.016, 0.018, 0.020, 0.025,
    0.030, 0.040, 0.050, 0.060, 0.070, 0.080, 0.090,
    0.10, 0.11, 0.12, 0.13, 0.14, 0.15, 0.16, 0.18, 0.20, 0.25,
    0.30, 0.35, 0.40, 0.45, 0.50, 0.60, 0.70, 0.80, 0.90,
    1.00, 1.25, 1.50, 1.75, 2.00, 2.50, 3.00, 3.50, 4.00,
    5.00, 6.00, 7.00, 8.00, 9.00, 10.0,
)
assert len(STARLIB_GRID) == 60

HEADER_WIDTH = 70
LABEL_WIDTH = 4
MAX_SPECIES = 6

RATE_UNDERFLOW = 1.0e-99   # smaller rates are written as 0.000E+00
VALUE_OVERFLOW = 9.9995e99  # would need a 3-digit exponent; clamped

ZERO_RATE = "0.000E+00"
ZERO_RATE_FU = "1.000E+00"
MAX_VALUE = "9.999E+99"

ORIGIN_TABLE = "table"
ORIGIN_EXTRAPOLATED = "extrapolated"

_REL_TOL = 1e-9


def order_species(names):
    """Sort nuclide names by mass number A, then charge Z (STARLIB order)."""
    return sorted(names, key=lambda n: (nuclide_z_a(n)[1], nuclide_z_a(n)[0]))


def check_rate_table(rate_table):
    """Return the rows sorted by T9, after checking they can be used on a
    log-log scale.

    Raises:
        ValueError: on a non-positive T9, rate or bound, a repeated T9,
        or sigma_low > sigma_high.
    """
    rows = sorted(rate_table, key=lambda row: row[0])
    for t9, rate, low, high in rows:
        if t9 <= 0 or rate <= 0:
            raise ValueError(f"T9 and rate must be positive (row t9={t9}, rate={rate})")
        for bound_name, bound in (("sigma_low", low), ("sigma_high", high)):
            if bound is not None and bound <= 0:
                raise ValueError(f"{bound_name} must be positive (row t9={t9})")
        if low is not None and high is not None and low > high:
            raise ValueError(f"sigma_low > sigma_high (row t9={t9})")
    for a, b in zip(rows, rows[1:]):
        if math.isclose(a[0], b[0], rel_tol=_REL_TOL):
            raise ValueError(f"T9 = {a[0]} appears more than once")
    return rows


def _loglog(t, t0, t1, v0, v1):
    frac = (math.log(t) - math.log(t0)) / (math.log(t1) - math.log(t0))
    return math.exp(math.log(v0) + frac * (math.log(v1) - math.log(v0)))


def _has_bounds(row):
    return row[2] is not None and row[3] is not None


def regrid(rows, extra_fu, grid=STARLIB_GRID):
    """Put a checked, T9-sorted rate table onto the STARLIB grid.

    Returns:
        list of dicts, one per grid point, with keys:
            t9, origin (ORIGIN_TABLE or ORIGIN_EXTRAPOLATED),
            rate (None for extrapolated points: the caller fills it),
            fu, fu_from_bounds (False where extra_fu was used).
    """
    t_vals = [row[0] for row in rows]
    t_min, t_max = t_vals[0], t_vals[-1]
    points = []

    for t in grid:
        below = t < t_min and not math.isclose(t, t_min, rel_tol=_REL_TOL)
        above = t > t_max and not math.isclose(t, t_max, rel_tol=_REL_TOL)
        if below or above:
            points.append({
                "t9": t, "origin": ORIGIN_EXTRAPOLATED, "rate": None,
                "fu": extra_fu, "fu_from_bounds": False,
            })
            continue

        exact = next((r for r in rows if math.isclose(r[0], t, rel_tol=_REL_TOL)), None)
        if exact is not None:
            rate = exact[1]
            if _has_bounds(exact):
                fu, from_bounds = math.sqrt(exact[3] / exact[2]), True
            else:
                fu, from_bounds = extra_fu, False
        else:
            i = bisect.bisect_right(t_vals, t) - 1
            r0, r1 = rows[i], rows[i + 1]
            rate = _loglog(t, r0[0], r1[0], r0[1], r1[1])
            if _has_bounds(r0) and _has_bounds(r1):
                low = _loglog(t, r0[0], r1[0], r0[2], r1[2])
                high = _loglog(t, r0[0], r1[0], r0[3], r1[3])
                fu, from_bounds = math.sqrt(high / low), True
            else:
                fu, from_bounds = extra_fu, False

        points.append({
            "t9": t, "origin": ORIGIN_TABLE, "rate": rate,
            "fu": fu, "fu_from_bounds": from_bounds,
        })

    return points


def format_data_line(t9, rate, fu):
    """Return (line, clamped) for one grid point. A rate below 1e-99 is
    written as 0.000E+00 with f.u. 1.000E+00; a rate or f.u. too large for
    a 2-digit exponent is clamped to 9.999E+99 and clamped is True.
    """
    clamped = False
    if rate < RATE_UNDERFLOW:
        rate_str, fu_str = ZERO_RATE, ZERO_RATE_FU
    else:
        if rate >= VALUE_OVERFLOW:
            rate_str, clamped = MAX_VALUE, True
        else:
            rate_str = f"{rate:.3E}"
        if fu >= VALUE_OVERFLOW:
            fu_str, clamped = MAX_VALUE, True
        else:
            fu_str = f"{fu:.3E}"
    return f"{t9:.2E}     {rate_str}     {fu_str}", clamped


def format_header(chapter, species, label, flag, q_value_mev):
    """Build the 70-character header line. species must already be in
    STARLIB order (entrance species, then exit species)."""
    if len(species) > MAX_SPECIES:
        raise ValueError(f"{len(species)} nuclides won't fit in a STARLIB header (max {MAX_SPECIES})")
    for name in species:
        if len(name) > 5:
            raise ValueError(f"nuclide name {name!r} longer than STARLIB's 5-character field")
    if len(label) > LABEL_WIDTH:
        raise ValueError(f"label {label!r} longer than {LABEL_WIDTH} characters")
    if flag not in (None, "", *STARLIB_FLAGS):
        raise ValueError(f"STARLIB flag must be one of {sorted(STARLIB_FLAGS)} or blank, got {flag!r}")

    fields = list(species) + [""] * (MAX_SPECIES - len(species))
    line = (
        f"{chapter:<2d}"
        + " " * 3
        + "".join(name.rjust(5) for name in fields)
        + " " * 8
        + label.rjust(LABEL_WIDTH)
        + (flag or " ")
        + " " * 4
        + f"{q_value_mev:12.5e}"
    )
    if len(line) != 64:
        raise ValueError(f"header has wrong width before padding: {line!r}")
    return line.ljust(HEADER_WIDTH)


_DATA_RE = re.compile(r"^(\d\.\d\dE[+-]\d\d)     (\d\.\d{3}E[+-]\d\d)     (\d\.\d{3}E[+-]\d\d)$")
_Q_RE = re.compile(r"^\s*-?\d\.\d{5}[eE][+-]\d\d$")


def read_starlib(path):
    """Parse a STARLIB file strictly by column position, independently of
    the writer above. Used by xml_to_starlib.py --validate.

    Returns:
        list of dicts: chapter, species, label, flag, q_value_mev,
        header (the raw line), rows (list of (t9, rate, fu) strings).

    Raises:
        ValueError: on any line that doesn't follow the format.
    """
    with open(path, encoding="utf-8") as handle:
        lines = handle.read().split("\n")
    if lines and lines[-1] == "":
        lines.pop()

    entries = []
    i = 0
    while i < len(lines):
        header = lines[i]
        where = f"{path}:{i + 1}"
        if len(header) != HEADER_WIDTH:
            raise ValueError(f"{where}: header is {len(header)} characters, expected {HEADER_WIDTH}")
        for start, end in ((3, 5), (36, 43), (49, 52), (65, 70)):
            if header[start - 1:end].strip():
                raise ValueError(f"{where}: columns {start}-{end} must be blank")
        chapter_text = header[0:2].strip()
        if not chapter_text.isdigit() or not 1 <= int(chapter_text) <= 11:
            raise ValueError(f"{where}: bad chapter {header[0:2]!r}")
        species_fields = [header[5 + 5 * k:10 + 5 * k] for k in range(MAX_SPECIES)]
        for field in species_fields:
            if field.strip() and field != field.strip().rjust(5):
                raise ValueError(f"{where}: nuclide field {field!r} is not right-aligned")
        species = [f.strip() for f in species_fields if f.strip()]
        label = header[43:47]
        if label != label.strip().rjust(LABEL_WIDTH) or not label.strip():
            raise ValueError(f"{where}: label {label!r} must be right-aligned in columns 44-47")
        flag = header[47]
        if flag not in (" ", *STARLIB_FLAGS):
            raise ValueError(f"{where}: bad flag {flag!r} in column 48")
        q_text = header[52:64]
        if not _Q_RE.match(q_text):
            raise ValueError(f"{where}: bad Q-value field {q_text!r} in columns 53-64")

        rows = []
        for k in range(len(STARLIB_GRID)):
            j = i + 1 + k
            if j >= len(lines):
                raise ValueError(f"{path}: entry at line {i + 1} has {k} data lines, expected {len(STARLIB_GRID)}")
            match = _DATA_RE.match(lines[j])
            if not match:
                raise ValueError(f"{path}:{j + 1}: bad data line {lines[j]!r}")
            rows.append(match.groups())

        entries.append({
            "chapter": int(chapter_text),
            "species": species,
            "label": label.strip(),
            "flag": flag.strip(),
            "q_value_mev": float(q_text),
            "header": header,
            "rows": rows,
        })
        i += 1 + len(STARLIB_GRID)

    return entries
