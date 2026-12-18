"""CLI: convert an X(TAMU) reaction-rate file into a STARLIB-format text
file (Sallaska et al. 2013): one header line plus the rate and factor
uncertainty (f.u.) on STARLIB's fixed 60-point T9 grid, per reaction.
See src/unicorrn/starlib.py for the exact layout.

How each reaction's grid is filled:
    - Inside the measured T9 range, the rate is interpolated linearly in
      log(rate) vs log(T9). sigma_low/sigma_high are interpolated the
      same way and f.u. = sqrt(high / low); the rate column keeps your
      measured value.
    - Grid points depending on a row without both bounds get
      f.u. = --extra-fu (default 10), with a warning. A reaction with no
      uncertainties at all gets --extra-fu everywhere, with a warning.
    - Outside the measured range, the rate comes from the reaction's
      physics-constrained REACLIB fit (unicorrn/reaclib_fit.py) and the
      f.u. is --extra-fu. If that fit is UNDERDETERMINED or misses the 5%
      accuracy target, the reaction is written with a warning and the
      script exits with status 1.
    - Rates below 1e-99 are written as 0.000E+00 with f.u. 1.000E+00, as
      STARLIB does; values too large for the format are clamped to
      9.999E+99 with a warning (exit status 1).

Names are translated as for REACLIB (case ignored; p/h1, n/n1, d/h2,
t/h3, a/alpha/he4; element + mass number), photons are dropped, and
species are sorted by mass number then charge. The Q-value is computed
from AME2020 masses. The flag column comes from csv_to_xml.py's
--starlib-flag (blank if not set). A reaction that can't be converted is
skipped with an error and the script exits with status 1.

Usage:
    python xml_to_starlib.py x_tamu_file.xml -o out.starlib --label tamu [--extra-fu 10] [--validate]
"""

import argparse
import os
import sys

import numpy as np
import xmlcoll.coll as xc

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))

from unicorrn.qvalue import compute_q_value
from unicorrn.reaclib_fit import (
    DEVIATION_THRESHOLD_PCT,
    evaluate_fit,
    fit_reaclib,
    floated_param_count,
    is_underdetermined,
    reaclib_chapter,
    strip_photon_products,
    to_reaclib_name,
)
from unicorrn.reaction import read_reaction_item
from unicorrn.starlib import (
    LABEL_WIDTH,
    ORIGIN_EXTRAPOLATED,
    STARLIB_GRID,
    check_rate_table,
    format_data_line,
    format_header,
    order_species,
    read_starlib,
    regrid,
)

DEFAULT_EXTRA_FU = 10.0


def _warn(message):
    print(f"  {message}", file=sys.stderr)


def convert_reaction(name, reaction, label, extra_fu, extra_fu_is_default):
    """Convert one reaction dict. Returns (lines, needs_attention), where
    needs_attention is True if a warning that should fail the run (exit 1)
    was printed.

    Raises:
        ValueError: if the reaction can't be converted (it's skipped).
    """
    needs_attention = False
    extra_fu_note = f"--extra-fu = {extra_fu:g}" + (" (default)" if extra_fu_is_default else "")

    reactants = [to_reaclib_name(r) for r in reaction["reactants"]]
    products = [to_reaclib_name(p) for p in strip_photon_products(reaction["products"])]
    q_value_mev = compute_q_value(reactants, products)
    chapter = reaclib_chapter(reactants, products)

    flag = reaction["meta"].get("starlib_flag")
    header = format_header(
        chapter, order_species(reactants) + order_species(products), label, flag, q_value_mev,
    )

    rows = check_rate_table(reaction["rate_table"])
    points = regrid(rows, extra_fu)

    # --- uncertainty warnings (don't fail the run) ---
    rows_with_bounds = sum(1 for r in rows if r[2] is not None and r[3] is not None)
    if rows_with_bounds == 0:
        _warn(f"WARNING: {name} has no uncertainties; every grid point uses {extra_fu_note}")
    elif rows_with_bounds < len(rows):
        n_table_points = sum(
            1 for p in points if p["origin"] != ORIGIN_EXTRAPOLATED and not p["fu_from_bounds"]
        )
        _warn(
            f"WARNING: {name}: {len(rows) - rows_with_bounds} of {len(rows)} rows lack "
            f"sigma_low and/or sigma_high; {n_table_points} grid point(s) inside the "
            f"measured range use {extra_fu_note}"
        )

    # --- extrapolation from the REACLIB fit ---
    extrapolated = [p for p in points if p["origin"] == ORIGIN_EXTRAPOLATED]
    if extrapolated:
        if not reaction["mechanisms"]:
            raise ValueError("no mechanisms declared (needed for the REACLIB fit used to extrapolate)")
        fit = fit_reaclib(rows, reaction["mechanisms"], reactants)
        values = evaluate_fit([p["t9"] for p in extrapolated], fit["coeffs"])
        for point, value in zip(extrapolated, values):
            point["rate"] = float(value)

        t_low = [p["t9"] for p in extrapolated if p["t9"] < rows[0][0]]
        t_high = [p["t9"] for p in extrapolated if p["t9"] > rows[-1][0]]
        ranges = []
        if t_low:
            ranges.append(f"T9 {t_low[0]:g}-{t_low[-1]:g}")
        if t_high:
            ranges.append(f"T9 {t_high[0]:g}-{t_high[-1]:g}")
        _warn(
            f"{name}: {len(extrapolated)} grid point(s) outside the measured range "
            f"({', '.join(ranges)}) extrapolated with the REACLIB fit, f.u. from {extra_fu_note}"
        )

        n_points = len(rows)
        if is_underdetermined(n_points, reaction["mechanisms"]):
            _warn(
                f"UNDERDETERMINED: {name}: the REACLIB fit used for extrapolation has "
                f"{n_points} rate point(s) for {floated_param_count(reaction['mechanisms'])} "
                "floated coefficient(s), so the extrapolated rates can't be trusted"
            )
            needs_attention = True
        max_dev_pct = float(np.max(np.abs(fit["rel_resid"])) * 100)
        if max_dev_pct > DEVIATION_THRESHOLD_PCT:
            _warn(
                f"DEVIATION: {name}: the REACLIB fit used for extrapolation misses the "
                f"measured table by up to {max_dev_pct:.1f}% (target {DEVIATION_THRESHOLD_PCT}%), "
                "so the extrapolated rates can't be trusted"
            )
            needs_attention = True

    # --- format ---
    lines = [header]
    n_clamped = 0
    for point in points:
        line, clamped = format_data_line(point["t9"], point["rate"], point["fu"])
        lines.append(line)
        n_clamped += clamped
    if n_clamped:
        _warn(f"OVERFLOW: {name}: {n_clamped} value(s) too large for STARLIB's format, clamped to 9.999E+99")
        needs_attention = True

    return lines, needs_attention


def convert(x_tamu_file, output_file, label, extra_fu=DEFAULT_EXTRA_FU, extra_fu_is_default=True):
    """Returns (n_written, n_failed, n_attention, written) where written maps
    reaction name -> the lines written for it (used by --validate)."""
    if len(label) > LABEL_WIDTH:
        print(
            f"warning: --label {label!r} is longer than {LABEL_WIDTH} characters; "
            f"using {label[:LABEL_WIDTH]!r}",
            file=sys.stderr,
        )
        label = label[:LABEL_WIDTH]

    collection = xc.Collection()
    collection.update_from_xml(x_tamu_file)

    written = {}
    n_failed = 0
    n_attention = 0
    for name, item in collection.get().items():
        reaction = read_reaction_item(item)
        try:
            lines, needs_attention = convert_reaction(name, reaction, label, extra_fu, extra_fu_is_default)
        except ValueError as exc:
            print(f"error: skipping {name}: {exc}", file=sys.stderr)
            n_failed += 1
            continue
        written[name] = lines
        n_attention += needs_attention

    with open(output_file, "w", encoding="utf-8") as handle:
        for lines in written.values():
            handle.write("\n".join(lines) + "\n")

    notes = []
    if n_failed:
        notes.append(f"{n_failed} skipped")
    if n_attention:
        notes.append(f"{n_attention} with warnings that need attention")
    print(f"wrote {len(written)} reaction(s) to {output_file}" + (f" ({', '.join(notes)})" if notes else ""))
    return len(written), n_failed, n_attention, written


def validate(output_file, written):
    """Re-read the written file with the independent column-position
    parser and check every entry: header layout, 60 rows on the exact
    STARLIB grid, and text identical to what was computed.
    """
    try:
        entries = read_starlib(output_file)
    except ValueError as exc:
        print(f"  format error: {exc}", file=sys.stderr)
        return False

    expected = list(written.items())
    if len(entries) != len(expected):
        print(f"  read back {len(entries)} entries, expected {len(expected)}", file=sys.stderr)
        return False

    grid_text = [f"{t:.2E}" for t in STARLIB_GRID]
    all_ok = True
    for entry, (name, lines) in zip(entries, expected):
        problems = []
        if entry["header"] != lines[0]:
            problems.append("header differs")
        if [row[0] for row in entry["rows"]] != grid_text:
            problems.append("T9 column is not the STARLIB grid")
        if ["     ".join(row) for row in entry["rows"]] != lines[1:]:
            problems.append("data lines differ")
        status = "OK" if not problems else "MISMATCH: " + "; ".join(problems)
        if problems:
            all_ok = False
        print(f"  {name}: chapter {entry['chapter']}, {' '.join(entry['species'])}, Q = {entry['q_value_mev']:.5e} MeV [{status}]")
    return all_ok


def _fu_value(text):
    value = float(text)
    if value < 1.0:
        raise argparse.ArgumentTypeError("a factor uncertainty must be >= 1")
    return value


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("x_tamu_file", help="input X(TAMU) XML file")
    parser.add_argument("-o", "--output", required=True, help="output STARLIB-format text file")
    parser.add_argument(
        "--label", required=True,
        help=f"STARLIB reference label (up to {LABEL_WIDTH} characters; longer labels are truncated)",
    )
    parser.add_argument(
        "--extra-fu", type=_fu_value, default=None,
        help=f"factor uncertainty for extrapolated grid points and points without "
        f"sigma_low/sigma_high (default {DEFAULT_EXTRA_FU:g})",
    )
    parser.add_argument(
        "--validate", action="store_true",
        help="re-read the output with an independent parser and check its format and contents",
    )
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    extra_fu_is_default = args.extra_fu is None
    extra_fu = DEFAULT_EXTRA_FU if extra_fu_is_default else args.extra_fu

    _, n_failed, n_attention, written = convert(
        args.x_tamu_file, args.output, args.label, extra_fu, extra_fu_is_default,
    )

    if args.validate:
        ok = validate(args.output, written)
        print("validation: OK" if ok else "validation: FAILED")
        if not ok:
            sys.exit(1)

    if n_failed or n_attention:
        sys.exit(1)


if __name__ == "__main__":
    main()
