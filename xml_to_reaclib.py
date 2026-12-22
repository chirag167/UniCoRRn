"""CLI: convert an X(TAMU) reaction-rate file into a REACLIB-format text
file. REACLIB stores a fitted formula, not a table, so each reaction's
rate table is fitted automatically (unicorrn/reaclib_fit.py): one
physics-constrained non-resonant set, whose form follows from the
reactants, plus as many resonance-shaped sets (0 to 6) as it takes to get
within REACLIB's 5% accuracy target. The resonance energies are inferred
from the table. No fitting input is needed from the user.

For each reaction the script prints the sets it chose, the inferred
resonance energies and the largest deviation from the table, and writes
the same information to <output>.fit.json. Inferred resonance energies
are fit results, not measurements: some match real resonances, others
only help the curve follow the data.

    - If no usable fit is within 5%, the best one is written with a
      DEVIATION warning (exit status 0).
    - A rate table with fewer than 5 points can't be fitted; the reaction
      is skipped with an error and the script exits with status 1.
    - Only 2-reactant reactions are supported; others are skipped.

Names are translated to REACLIB's spelling (case is ignored; p/h1 -> p,
n/n1 -> n, d/h2 -> d, t/h3 -> t, a/alpha/he4 -> he4, element + mass
number such as C12 -> c12); a reaction with a name that can't be
translated is skipped. The Q-value is computed from AME2020 masses
(unicorrn.qvalue).

Usage:
    python xml_to_reaclib.py x_tamu_file.xml -o out.reaclib --validate
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))

from unicorrn.qvalue import compute_q_value
from unicorrn.reaclib_fit import (
    DEVIATION_THRESHOLD_PCT,
    FIT_REPORT_SUFFIX,
    auto_fit,
    evaluate_fit,
    fit_report_entry,
    nuclide_z_a,
    reaclib_chapter,
    strip_photon_products,
    to_reaclib_name,
    write_fit_report,
)
from unicorrn.reaction import read_collection

def _pad74(line):
    if len(line) > 74:
        raise ValueError(f"line exceeds 74 characters: {line!r}")
    return line.ljust(74)


def _e13_6(value):
    """13-character field for a coefficient, e.g. ' 1.943500e+00'."""
    field = f"{value:13.6e}"
    if len(field) != 13:
        raise ValueError(f"coefficient {value!r} doesn't fit REACLIB's 13-character field")
    return field


def _e12_5(value):
    """12-character field for the Q-value, e.g. ' 1.94350e+00'."""
    field = f"{value:12.5e}"
    if len(field) != 12:
        raise ValueError(f"Q-value {value!r} doesn't fit REACLIB's 12-character field")
    return field


def serialize_reaction(reactants, products, chapter, flags, coeffs_list, q_value_mev, label):
    """Build the REACLIB-format lines (chapter header + one 3-line entry
    per set) for one reaction. flags holds each set's 'n' or 'r'.
    Returns a list of 74-character strings.
    """
    tokens = list(reactants) + list(products)
    if len(tokens) > 6:
        raise ValueError(f"{len(tokens)} nuclides won't fit in one REACLIB set entry (max 6)")
    for token in tokens:
        if len(token) > 5:
            raise ValueError(f"nuclide token {token!r} longer than REACLIB's 5-character field")
    tokens = tokens + [""] * (6 - len(tokens))
    nuclide_field = "".join(token.ljust(5) for token in tokens)

    lines = [_pad74(str(chapter)), _pad74(""), _pad74("")]

    for flag, coeffs in zip(flags, coeffs_list):
        reverse_flag = " "
        line1 = (
            " " * 5
            + nuclide_field
            + " " * 8
            + label.ljust(4)[:4]
            + flag
            + reverse_flag
            + " " * 3
            + _e12_5(q_value_mev)
        )
        line2 = "".join(_e13_6(c) for c in coeffs[0:4])
        line3 = "".join(_e13_6(c) for c in coeffs[4:7])
        lines.extend([_pad74(line1), _pad74(line2), _pad74(line3)])

    return lines


def describe_fit(name, fit):
    """Print one reaction's fit summary to stderr."""
    n_res = len(fit["resonance_energies_mev"])
    kind = fit["nonresonant_kind"].replace("_", "-")
    if fit["neutron_l"] is not None:
        kind += f", l = {fit['neutron_l']}"
    print(
        f"{name}: 1 non-resonant set ({kind}) + {n_res} resonance set(s), "
        f"{fit['n_coefficients']} fitted coefficients for {fit['n_points']} points, "
        f"max deviation {fit['max_dev_pct']:.3g}%",
        file=sys.stderr,
    )
    if n_res:
        energies = ", ".join(f"{e:.3f}" for e in fit["resonance_energies_mev"])
        print(
            f"  inferred resonance energies (MeV): {energies} "
            "-- fit results, not measurements",
            file=sys.stderr,
        )
    if not fit["reached_target"]:
        print(
            f"  DEVIATION: {name} misses REACLIB's {DEVIATION_THRESHOLD_PCT}% fit-accuracy "
            "target -- written anyway, but treat this fit as unreliable",
            file=sys.stderr,
        )


def convert(x_tamu_file, output_file, label="tamu"):
    """Returns (n_written, n_failed, fits), where fits maps each written
    reaction's name to (reactants, products, fit)."""
    all_lines = []
    fits = {}
    n_failed = 0

    for reaction in read_collection(x_tamu_file):
        name = reaction["name"]
        try:
            reactants = [to_reaclib_name(r) for r in reaction["reactants"]]
            products = [to_reaclib_name(p) for p in strip_photon_products(reaction["products"])]
            q_value_mev = compute_q_value(reactants, products)
            chapter = reaclib_chapter(reactants, products)
            fit = auto_fit(reaction["rate_table"], reactants)
            lines = serialize_reaction(
                reactants, products, chapter, fit["flags"], fit["coeffs"], q_value_mev, label,
            )
        except ValueError as exc:
            print(f"error: skipping {name}: {exc}", file=sys.stderr)
            n_failed += 1
            continue

        describe_fit(name, fit)
        all_lines.extend(lines)
        fits[name] = (reactants, products, fit)

    with open(output_file, "w", encoding="utf-8") as handle:
        handle.write("\n".join(all_lines) + "\n" if all_lines else "")

    report_file = output_file + FIT_REPORT_SUFFIX
    write_fit_report(
        report_file,
        {name: fit_report_entry(fit, r, p) for name, (r, p, fit) in fits.items()},
    )

    print(
        f"wrote {len(fits)} reaction(s) to {output_file}"
        + (f" ({n_failed} skipped)" if n_failed else "")
        + f"; fit report in {report_file}"
    )
    return len(fits), n_failed, fits


def validate(output_file, fits):
    """Read the written file back with pynucastro's real ReacLibLibrary
    reader and cross-check its evaluated rate against our own in-memory
    fit at the lowest, middle and highest T9 of each reaction's table --
    this checks the ASCII serialization round-trips correctly, not the
    fit quality (already reported by `convert`).
    """
    import pynucastro as pyna

    if not fits:
        print("nothing to validate (no reactions written)")
        return True

    lib = pyna.ReacLibLibrary(libfile=os.path.abspath(output_file))
    rates_by_za = {
        tuple(sorted((n.Z, n.A) for n in r.reactants + r.products)): r
        for r in lib.get_rates()
    }
    print(f"pynucastro read back {len(rates_by_za)} reaction(s)")

    all_ok = True
    for name, (reactants, products, fit) in fits.items():
        key = tuple(sorted(nuclide_z_a(x) for x in reactants + products))
        if key not in rates_by_za:
            print(f"  {name}: NOT FOUND in read-back file", file=sys.stderr)
            all_ok = False
            continue
        pynucastro_rate = rates_by_za[key]

        t9_table = fit["t9"]
        for t9 in sorted({t9_table[0], t9_table[len(t9_table) // 2], t9_table[-1]}):
            our_value = float(evaluate_fit(t9, fit["coeffs"])[0])
            their_value = pynucastro_rate.eval(t9 * 1.0e9)
            rel_diff = abs(their_value / our_value - 1.0)
            status = "OK" if rel_diff < 1e-4 else "MISMATCH"
            if status != "OK":
                all_ok = False
            print(f"  {name} @ t9={t9:g}: ours={our_value:.6e} pynucastro={their_value:.6e} [{status}]")

    return all_ok


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("x_tamu_file", help="input X(TAMU) XML file")
    parser.add_argument("-o", "--output", required=True, help="output REACLIB-format text file")
    parser.add_argument("--label", default="tamu", help="4-character REACLIB set label (default: tamu)")
    parser.add_argument(
        "--validate", action="store_true",
        help="read the output back with pynucastro's ReacLibLibrary and cross-check evaluated rates",
    )
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    _, n_failed, fits = convert(args.x_tamu_file, args.output, label=args.label)

    if args.validate:
        ok = validate(args.output, fits)
        print("validation: OK" if ok else "validation: FAILED")
        if not ok:
            sys.exit(1)

    if n_failed:
        sys.exit(1)


if __name__ == "__main__":
    main()
