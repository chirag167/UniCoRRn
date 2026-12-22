"""Fit an X rate(T9) table to REACLIB's 7-coefficient form, automatically,
with no user-supplied physics.

A REACLIB rate is a sum of "sets", each
    exp(a0 + a1/T9 + a2 T9^-1/3 + a3 T9^1/3 + a4 T9 + a5 T9^5/3 + a6 ln T9).

The fit uses two kinds of set, following the physically-constrained
forms in the JINA REACLIB database paper (Cyburt et al. 2010, ApJS 189,
240, Table 1):

    non-resonant set (flag 'n'), exactly one per fit. Its kind follows
    from the reactants:
        charge-induced (both reactants charged):
            a1 = 0, a2 = -4.2486 (Z1^2 Z2^2 A_reduced)^(1/3), a6 = -2/3
        neutron-induced (one reactant is a neutron):
            a1 = 0, a2 = 0, a6 = l, where l = 0, 1 or 2 is whichever
            fits the table best
        a0, a3, a4, a5 are fitted (4 coefficients).

    resonance-shaped set (flag 'r'), zero to MAX_RESONANCES per fit:
        a2 = a3 = a4 = a5 = 0, a6 = -3/2
        a0 (strength) and a1 = -11.6045 Er are fitted (2 coefficients),
        so the resonance energy Er (MeV) is inferred from the table (kept
        between 0 and MAX_RESONANCE_ENERGY_MEV). An
        inferred Er may match a real resonance, or may just be a term
        that helps the curve follow the data: it is a fit result, not a
        measurement.

auto_fit tries the candidates smallest first (0, 1, 2, ... resonance sets)
and keeps the first whose largest deviation from the table is within
DEVIATION_THRESHOLD_PCT. A candidate is only usable if the table has more
points than the candidate has fitted coefficients; if no usable candidate
reaches the target, the usable one with the smallest deviation is kept.
A table needs at least MIN_POINTS points (one more than the smallest
candidate's 4 coefficients).

Only two-reactant reactions (REACLIB chapters 4, 5, 6, 7) are supported.
"""

import json
import re

import numpy as np
from scipy.optimize import least_squares
from scipy.special import logsumexp

# REACLIB's own published fit-accuracy target (Cyburt et al. 2010).
DEVIATION_THRESHOLD_PCT = 5.0

_ELEMENTS = [
    "h", "he", "li", "be", "b", "c", "n", "o", "f", "ne",
    "na", "mg", "al", "si", "p", "s", "cl", "ar", "k", "ca",
    "sc", "ti", "v", "cr", "mn", "fe", "co", "ni", "cu", "zn",
    "ga", "ge", "as", "se", "br", "kr", "rb", "sr", "y", "zr",
    "nb", "mo", "tc", "ru", "rh", "pd", "ag", "cd", "in", "sn",
    "sb", "te", "i", "xe", "cs", "ba", "la", "ce", "pr", "nd",
    "pm", "sm", "eu", "gd", "tb", "dy", "ho", "er", "tm", "yb",
    "lu", "hf", "ta", "w", "re", "os", "ir", "pt", "au", "hg",
    "tl", "pb", "bi", "po", "at", "rn", "fr", "ra", "ac", "th",
    "pa", "u", "np", "pu", "am", "cm", "bk", "cf", "es", "fm",
    "md", "no", "lr", "rf", "db", "sg", "bh", "hs", "mt", "ds",
    "rg", "cn", "nh", "fl", "mc", "lv", "ts", "og",
]
_Z_BY_SYMBOL = {symbol: z for z, symbol in enumerate(_ELEMENTS, start=1)}

_SHORTHAND_ZA = {
    "n": (0, 1),
    "p": (1, 1),
    "d": (1, 2),
    "t": (1, 3),
    "a": (2, 4),
    "alpha": (2, 4),
}

_NUCLIDE_RE = re.compile(r"^([a-z]{1,2})(\d+)$")


def nuclide_z_a(name):
    """Parse a reactant/product name into (Z, A).

    Recognizes shorthand (p, d, t, a/alpha, n) and standard
    element-symbol + mass-number names (e.g. c12, ne20).
    """
    if name in _SHORTHAND_ZA:
        return _SHORTHAND_ZA[name]

    match = _NUCLIDE_RE.match(name)
    if not match:
        raise ValueError(f"cannot parse nuclide name {name!r}")
    symbol, mass_str = match.groups()
    if symbol not in _Z_BY_SYMBOL:
        raise ValueError(f"unknown element symbol {symbol!r} in nuclide name {name!r}")
    return _Z_BY_SYMBOL[symbol], int(mass_str)


PHOTON_TOKENS = frozenset({"gamma", "g", "photon"})


def strip_photon_products(products):
    """REACLIB doesn't track an emitted photon as a nuclide token at all
    (pynucastro's Nucleus class has no special case for "gamma"/"g" --
    unlike webnucleo, which does). c12(p,g)n13 is chapter 4 with tokens
    [c12, p, n13], not chapter 5 with an explicit gamma product.

    The match ignores case, so "Gamma" or "G" are dropped too.
    """
    return [p for p in products if p.strip().lower() not in PHOTON_TOKENS]


# Input names (after lowercasing) that REACLIB spells differently. REACLIB
# uses n, p, d, t for the lightest particles and element + mass number
# (he3, he4, c12, ...) for everything else.
REACLIB_NAME_ALIASES = {
    "a": "he4",
    "alpha": "he4",
    "he4": "he4",
    "h1": "p",
    "p": "p",
    "n1": "n",
    "n": "n",
    "h2": "d",
    "d": "d",
    "h3": "t",
    "t": "t",
}


def to_reaclib_name(name):
    """Translate a reactant/product name into REACLIB's spelling.

    Case is ignored. Shorthand in REACLIB_NAME_ALIASES is translated; any
    other name must be a known element symbol followed by a mass number
    (e.g. c12, ne20) and is written in lowercase.

    Raises:
        ValueError: if the name is neither an alias nor element + mass
        number (e.g. '12c', 'C-12', 'xx12').
    """
    key = name.strip().lower()
    if key in REACLIB_NAME_ALIASES:
        return REACLIB_NAME_ALIASES[key]

    match = _NUCLIDE_RE.match(key)
    if not match or match.group(1) not in _Z_BY_SYMBOL:
        raise ValueError(
            f"cannot translate nuclide name {name!r} to a REACLIB name "
            "(expected shorthand such as p, n, d, t, a/alpha, or element + "
            "mass number such as c12)"
        )
    return key


CHAPTER_BY_COUNTS = {
    (1, 1): 1, (1, 2): 2, (1, 3): 3,
    (2, 1): 4, (2, 2): 5, (2, 3): 6, (2, 4): 7,
    (3, 1): 8, (3, 2): 9, (4, 2): 10, (1, 4): 11,
}


def reaclib_chapter(reactants, products):
    key = (len(reactants), len(products))
    if key not in CHAPTER_BY_COUNTS:
        raise ValueError(
            f"no REACLIB chapter for {len(reactants)} reactants -> "
            f"{len(products)} products"
        )
    return CHAPTER_BY_COUNTS[key]


MAX_RESONANCES = 6
N_NONRESONANT_FITTED = 4
N_RESONANCE_FITTED = 2
MIN_POINTS = N_NONRESONANT_FITTED + 1
NEUTRON_L_VALUES = (0, 1, 2)

_ER_TO_A1 = -11.6045           # a1 = _ER_TO_A1 * Er[MeV]
MAX_RESONANCE_ENERGY_MEV = 20.0  # inferred Er is kept in (0, this]
_NONRES_FREE = (0, 3, 4, 5)
_RES_FREE = (0, 1)
# starting guesses for an added resonance's energy (MeV)
_ER_STARTS = (0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.5, 3.0)


def _basis(t9):
    t9 = np.asarray(t9, dtype=float)
    return np.stack(
        [np.ones_like(t9), 1.0 / t9, t9 ** (-1.0 / 3.0), t9 ** (1.0 / 3.0),
         t9, t9 ** (5.0 / 3.0), np.log(t9)],
        axis=1,
    )


def _component_log_rate(t9, coeffs):
    return _basis(t9) @ np.asarray(coeffs, dtype=float)


def evaluate_fit(t9, coeffs_list):
    """Total rate sum_i exp(set_i(T9)) of a fit, at one T9 or an array."""
    t9 = np.atleast_1d(np.asarray(t9, dtype=float))
    logs = np.stack([_component_log_rate(t9, c) for c in coeffs_list], axis=0)
    return np.exp(logsumexp(logs, axis=0))


def n_fitted_coefficients(n_resonances):
    return N_NONRESONANT_FITTED + N_RESONANCE_FITTED * n_resonances


def nonresonant_fixed(reactants, neutron_l=0):
    """Return (kind, fixed) for the non-resonant set of a two-reactant
    reaction: kind is 'charge_induced' or 'neutron_induced' and fixed maps
    coefficient index -> value for a1, a2 and a6.
    """
    if len(reactants) != 2:
        raise ValueError(
            f"only 2-reactant reactions can be fitted, got {len(reactants)} reactant(s)"
        )
    (z1, a1), (z2, a2) = nuclide_z_a(reactants[0]), nuclide_z_a(reactants[1])
    if z1 == 0 or z2 == 0:
        return "neutron_induced", {1: 0.0, 2: 0.0, 6: float(neutron_l)}
    a_reduced = a1 * a2 / (a1 + a2)
    a2_fixed = -4.2486 * (z1 * z1 * z2 * z2 * a_reduced) ** (1.0 / 3.0)
    return "charge_induced", {1: 0.0, 2: a2_fixed, 6: -2.0 / 3.0}


def _log_model(basis, sets):
    return logsumexp(np.stack([basis @ c for c in sets], axis=0), axis=0)


def _max_dev_pct(basis, log_rate, sets):
    return float(np.max(np.abs(np.expm1(_log_model(basis, sets) - log_rate))) * 100.0)


def _fit_nonresonant(basis, log_rate, fixed):
    """Linear least squares for the non-resonant set alone."""
    coeffs = np.zeros(7)
    for k, v in fixed.items():
        coeffs[k] = v
    free = list(_NONRES_FREE)
    solution, *_ = np.linalg.lstsq(basis[:, free], log_rate - basis @ coeffs, rcond=None)
    coeffs[free] = solution
    return coeffs


def _refit(basis, log_rate, sets):
    """Jointly refit every fitted coefficient of [non-resonant, resonance...]
    starting from `sets`. Resonance energies are kept between 0 and
    MAX_RESONANCE_ENERGY_MEV.
    """
    free = [(0, k) for k in _NONRES_FREE]
    free += [(i, k) for i in range(1, len(sets)) for k in _RES_FREE]
    is_er = np.array([i > 0 and k == 1 for i, k in free])
    upper = np.where(is_er, 0.0, np.inf)
    lower = np.where(is_er, _ER_TO_A1 * MAX_RESONANCE_ENERGY_MEV, -np.inf)

    def unpack(x):
        out = [s.copy() for s in sets]
        for (i, k), value in zip(free, x):
            out[i][k] = value
        return out

    def residuals(x):
        return _log_model(basis, unpack(x)) - log_rate

    def jacobian(x):
        current = unpack(x)
        logs = np.stack([basis @ c for c in current], axis=0)
        weights = np.exp(logs - logsumexp(logs, axis=0))  # each set's share of the rate
        return np.stack([weights[i] * basis[:, k] for i, k in free], axis=1)

    x0 = np.clip(np.array([sets[i][k] for i, k in free]), lower, upper)
    result = least_squares(
        residuals, x0, jac=jacobian, bounds=(lower, upper), max_nfev=600,
    )
    return unpack(result.x)


def _add_resonance(basis, log_rate, sets):
    """Add one resonance-shaped set to `sets` and refit; returns the best
    result over several starting energies, or None if every start failed.
    """
    shortfall = log_rate - _log_model(basis, sets)
    i_peak = int(np.argmax(shortfall))  # where the current fit is furthest below the data
    best = None
    for er in _ER_STARTS:
        new_set = np.zeros(7)
        new_set[1] = _ER_TO_A1 * er
        new_set[6] = -1.5
        new_set[0] = log_rate[i_peak] - basis[i_peak] @ new_set
        try:
            candidate = _refit(basis, log_rate, sets + [new_set])
        except (ValueError, FloatingPointError, np.linalg.LinAlgError):
            continue
        deviation = _max_dev_pct(basis, log_rate, candidate)
        if not np.isfinite(deviation):
            continue
        if best is None or deviation < best[0]:
            best = (deviation, candidate)
    return best


def auto_fit(rate_table, reactants):
    """Fit a rate(T9) table automatically (see the module docstring).

    Args:
        rate_table: list of (t9, rate, sigma_low, sigma_high) rows; the
            sigma entries are ignored. T9 and rate must be positive.
        reactants: the two reactant names, in REACLIB spelling.

    Returns:
        dict with:
            coeffs: list of length-7 numpy arrays, non-resonant set first.
            flags: REACLIB flag per set, 'n' then 'r' for each resonance.
            resonance_energies_mev: inferred Er per resonance set.
            nonresonant_kind: 'charge_induced' or 'neutron_induced'.
            neutron_l: the l kept for a neutron-induced set, else None.
            t9: the table's temperatures, as given.
            n_points, n_coefficients: table size and fitted coefficients.
            max_dev_pct: largest |model/table - 1| in percent.
            reached_target: max_dev_pct <= DEVIATION_THRESHOLD_PCT.
            rel_resid: array of (model/table - 1) per row.

    Raises:
        ValueError: fewer than MIN_POINTS rows, a non-positive T9 or
        rate, or not exactly two reactants.
    """
    n_points = len(rate_table)
    if n_points < MIN_POINTS:
        raise ValueError(
            f"rate table has {n_points} point(s); the REACLIB fit needs at least {MIN_POINTS}"
        )
    t9 = np.array([row[0] for row in rate_table], dtype=float)
    rate = np.array([row[1] for row in rate_table], dtype=float)
    if np.any(t9 <= 0) or np.any(rate <= 0):
        raise ValueError("T9 and rate must be positive to fit")

    basis = _basis(t9)
    log_rate = np.log(rate)

    # --- non-resonant set alone (for a neutron, keep the best l) ---
    kind, fixed = nonresonant_fixed(reactants)
    neutron_l = None
    if kind == "neutron_induced":
        trials = []
        for ell in NEUTRON_L_VALUES:
            _, fixed_l = nonresonant_fixed(reactants, ell)
            coeffs = _fit_nonresonant(basis, log_rate, fixed_l)
            trials.append((_max_dev_pct(basis, log_rate, [coeffs]), ell, coeffs))
        deviation, neutron_l, nonres = min(trials, key=lambda trial: trial[0])
    else:
        nonres = _fit_nonresonant(basis, log_rate, fixed)
        deviation = _max_dev_pct(basis, log_rate, [nonres])

    sets = [nonres]
    best = (deviation, sets)

    # --- add resonance-shaped sets while the target is missed ---
    while (
        best[0] > DEVIATION_THRESHOLD_PCT
        and len(sets) - 1 < MAX_RESONANCES
        and n_points > n_fitted_coefficients(len(sets))  # room for one more resonance
    ):
        added = _add_resonance(basis, log_rate, sets)
        if added is None:
            break
        deviation, sets = added
        if deviation < best[0]:
            best = (deviation, sets)

    max_dev_pct, chosen = best
    n_resonances = len(chosen) - 1
    return {
        "coeffs": chosen,
        "flags": ["n"] + ["r"] * n_resonances,
        "resonance_energies_mev": [float(s[1] / _ER_TO_A1) for s in chosen[1:]],
        "nonresonant_kind": kind,
        "neutron_l": neutron_l,
        "t9": [float(t) for t in t9],
        "n_points": n_points,
        "n_coefficients": n_fitted_coefficients(n_resonances),
        "max_dev_pct": max_dev_pct,
        "reached_target": max_dev_pct <= DEVIATION_THRESHOLD_PCT,
        "rel_resid": np.expm1(_log_model(basis, chosen) - log_rate),
    }


def fit_report_entry(fit, reactants, products):
    """JSON-serializable summary of one auto_fit result, for .fit.json."""
    sets = []
    resonance_energies = iter(fit["resonance_energies_mev"])
    for flag, coeffs in zip(fit["flags"], fit["coeffs"]):
        entry = {
            "flag": flag,
            "kind": "resonance" if flag == "r" else f"nonresonant_{fit['nonresonant_kind']}",
            "coefficients": [float(c) for c in coeffs],
        }
        if flag == "r":
            entry["inferred_resonance_energy_mev"] = next(resonance_energies)
        sets.append(entry)
    return {
        "reactants": list(reactants),
        "products": list(products),
        "n_points": fit["n_points"],
        "n_fitted_coefficients": fit["n_coefficients"],
        "max_deviation_pct": fit["max_dev_pct"],
        "reached_target": fit["reached_target"],
        "neutron_l": fit["neutron_l"],
        "sets": sets,
    }


FIT_REPORT_SUFFIX = ".fit.json"


def write_fit_report(path, entries):
    """Write the per-reaction fit summaries as JSON."""
    report = {
        "description": "UniCoRRn automatic REACLIB fit report",
        "note": "Inferred resonance energies are fit results, not measurements.",
        "target_max_deviation_pct": DEVIATION_THRESHOLD_PCT,
        "reactions": entries,
    }
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2)
        handle.write("\n")
