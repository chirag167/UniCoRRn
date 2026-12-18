"""Compute a reaction's Q-value from AME2020 atomic mass excesses, as
shipped with pynucastro (pynucastro/nucdata/AtomicMassEvaluation/
mass_excess2020.txt):

    Q = sum(mass excess of reactants) - sum(mass excess of products)

Using atomic (not nuclear) mass excesses is exact only when charge is
conserved among the nuclides, so a reaction whose nuclides don't conserve
Z and A (one involving electrons, positrons or neutrinos) is rejected
rather than given a wrong Q. Emitted or absorbed photons (gamma, g,
photon; any case) have no mass and are left out of the sum.

All converters (Webnucleo, REACLIB, STARLIB) take their Q-value from here;
there is no user-supplied Q.
"""

from unicorrn.reaclib_fit import strip_photon_products, to_reaclib_name

MASS_SOURCE = "AME2020"


def _mass_excess_and_za(name):
    """Return (mass excess in MeV, Z, A) for one nuclide name."""
    import pynucastro as pyna  # imported here: slow, and only needed for Q

    reaclib_name = to_reaclib_name(name)  # raises ValueError if untranslatable
    try:
        nucleus = pyna.Nucleus(reaclib_name)
        mass_excess = nucleus.dm
    except Exception as exc:  # pynucastro raises KeyError and others for unknown nuclides
        raise ValueError(
            f"no {MASS_SOURCE} mass for {name!r} ({type(exc).__name__}: {exc})"
        ) from exc
    if mass_excess is None:
        raise ValueError(f"no {MASS_SOURCE} mass for {name!r}")
    return float(mass_excess), nucleus.Z, nucleus.A


def compute_q_value(reactants, products):
    """Q-value in MeV of reactants -> products from AME2020 mass excesses.

    Raises:
        ValueError: if a name can't be translated, has no AME2020 mass,
        or the nuclides don't conserve Z and A.
    """
    reactant_data = [_mass_excess_and_za(r) for r in strip_photon_products(reactants)]
    product_data = [_mass_excess_and_za(p) for p in strip_photon_products(products)]

    z_in, a_in = sum(d[1] for d in reactant_data), sum(d[2] for d in reactant_data)
    z_out, a_out = sum(d[1] for d in product_data), sum(d[2] for d in product_data)
    if (z_in, a_in) != (z_out, a_out):
        raise ValueError(
            f"Z/A not conserved (Z {z_in} -> {z_out}, A {a_in} -> {a_out}); "
            "can't compute Q from atomic mass excesses"
        )

    return sum(d[0] for d in reactant_data) - sum(d[0] for d in product_data)
