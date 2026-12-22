"""Build and parse X reaction-rate items on top of xmlcoll.

X is the generic reaction-rate format; a given file is one lab's or one
evaluation's instance of it (e.g. X(TAMU)), identified by its own `lab`
property rather than by this package's name.

One reaction (one lab, one version) is one xmlcoll Item. Because xmlcoll
properties are scalars keyed by (name, tag1..tag5), reactant/product lists
and the rate(t9) table are flattened into indexed/tagged properties rather
than stored as native XML lists:

    ('reactant', '1')            -> 'c12'
    ('reactant', '2')            -> 'p'
    ('product', '1')             -> 'n13'
    ('product', '2')             -> 'gamma'
    ('rate', 't9', '000')        -> 0.01
    ('rate', 'value', '000')     -> 1.2e-22
    ('rate', 'sigma_low', '000') -> 1.0e-22
    ('rate', 'sigma_high', '000')-> 1.5e-22

Row index is zero-padded (3 digits) so table rows sort correctly as
strings.

X holds only what the user provides: the rate table, the reaction, and
provenance. Nothing a converter can work out is stored:
    - no Q-value: every converter computes it from AME2020 masses
      (unicorrn.qvalue);
    - no fitting input: the REACLIB fit is built automatically from the
      table and the reactants (unicorrn.reaclib_fit).

X files written by earlier versions carried ('mechanism', field, index)
properties describing the fit's components. They are no longer used:
read_reaction_item ignores them and reports that it did so.
"""

import xmlcoll.coll as xc

FORMAT_NAME = "X"
FORMAT_VERSION = "0.2"

_ROW_WIDTH = 3

STARLIB_FLAGS = frozenset({"v", "w", "g"})

_LEGACY_PREFIXES = frozenset({"mechanism"})


def build_reaction_item(
    name,
    reactants,
    products,
    rate_table,
    source=None,
    evaluator=None,
    date=None,
    status=None,
    starlib_flag=None,
):
    """Build an xmlcoll Item representing one reaction rate.

    Args:
        name: unique item name, e.g. "c12_pg_n13".
        reactants: ordered list of reactant names, e.g. ["c12", "p"].
        products: ordered list of product names, e.g. ["n13", "gamma"].
        rate_table: list of (t9, rate, sigma_low, sigma_high) rows.
            sigma_low/sigma_high may be None if not available.
        source, evaluator, date, status: optional metadata.
        starlib_flag: optional STARLIB interaction flag, one of
            STARLIB_FLAGS ('v' reverse/detailed balance, 'w' weak,
            'g' gamma-ray transition); None means blank.

    Returns:
        xmlcoll.coll.Item
    """
    item = xc.Item(name)
    props = {}

    for i, reactant in enumerate(reactants, start=1):
        props[("reactant", str(i))] = reactant
    for i, product in enumerate(products, start=1):
        props[("product", str(i))] = product

    if starlib_flag is not None:
        if starlib_flag not in STARLIB_FLAGS:
            raise ValueError(
                f"starlib_flag must be one of {sorted(STARLIB_FLAGS)}, got {starlib_flag!r}"
            )
        props["starlib_flag"] = starlib_flag
    if source is not None:
        props["source"] = source
    if evaluator is not None:
        props["evaluator"] = evaluator
    if date is not None:
        props["date"] = date
    if status is not None:
        props["status"] = status

    for i, (t9, rate, sigma_low, sigma_high) in enumerate(rate_table):
        idx = str(i).zfill(_ROW_WIDTH)
        props[("rate", "t9", idx)] = t9
        props[("rate", "value", idx)] = rate
        if sigma_low is not None:
            props[("rate", "sigma_low", idx)] = sigma_low
        if sigma_high is not None:
            props[("rate", "sigma_high", idx)] = sigma_high

    item.update_properties(props)
    return item


def read_reaction_item(item):
    """Parse an Item built by build_reaction_item back into plain Python data.

    Returns:
        dict with keys: name, reactants, products, rate_table, meta,
        ignored_legacy. rate_table is a list of (t9, rate, sigma_low,
        sigma_high) float tuples, sorted by row index; sigma entries are
        None if absent. ignored_legacy is True if the item carried
        properties from an earlier X version (mechanism entries) that
        were skipped.

    Raises:
        ValueError: if a property has a tuple key with an unrecognized
        prefix -- this fails loudly rather than silently dropping data
        a future property type forgot to teach this function about.
    """
    props = item.get_properties()

    reactants, products, meta, rows = {}, {}, {}, {}
    ignored_legacy = False

    for key, value in props.items():
        if isinstance(key, tuple) and key[0] == "reactant":
            reactants[int(key[1])] = value
        elif isinstance(key, tuple) and key[0] == "product":
            products[int(key[1])] = value
        elif isinstance(key, tuple) and key[0] == "rate":
            field, idx = key[1], int(key[2])
            rows.setdefault(idx, {})[field] = value
        elif isinstance(key, tuple) and key[0] in _LEGACY_PREFIXES:
            ignored_legacy = True
        elif not isinstance(key, tuple):
            meta[key] = value
        else:
            raise ValueError(f"read_reaction_item: unrecognized property key {key!r}")

    rate_table = [
        (
            float(rows[idx]["t9"]),
            float(rows[idx]["value"]),
            float(rows[idx]["sigma_low"]) if "sigma_low" in rows[idx] else None,
            float(rows[idx]["sigma_high"]) if "sigma_high" in rows[idx] else None,
        )
        for idx in sorted(rows)
    ]

    return {
        "name": item.get_name(),
        "reactants": [reactants[i] for i in sorted(reactants)],
        "products": [products[i] for i in sorted(products)],
        "rate_table": rate_table,
        "meta": meta,
        "ignored_legacy": ignored_legacy,
    }


def read_collection(path):
    """Read every reaction in an X file. Returns a list of reaction dicts
    (see read_reaction_item) in file order, and prints one note to stderr
    if entries from an earlier X version were ignored.
    """
    import sys

    collection = xc.Collection()
    collection.update_from_xml(path)
    reactions = [read_reaction_item(item) for item in collection.get().values()]
    n_legacy = sum(1 for r in reactions if r["ignored_legacy"])
    if n_legacy:
        print(
            f"note: {path}: ignored mechanism entries in {n_legacy} reaction(s); "
            "they are no longer used (the REACLIB fit is built automatically)",
            file=sys.stderr,
        )
    return reactions
