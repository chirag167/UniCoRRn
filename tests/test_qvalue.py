"""Q-values from AME2020 masses, and their use in every converter."""

import pytest
import xmlcoll.coll as xc

import convert_to_webnucleo
from unicorrn.qvalue import compute_q_value
from unicorrn.reaction import build_reaction_item


@pytest.mark.parametrize(
    "reactants, products, expected",
    [
        (["c12", "p"], ["n13", "gamma"], 1.94349),
        (["o16", "he4"], ["ne20", "gamma"], 4.72985),
        (["C12", "alpha"], ["O16", "G"], 7.16192),  # case and aliases
    ],
)
def test_known_q_values(reactants, products, expected):
    assert compute_q_value(reactants, products) == pytest.approx(expected, abs=1e-5)


@pytest.mark.parametrize(
    "reactants, products",
    [
        (["c12", "p"], ["n14", "gamma"]),    # A not conserved
        (["c12", "n"], ["n13", "gamma"]),    # Z not conserved
        (["c12", "p"], ["electron"]),        # not a nuclide
        (["c12", "p"], ["xx13"]),            # unknown element
        (["c12", "p"], ["c200"]),            # no AME2020 mass
    ],
)
def test_uncomputable_q_raises(reactants, products):
    with pytest.raises(ValueError):
        compute_q_value(reactants, products)


def _write_x(path, reactants, products):
    collection = xc.Collection()
    collection.add_item(build_reaction_item(
        name="test_rxn", reactants=reactants, products=products,
        rate_table=[(0.1, 1e-10, None, None), (1.0, 1e-3, None, None)],
        mechanisms=[{"type": "narrow_resonant", "er": 1.0}],
    ))
    collection.write_to_xml(str(path))


def test_webnucleo_source_has_computed_q(tmp_path):
    x_file, out = tmp_path / "x.xml", tmp_path / "wn.xml"
    _write_x(x_file, ["c12", "p"], ["n13", "gamma"])
    convert_to_webnucleo.main([str(x_file), "-o", str(out)])
    assert "Q = 1.94349 MeV (AME2020)" in out.read_text()


def test_webnucleo_skips_and_exits_1_when_q_fails(tmp_path, capsys):
    x_file, out = tmp_path / "x.xml", tmp_path / "wn.xml"
    _write_x(x_file, ["c12", "p"], ["n14", "gamma"])
    with pytest.raises(SystemExit) as exc:
        convert_to_webnucleo.main([str(x_file), "-o", str(out)])
    assert exc.value.code != 0
    assert "error: skipping test_rxn" in capsys.readouterr().err
