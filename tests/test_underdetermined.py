"""Underdetermined REACLIB fits: the check itself, xml_to_reaclib.py's
warning and exit status, and csv_to_xml.py's early warning."""

import json
import os

import pytest
import xmlcoll.coll as xc

import csv_to_xml
import xml_to_reaclib
from unicorrn.reaclib_fit import floated_param_count, is_underdetermined
from unicorrn.reaction import build_reaction_item

RESONANT = {"type": "narrow_resonant", "er": 2.42}
CHARGED = {"type": "charge_induced_nonresonant", "l": 1}
CHARGED_S0 = {"type": "charge_induced_nonresonant", "l": 1, "s0": 1.0}
NEUTRON = {"type": "neutron_induced_nonresonant", "l": 0}

# smooth fabricated table, enough points for every mechanism mix below
TABLE = [(t9, 1e-3 * t9 ** 2, None, None) for t9 in (0.1, 0.2, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0)]


@pytest.mark.parametrize(
    "mechanisms, expected",
    [
        ([RESONANT], 1),
        ([CHARGED], 4),
        ([CHARGED_S0], 3),
        ([NEUTRON], 4),
        ([RESONANT, CHARGED], 5),
    ],
)
def test_floated_param_count(mechanisms, expected):
    assert floated_param_count(mechanisms) == expected


@pytest.mark.parametrize("n_points, expected", [(4, True), (5, True), (6, False)])
def test_is_underdetermined_includes_equal(n_points, expected):
    assert is_underdetermined(n_points, [RESONANT, CHARGED]) is expected


def _write_x(path, n_points, reactants=("c12", "p"), products=("n13", "gamma")):
    collection = xc.Collection()
    collection.add_item(build_reaction_item(
        name="test_rxn",
        reactants=list(reactants),
        products=list(products),
        rate_table=TABLE[:n_points],
        mechanisms=[RESONANT, CHARGED],
        q_value_mev=1.9435,
    ))
    collection.write_to_xml(str(path))


@pytest.mark.parametrize("n_points", [4, 5])
def test_reaclib_writes_warns_and_exits_1_when_underdetermined(tmp_path, capsys, n_points):
    x_file, out = tmp_path / "x.xml", tmp_path / "out.reaclib"
    _write_x(x_file, n_points)

    with pytest.raises(SystemExit) as exc:
        xml_to_reaclib.main([str(x_file), "-o", str(out)])

    assert exc.value.code == 1
    assert "UNDERDETERMINED: test_rxn" in capsys.readouterr().err
    assert "c12  p    n13" in out.read_text()  # still written


def test_reaclib_no_warning_and_exit_0_when_determined(tmp_path, capsys):
    x_file, out = tmp_path / "x.xml", tmp_path / "out.reaclib"
    _write_x(x_file, 6)

    xml_to_reaclib.main([str(x_file), "-o", str(out)])  # no SystemExit

    assert "UNDERDETERMINED" not in capsys.readouterr().err


def test_reaclib_translates_names_in_output(tmp_path):
    x_file, out = tmp_path / "x.xml", tmp_path / "out.reaclib"
    _write_x(x_file, 8, reactants=("O16", "alpha"), products=("Ne20", "Gamma"))

    xml_to_reaclib.main([str(x_file), "-o", str(out)])

    assert "o16  he4  ne20" in out.read_text()


def test_reaclib_skips_untranslatable_name(tmp_path, capsys):
    x_file, out = tmp_path / "x.xml", tmp_path / "out.reaclib"
    _write_x(x_file, 8, reactants=("12C", "p"))

    with pytest.raises(SystemExit) as exc:
        xml_to_reaclib.main([str(x_file), "-o", str(out)])

    assert exc.value.code == 1
    assert "error: skipping test_rxn" in capsys.readouterr().err
    assert "n13" not in out.read_text()


def _run_csv_to_xml(tmp_path, n_points):
    csv_file = tmp_path / "rate.csv"
    csv_file.write_text(
        "t9,value\n" + "".join(f"{t9},{rate}\n" for t9, rate, *_ in TABLE[:n_points])
    )
    mech_file = tmp_path / "mech.json"
    mech_file.write_text(json.dumps([RESONANT, CHARGED]))
    out = tmp_path / "x.xml"
    csv_to_xml.main([
        str(csv_file), "test_rxn",
        "--reactants", "c12,p", "--products", "n13,gamma",
        "--mechanisms", str(mech_file), "-o", str(out),
    ])  # returns normally: exit status 0
    return out


def test_csv_to_xml_warns_but_writes(tmp_path, capsys):
    out = _run_csv_to_xml(tmp_path, 5)
    assert "warning: test_rxn" in capsys.readouterr().err
    assert os.path.exists(out)


def test_csv_to_xml_no_warning_when_determined(tmp_path, capsys):
    _run_csv_to_xml(tmp_path, 6)
    assert "warning" not in capsys.readouterr().err
