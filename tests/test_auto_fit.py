"""The automatic REACLIB fit (no user-supplied physics) and how
xml_to_reaclib.py and csv_to_xml.py use it."""

import json

import numpy as np
import pytest
import xmlcoll.coll as xc

import csv_to_xml
import xml_to_reaclib
from unicorrn.reaclib_fit import (
    MAX_RESONANCES,
    MIN_POINTS,
    auto_fit,
    evaluate_fit,
    n_fitted_coefficients,
    nonresonant_fixed,
)
from unicorrn.reaction import build_reaction_item, read_collection

T9 = np.geomspace(0.02, 10.0, 30)


def _nonres(reactants, a0=18.0, a345=(-2.0, 0.3, -0.02), neutron_l=0):
    _, fixed = nonresonant_fixed(reactants, neutron_l)
    return np.array([a0, 0.0, fixed[2], *a345, fixed[6]])


def _res(strength, er):
    return np.array([strength, -11.6045 * er, 0, 0, 0, 0, -1.5])


def _table(sets, t9=T9):
    return [(float(t), float(r), None, None) for t, r in zip(t9, evaluate_fit(t9, sets))]


# --- the fit itself ---------------------------------------------------------

def test_set_kind_follows_from_reactants():
    kind, fixed = nonresonant_fixed(["c12", "p"])
    assert kind == "charge_induced" and fixed[1] == 0 and fixed[6] == pytest.approx(-2 / 3)
    assert fixed[2] == pytest.approx(-4.2486 * (36 * 12 / 13) ** (1 / 3))
    kind, fixed = nonresonant_fixed(["fe56", "n"], neutron_l=1)
    assert kind == "neutron_induced" and fixed == {1: 0.0, 2: 0.0, 6: 1.0}


def test_smooth_rate_needs_only_the_nonresonant_set():
    fit = auto_fit(_table([_nonres(["c12", "p"])]), ["c12", "p"])
    assert fit["flags"] == ["n"] and fit["resonance_energies_mev"] == []
    assert fit["n_coefficients"] == 4 and fit["reached_target"]
    assert fit["max_dev_pct"] < 1e-6


def test_resonance_energy_is_inferred_from_the_table():
    fit = auto_fit(_table([_nonres(["c12", "p"]), _res(8.0, 0.42)]), ["c12", "p"])
    assert fit["flags"] == ["n", "r"]
    assert fit["resonance_energies_mev"] == pytest.approx([0.42], abs=1e-3)
    assert fit["n_coefficients"] == 6 and fit["reached_target"]
    # the resonance set has the narrow-resonance shape
    res = fit["coeffs"][1]
    assert list(res[2:6]) == [0, 0, 0, 0] and res[6] == -1.5


def test_two_resonances_reach_the_target():
    sets = [_nonres(["o16", "he4"], a0=24.0), _res(4.5, 0.89), _res(9.5, 2.2)]
    fit = auto_fit(_table(sets), ["o16", "he4"])
    assert fit["reached_target"] and 2 <= len(fit["resonance_energies_mev"]) <= MAX_RESONANCES
    assert any(abs(e - 0.89) < 0.02 for e in fit["resonance_energies_mev"])
    assert any(abs(e - 2.2) < 0.05 for e in fit["resonance_energies_mev"])


@pytest.mark.parametrize("ell", [0, 1, 2])
def test_neutron_l_is_chosen_by_best_fit(ell):
    reactants = ["fe56", "n"]
    fit = auto_fit(_table([_nonres(reactants, a0=12.0, neutron_l=ell)]), reactants)
    assert fit["nonresonant_kind"] == "neutron_induced"
    assert fit["neutron_l"] == ell and fit["flags"] == ["n"]


def test_charged_reaction_has_no_neutron_l():
    assert auto_fit(_table([_nonres(["c12", "p"])]), ["c12", "p"])["neutron_l"] is None


def test_fewer_than_five_points_is_an_error():
    table = _table([_nonres(["c12", "p"])], t9=np.geomspace(0.1, 5, MIN_POINTS - 1))
    with pytest.raises(ValueError, match="at least 5"):
        auto_fit(table, ["c12", "p"])


def test_small_table_never_gets_more_coefficients_than_it_can_support():
    # 6 points: only the 4-coefficient candidate is usable (6 needs 7 points)
    sets = [_nonres(["c12", "p"]), _res(8.0, 0.42)]
    fit = auto_fit(_table(sets, t9=np.geomspace(0.05, 5, 6)), ["c12", "p"])
    assert fit["n_coefficients"] == 4 < fit["n_points"]
    assert not fit["reached_target"]          # best usable fit is kept anyway


def test_candidate_sizes():
    assert [n_fitted_coefficients(k) for k in range(MAX_RESONANCES + 1)] == [4, 6, 8, 10, 12, 14, 16]


@pytest.mark.parametrize("reactants", [["c12"], ["he4", "he4", "he4"]])
def test_only_two_reactants(reactants):
    with pytest.raises(ValueError):
        auto_fit(_table([_nonres(["c12", "p"])]), reactants)


# --- xml_to_reaclib.py ---------------------------------------------------------

def _write_x(path, table, reactants=("c12", "p"), products=("n13", "gamma")):
    collection = xc.Collection()
    collection.add_item(build_reaction_item(
        name="test_rxn", reactants=list(reactants), products=list(products), rate_table=table,
    ))
    collection.write_to_xml(str(path))


def test_reaclib_output_flags_report_and_exit_0(tmp_path, capsys):
    x_file, out = tmp_path / "x.xml", tmp_path / "out.reaclib"
    _write_x(x_file, _table([_nonres(["c12", "p"]), _res(8.0, 0.42)]))

    xml_to_reaclib.main([str(x_file), "-o", str(out)])     # no SystemExit -> exit 0

    lines = out.read_text().split("\n")
    set_lines = [l for l in lines if l.startswith("     c12  p    n13")]
    assert [l[47] for l in set_lines] == ["n", "r"]          # REACLIB flag column
    err = capsys.readouterr().err
    assert "inferred resonance energies (MeV): 0.420" in err and "not measurements" in err

    report = json.loads((tmp_path / "out.reaclib.fit.json").read_text())
    entry = report["reactions"]["test_rxn"]
    assert entry["n_fitted_coefficients"] == 6 and entry["reached_target"]
    assert [s["flag"] for s in entry["sets"]] == ["n", "r"]
    assert entry["sets"][1]["inferred_resonance_energy_mev"] == pytest.approx(0.42, abs=1e-3)
    assert len(entry["sets"][0]["coefficients"]) == 7


def test_reaclib_deviation_is_written_with_warning_exit_0(tmp_path, capsys):
    x_file, out = tmp_path / "x.xml", tmp_path / "out.reaclib"
    sets = [_nonres(["c12", "p"]), _res(8.0, 0.42)]
    _write_x(x_file, _table(sets, t9=np.geomspace(0.05, 5, 6)))

    xml_to_reaclib.main([str(x_file), "-o", str(out)])     # exit 0

    assert "DEVIATION: test_rxn" in capsys.readouterr().err
    assert "c12  p    n13" in out.read_text()


def test_reaclib_skips_small_table_exit_1(tmp_path, capsys):
    x_file, out = tmp_path / "x.xml", tmp_path / "out.reaclib"
    _write_x(x_file, _table([_nonres(["c12", "p"])], t9=np.geomspace(0.1, 5, 4)))

    with pytest.raises(SystemExit) as exc:
        xml_to_reaclib.main([str(x_file), "-o", str(out)])

    assert exc.value.code == 1
    assert "error: skipping test_rxn" in capsys.readouterr().err
    assert "n13" not in out.read_text()


def test_reaclib_translates_names_in_output(tmp_path):
    x_file, out = tmp_path / "x.xml", tmp_path / "out.reaclib"
    _write_x(x_file, _table([_nonres(["o16", "he4"])]), reactants=("O16", "alpha"), products=("Ne20", "Gamma"))
    xml_to_reaclib.main([str(x_file), "-o", str(out)])
    assert "o16  he4  ne20" in out.read_text()


def test_reaclib_skips_untranslatable_name(tmp_path, capsys):
    x_file, out = tmp_path / "x.xml", tmp_path / "out.reaclib"
    _write_x(x_file, _table([_nonres(["c12", "p"])]), reactants=("12C", "p"))
    with pytest.raises(SystemExit) as exc:
        xml_to_reaclib.main([str(x_file), "-o", str(out)])
    assert exc.value.code == 1
    assert "error: skipping test_rxn" in capsys.readouterr().err


def test_reaclib_validate_round_trips_through_pynucastro(tmp_path, capsys):
    x_file, out = tmp_path / "x.xml", tmp_path / "out.reaclib"
    _write_x(x_file, _table([_nonres(["c12", "p"]), _res(8.0, 0.42)]))
    xml_to_reaclib.main([str(x_file), "-o", str(out), "--validate"])
    assert "validation: OK" in capsys.readouterr().out


# --- old X files and csv_to_xml.py ----------------------------------------------

def test_old_mechanism_entries_are_ignored_with_a_note(tmp_path, capsys):
    x_file = tmp_path / "old.xml"
    item = build_reaction_item("test_rxn", ["c12", "p"], ["n13", "gamma"], _table([_nonres(["c12", "p"])]))
    item.update_properties({
        ("mechanism", "type", "000"): "narrow_resonant",
        ("mechanism", "er", "000"): 2.42,
    })
    collection = xc.Collection()
    collection.add_item(item)
    collection.write_to_xml(str(x_file))

    reactions = read_collection(str(x_file))

    assert reactions[0]["ignored_legacy"] and "mechanisms" not in reactions[0]
    assert "ignored mechanism entries in 1 reaction(s)" in capsys.readouterr().err


def _csv_args(tmp_path, n_points):
    csv_file = tmp_path / "rate.csv"
    csv_file.write_text("t9,value\n" + "".join(f"{0.1 * (k + 1)},{1e-5 * (k + 1)}\n" for k in range(n_points)))
    return [str(csv_file), "test_rxn", "--reactants", "c12,p", "--products", "n13,gamma",
            "-o", str(tmp_path / "x.xml")]


def test_csv_to_xml_warns_on_small_table_but_writes(tmp_path, capsys):
    csv_to_xml.main(_csv_args(tmp_path, 4))                # returns normally: exit 0
    assert "need at least 5" in capsys.readouterr().err
    assert (tmp_path / "x.xml").exists()


def test_csv_to_xml_no_warning_with_five_points(tmp_path, capsys):
    csv_to_xml.main(_csv_args(tmp_path, 5))
    assert "warning" not in capsys.readouterr().err


def test_csv_to_xml_has_no_mechanisms_option(tmp_path):
    with pytest.raises(SystemExit) as exc:
        csv_to_xml.main(_csv_args(tmp_path, 5) + ["--mechanisms", "m.json"])
    assert exc.value.code == 2
