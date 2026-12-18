"""STARLIB conversion: grid, interpolation, uncertainties, extrapolation,
header layout, number formatting, warnings/exit codes and --validate."""

import math

import pytest
import xmlcoll.coll as xc

import csv_to_xml
import xml_to_starlib
from unicorrn.reaction import build_reaction_item, read_reaction_item
from unicorrn.starlib import (
    STARLIB_GRID,
    check_rate_table,
    format_data_line,
    format_header,
    order_species,
    read_starlib,
    regrid,
)

RESONANT = {"type": "narrow_resonant", "er": 0.5}


def _row(t9, rate, low=None, high=None):
    return (t9, rate, low, high)


# --- grid and ordering ---------------------------------------------------

def test_grid_matches_starlib_v610():
    assert len(STARLIB_GRID) == 60
    assert STARLIB_GRID[0] == 0.001 and STARLIB_GRID[-1] == 10.0
    assert list(STARLIB_GRID) == sorted(STARLIB_GRID)
    assert [0.016, 0.018, 0.020, 0.025] == list(STARLIB_GRID[15:19])


def test_order_species_by_a_then_z():
    assert order_species(["c12", "p"]) == ["p", "c12"]
    assert order_species(["p", "n"]) == ["n", "p"]
    assert order_species(["c8", "he4"]) == ["he4", "c8"]
    assert order_species(["he3", "t"]) == ["t", "he3"]


# --- interpolation and f.u. ----------------------------------------------

def test_loglog_interpolation_of_rate_and_bounds():
    rows = check_rate_table([
        _row(0.01, 1e-20, 0.5e-20, 2e-20),
        _row(0.02, 1e-16, 0.8e-16, 1.25e-16),
    ])
    points = {round(p["t9"], 6): p for p in regrid(rows, extra_fu=10)}

    p = points[0.016]
    frac = math.log(0.016 / 0.01) / math.log(2)
    assert p["rate"] == pytest.approx(1e-20 * (1e4) ** frac)
    low = 0.5e-20 * (0.8e-16 / 0.5e-20) ** frac
    high = 2e-20 * (1.25e-16 / 2e-20) ** frac
    assert p["fu"] == pytest.approx(math.sqrt(high / low))
    assert p["fu_from_bounds"]

    exact = points[0.01]
    assert exact["rate"] == 1e-20                   # your value, not sqrt(low*high)
    assert exact["fu"] == pytest.approx(2.0)        # sqrt(2e-20 / 0.5e-20)


def test_missing_bounds_use_extra_fu():
    rows = check_rate_table([
        _row(0.01, 1e-20, 0.5e-20, 2e-20),
        _row(0.02, 1e-16),                     # no bounds
        _row(0.04, 1e-12, 0.5e-12, None),      # only one bound
        _row(0.05, 1e-11, 0.5e-11, 2e-11),
        _row(0.06, 1e-10, 0.5e-10, 2e-10),
    ])
    points = {round(p["t9"], 6): p for p in regrid(rows, extra_fu=7)}
    assert points[0.016]["fu"] == 7 and not points[0.016]["fu_from_bounds"]  # next to a row without bounds
    assert points[0.02]["fu"] == 7
    assert points[0.03]["fu"] == 7
    assert points[0.04]["fu"] == 7
    assert points[0.05]["fu"] == pytest.approx(2.0)


def test_outside_range_is_marked_for_extrapolation():
    rows = check_rate_table([_row(0.1, 1.0, 0.5, 2.0), _row(1.0, 2.0, 1.0, 4.0)])
    points = regrid(rows, extra_fu=10)
    outside = [p for p in points if p["origin"] == "extrapolated"]
    assert all(p["t9"] < 0.1 or p["t9"] > 1.0 for p in outside)
    assert all(p["fu"] == 10 and p["rate"] is None for p in outside)
    assert len(outside) == 60 - sum(1 for t in STARLIB_GRID if 0.1 <= t <= 1.0)


@pytest.mark.parametrize(
    "table",
    [
        [_row(0.1, 0.0), _row(1.0, 1.0)],
        [_row(0.1, 1.0, 2.0, 1.0), _row(1.0, 1.0)],
        [_row(0.1, 1.0), _row(0.1, 2.0)],
        [_row(0.1, 1.0, -1.0, 2.0), _row(1.0, 1.0)],
    ],
)
def test_bad_tables_raise(table):
    with pytest.raises(ValueError):
        check_rate_table(table)


# --- number and header formatting -----------------------------------------

def test_data_line_format_matches_starlib():
    assert format_data_line(0.01, 1.179e-19, 1.102) == ("1.00E-02     1.179E-19     1.102E+00", False)


def test_underflow_written_as_zero_with_fu_one():
    assert format_data_line(0.001, 3e-120, 10.0) == ("1.00E-03     0.000E+00     1.000E+00", False)


def test_overflow_clamped():
    line, clamped = format_data_line(10.0, 5e120, 10.0)
    assert line == "1.00E+01     9.999E+99     1.000E+01" and clamped


def test_header_matches_real_starlib_entry():
    # 12C(p,g)13N header from starlib_v610_120222.dat, label 'nacr'
    real = "4        p  c12  n13                       nacr      1.94349e+00      "
    assert format_header(4, ["p", "c12", "n13"], "nacr", None, 1.94349) == real


def test_header_flag_and_short_label_positions():
    line = format_header(1, ["n", "p"], "ec", "w", -0.0190)
    assert len(line) == 70
    assert line[43:47] == "  ec" and line[47] == "w"
    assert line[52:64] == "-1.90000e-02"


# --- the CLI ---------------------------------------------------------------

FULL_GRID_TABLE = [_row(t, 1e-3 * t ** 2, 0.9e-3 * t ** 2, 1.2e-3 * t ** 2) for t in STARLIB_GRID]


def _write_x(path, rate_table, mechanisms=(RESONANT,), reactants=("c12", "p"),
             products=("n13", "gamma"), starlib_flag=None):
    collection = xc.Collection()
    collection.add_item(build_reaction_item(
        name="test_rxn", reactants=list(reactants), products=list(products),
        rate_table=rate_table, mechanisms=list(mechanisms), starlib_flag=starlib_flag,
    ))
    collection.write_to_xml(str(path))


def _run(tmp_path, *extra):
    out = tmp_path / "out.starlib"
    xml_to_starlib.main([str(tmp_path / "x.xml"), "-o", str(out), *extra])
    return out


def test_full_grid_table_needs_no_extrapolation_and_validates(tmp_path, capsys):
    _write_x(tmp_path / "x.xml", FULL_GRID_TABLE)
    out = _run(tmp_path, "--label", "tamu", "--validate")   # no SystemExit -> exit 0
    err = capsys.readouterr()
    assert "extrapolated" not in err.err
    assert "validation: OK" in err.out
    entry = read_starlib(out)[0]
    assert entry["species"] == ["p", "c12", "n13"]
    assert entry["label"] == "tamu" and entry["flag"] == ""
    assert entry["q_value_mev"] == pytest.approx(1.94349)
    assert entry["rows"][45] == ("1.00E+00", "1.000E-03", f"{math.sqrt(1.2 / 0.9):.3E}")


def test_extrapolation_uses_fit_and_extra_fu(tmp_path, capsys):
    # an exactly-resonant table, so the 1-parameter fit is perfect
    er, a0 = 0.5, 2.0
    rate = lambda t: math.exp(a0 - 11.6045 * er / t - 1.5 * math.log(t))
    table = [_row(t, rate(t), 0.9 * rate(t), 1.1 * rate(t)) for t in (0.5, 0.7, 1.0, 1.5, 2.0)]
    _write_x(tmp_path / "x.xml", table)
    out = _run(tmp_path, "--label", "tamu", "--extra-fu", "3")
    err = capsys.readouterr().err
    assert "extrapolated with the REACLIB fit" in err and "--extra-fu = 3" in err
    rows = {float(r[0]): r for r in read_starlib(out)[0]["rows"]}
    assert float(rows[10.0][1]) == pytest.approx(rate(10.0), rel=1e-3)
    assert rows[10.0][2] == "3.000E+00"
    assert rows[0.001] == ("1.00E-03", "0.000E+00", "1.000E+00")   # underflow


def test_bad_extrapolation_fit_warns_and_exits_1(tmp_path, capsys):
    _write_x(tmp_path / "x.xml", [_row(0.1, 1e-5, 0.9e-5, 1.1e-5)])  # 1 point, 1 parameter
    with pytest.raises(SystemExit) as exc:
        _run(tmp_path, "--label", "tamu")
    assert exc.value.code == 1
    assert "UNDERDETERMINED" in capsys.readouterr().err


def test_no_uncertainties_warns_but_exits_0(tmp_path, capsys):
    _write_x(tmp_path / "x.xml", [_row(t, 1e-3 * t ** 2) for t in STARLIB_GRID])
    out = _run(tmp_path, "--label", "tamu")
    assert "no uncertainties; every grid point uses --extra-fu = 10 (default)" in capsys.readouterr().err
    assert all(r[2] == "1.000E+01" for r in read_starlib(out)[0]["rows"])


def test_long_label_truncated_with_warning(tmp_path, capsys):
    _write_x(tmp_path / "x.xml", FULL_GRID_TABLE)
    out = _run(tmp_path, "--label", "tamu2026")
    assert "using 'tamu'" in capsys.readouterr().err
    assert read_starlib(out)[0]["label"] == "tamu"


def test_label_is_required(tmp_path):
    _write_x(tmp_path / "x.xml", FULL_GRID_TABLE)
    with pytest.raises(SystemExit) as exc:
        _run(tmp_path)
    assert exc.value.code == 2   # argparse error


def test_extra_fu_below_one_rejected(tmp_path):
    _write_x(tmp_path / "x.xml", FULL_GRID_TABLE)
    with pytest.raises(SystemExit) as exc:
        _run(tmp_path, "--label", "tamu", "--extra-fu", "0.5")
    assert exc.value.code == 2


def test_starlib_flag_written(tmp_path):
    _write_x(tmp_path / "x.xml", FULL_GRID_TABLE, starlib_flag="v")
    out = _run(tmp_path, "--label", "tamu")
    assert read_starlib(out)[0]["flag"] == "v"


def test_untranslatable_name_skipped_exit_1(tmp_path, capsys):
    _write_x(tmp_path / "x.xml", FULL_GRID_TABLE, reactants=("12C", "p"))
    with pytest.raises(SystemExit) as exc:
        _run(tmp_path, "--label", "tamu")
    assert exc.value.code == 1
    assert "error: skipping test_rxn" in capsys.readouterr().err


def test_validate_catches_a_corrupted_file(tmp_path, monkeypatch):
    _write_x(tmp_path / "x.xml", FULL_GRID_TABLE)
    out = tmp_path / "out.starlib"
    _, _, _, written = xml_to_starlib.convert(str(tmp_path / "x.xml"), str(out), "tamu")
    text = out.read_text().replace("1.00E+00     1.000E-03", "1.00E+00     1.001E-03")
    out.write_text(text)
    assert not xml_to_starlib.validate(str(out), written)


# --- csv_to_xml --starlib-flag ------------------------------------------------

def test_csv_to_xml_starlib_flag_round_trip(tmp_path):
    (tmp_path / "rate.csv").write_text("t9,value\n0.1,1e-5\n1.0,1e-2\n")
    (tmp_path / "mech.json").write_text('[{"type": "narrow_resonant", "er": 0.5}]')
    out = tmp_path / "x.xml"
    csv_to_xml.main([
        str(tmp_path / "rate.csv"), "rxn", "--reactants", "c12,p", "--products", "n13,gamma",
        "--mechanisms", str(tmp_path / "mech.json"), "--starlib-flag", "w", "-o", str(out),
    ])
    collection = xc.Collection()
    collection.update_from_xml(str(out))
    assert read_reaction_item(collection.get()["rxn"])["meta"]["starlib_flag"] == "w"


def test_csv_to_xml_rejects_bad_starlib_flag(tmp_path):
    with pytest.raises(SystemExit):
        csv_to_xml.main(["r.csv", "rxn", "--reactants", "c12,p", "--products", "n13",
                         "--mechanisms", "m.json", "--starlib-flag", "x", "-o", str(tmp_path / "x.xml")])


def test_csv_to_xml_has_no_q_option(tmp_path):
    with pytest.raises(SystemExit):
        csv_to_xml.main(["r.csv", "rxn", "--reactants", "c12,p", "--products", "n13",
                         "--mechanisms", "m.json", "--q", "1.9", "-o", str(tmp_path / "x.xml")])
