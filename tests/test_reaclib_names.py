"""REACLIB name translation and photon stripping."""

import pytest

from unicorrn.reaclib_fit import strip_photon_products, to_reaclib_name


@pytest.mark.parametrize(
    "name, expected",
    [
        ("a", "he4"), ("alpha", "he4"), ("he4", "he4"),
        ("h1", "p"), ("p", "p"),
        ("n1", "n"), ("n", "n"),
        ("h2", "d"), ("d", "d"),
        ("h3", "t"), ("t", "t"),
        ("he3", "he3"), ("c12", "c12"), ("ne20", "ne20"), ("n14", "n14"),
    ],
)
def test_translation_table(name, expected):
    assert to_reaclib_name(name) == expected


@pytest.mark.parametrize(
    "name, expected",
    [("C12", "c12"), ("He4", "he4"), ("P", "p"), ("ALPHA", "he4"), ("Ne20", "ne20")],
)
def test_case_is_ignored(name, expected):
    assert to_reaclib_name(name) == expected


@pytest.mark.parametrize("name", ["12c", "C-12", "xx12", "c", "", "gamma"])
def test_untranslatable_names_raise(name):
    with pytest.raises(ValueError):
        to_reaclib_name(name)


def test_photons_dropped_ignoring_case():
    assert strip_photon_products(["n13", "Gamma", "G", "PHOTON", "gamma"]) == ["n13"]
