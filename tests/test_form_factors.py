"""Tests of the atomic form factor table against known values."""

import numpy as np
import pytest

from synth_saxs.engine import FORM_FACTOR_COEFFS, get_form_factor

ATOMIC_NUMBERS = {
    "H": 1,
    "C": 6,
    "N": 7,
    "O": 8,
    "NA": 11,
    "MG": 12,
    "P": 15,
    "S": 16,
    "CL": 17,
    "FE": 26,
    "ZN": 30,
    "D": 1,
    "F": 9,
    "K": 19,
    "CA": 20,
    "MN": 25,
    "CO": 27,
    "NI": 28,
    "CU": 29,
    "SE": 34,
    "BR": 35,
    "I": 53,
}


def test_every_element_is_checked() -> None:
    assert set(ATOMIC_NUMBERS) == set(FORM_FACTOR_COEFFS)


@pytest.mark.parametrize("element", sorted(FORM_FACTOR_COEFFS))
def test_forward_scattering_is_the_number_of_electrons(element: str) -> None:
    f_0 = get_form_factor(element, np.array([0.0]))[0]
    assert f_0 == pytest.approx(ATOMIC_NUMBERS[element], abs=0.02)


@pytest.mark.parametrize("element", sorted(FORM_FACTOR_COEFFS))
def test_form_factor_decreases_with_angle(element: str) -> None:
    f = get_form_factor(element, np.linspace(0, 4, 81))
    assert np.all(np.diff(f) < 0)
    assert np.all(f > 0)


# Values at q = 0.5, 2 and 4, calculated with gemmi 0.7.5 from its International Tables (1992)
# coefficients of neutral atoms (from fluorine down: from the same table in gemmi's source)
REFERENCE = {
    "C": [5.839, 4.165, 2.362],
    "N": [6.854, 5.234, 3.032],
    "O": [7.871, 6.318, 3.856],
    "NA": [10.717, 8.894, 6.614],
    "MG": [11.679, 9.334, 7.223],
    "P": [14.650, 11.368, 8.375],
    "S": [15.668, 12.295, 8.773],
    "CL": [16.686, 13.291, 9.256],
    "FE": [25.550, 21.486, 16.178],
    "ZN": [29.613, 25.774, 20.104],
    "F": [8.882, 7.409, 4.785],
    "K": [18.468, 14.968, 10.561],
    "CA": [19.398, 15.454, 11.280],
    "MN": [24.530, 20.427, 15.257],
    "CO": [26.568, 22.552, 17.129],
    "NI": [27.584, 23.623, 18.102],
    "CU": [28.644, 25.026, 19.231],
    "SE": [33.535, 28.750, 22.719],
    "BR": [34.543, 29.651, 23.267],
    "I": [52.299, 45.067, 35.769],
}


@pytest.mark.parametrize("element", sorted(REFERENCE))
def test_values_away_from_zero_angle(element: str) -> None:
    f = get_form_factor(element, np.array([0.5, 2.0, 4.0]))
    np.testing.assert_allclose(f, REFERENCE[element], atol=5e-3)


def test_hydrogen_is_a_free_atom() -> None:
    """The form factor of a free hydrogen atom has an exact solution."""
    q = np.linspace(0, 4, 41)
    bohr_radius = 0.529177
    exact = (1 + (q * bohr_radius / 2) ** 2) ** -2
    np.testing.assert_allclose(get_form_factor("H", q), exact, atol=1e-3)
