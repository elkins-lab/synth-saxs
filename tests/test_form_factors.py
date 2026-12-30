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


def test_chlorine_away_from_zero_angle() -> None:
    """Values calculated with gemmi 0.7.5 from its International Tables (1992) coefficients."""
    q = np.array([0.1, 0.3, 0.5, 1.0, 2.0, 4.0])
    expected = [16.9877, 16.8858, 16.6864, 15.8250, 13.2908, 9.2563]
    np.testing.assert_allclose(get_form_factor("CL", q), expected, atol=1e-3)
