"""Validation against measured data from SASBDB.

A steep curve correlates with any other steep curve, so a correlation says little. These
tests compare chi-squared instead, and check that wrong structures fit clearly worse.
See docs/validation.md for the complete benchmark.
"""

from pathlib import Path

import biotite.structure as struc
import biotite.structure.io.pdb as pdb_io
import numpy as np
import pytest

from synth_saxs import (
    calculate_radius_of_gyration,
    calculate_saxs_profile,
    fit_profile,
    fit_structure,
    interpolate_profile,
    load_experimental_data,
)

DATA = Path(__file__).parent / "data"
Q_MAX = 0.3


def _protein(name: str) -> struc.AtomArray:
    structure = pdb_io.PDBFile.read(DATA / f"{name}.pdb").get_structure(model=1)
    return structure[~np.isin(structure.res_name, ["HOH", "DOD", "WAT"])]


def _data(code: str, q_unit: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    q, intensity, error = load_experimental_data(str(DATA / f"{code}.dat"), q_unit=q_unit)
    used = q <= Q_MAX
    return q[used], intensity[used], error[used]


def _chi_squared(data: tuple[np.ndarray, ...], q: np.ndarray, calculated: np.ndarray) -> float:
    return fit_profile(data[1], data[2], interpolate_profile(data[0], q, calculated))[2]


@pytest.mark.parametrize(
    ("code", "q_unit", "right", "wrong", "limit"),
    [
        ("SASDPT4", "A", "1AKI", ["1UBQ", "SASDFP8"], 13.0),  # Lysozyme
        ("SASDFP8", "nm", "SASDFP8", ["1AKI", "SASDBT4"], 1.5),  # Carbonic anhydrase 2
        ("SASDAQ2", "nm", "1UBQ", ["1AKI"], 17.0),  # Ubiquitin
        ("SASDBT4", "nm", "SASDBT4", ["SASDFP8"], 12.0),  # Bovine serum albumin
        ("SASDA92", "nm", "SASDA92", ["SASDBT4"], 17.0),  # Catalase
    ],
)
def test_right_structure_fits_better_than_wrong_ones(
    code: str, q_unit: str, right: str, wrong: list[str], limit: float
) -> None:
    data = _data(code, q_unit)
    chi_squared = fit_structure(_protein(right), *data).chi_squared

    assert chi_squared < limit
    for name in wrong:
        # The solvent is fitted for the wrong structure as well, so it has the same chance
        assert fit_structure(_protein(name), *data).chi_squared > 3 * chi_squared, name


def test_default_settings_without_fitting_the_solvent() -> None:
    """Carbonic anhydrase was not used to choose the default settings."""
    data = _data("SASDFP8", "nm")
    protein = _protein("SASDFP8")
    q, calculated = calculate_saxs_profile(protein, q_max=Q_MAX, n_points=201)
    chi_squared = _chi_squared(data, q, calculated)

    assert chi_squared < 2.5
    # A curve that has only the right size fits much worse
    gaussian = np.exp(-((q * calculate_radius_of_gyration(protein)) ** 2) / 3)
    assert _chi_squared(data, q, gaussian) > 50 * chi_squared
