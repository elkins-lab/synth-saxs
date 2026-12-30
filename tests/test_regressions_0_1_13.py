"""Regression tests for the bugs fixed in 0.1.13."""

import logging
from pathlib import Path

import biotite.structure as struc
import numpy as np
import pytest

from synth_saxs import (
    calculate_p_dist,
    get_form_factor,
    load_experimental_data,
    preprocess_structure,
)
from synth_saxs.cli import main

DATA = Path("tests/data")


# --- Loading SASBDB files ---


@pytest.mark.parametrize(
    ("code", "q_unit", "n_rows"),
    [
        ("SASDA92", "nm", 2133),
        ("SASDAB2", "nm", 2457),
        ("SASDAQ2", "nm", 2168),
        ("SASDBT4", "nm", 1005),
        ("SASDCK2", "A", 392),
    ],
)
def test_loads_sasbdb_files(code: str, q_unit: str, n_rows: int) -> None:
    """Every bundled SASBDB file loads, despite its text header and footer."""
    q, intensity, error = load_experimental_data(str(DATA / f"{code}.dat"), q_unit=q_unit)
    # Rows without a positive error are dropped
    assert 0.8 * n_rows < len(q) <= n_rows
    assert len(q) == len(intensity) == len(error)
    assert np.all(np.diff(q) >= 0)  # SASDCK2 repeats its last row
    assert 0 < q[0] and q[-1] < 1.0


def test_loader_keeps_first_and_last_rows(tmp_path: Path) -> None:
    path = tmp_path / "a.dat"
    path.write_text("Sample: x\n3\n\n0.01 9 1\n0.02 8 1 # note\n\n0.03 7 1\ncreator: y\n")
    q, intensity, _ = load_experimental_data(str(path))
    np.testing.assert_allclose(q, [0.01, 0.02, 0.03])
    np.testing.assert_allclose(intensity, [9, 8, 7])


@pytest.mark.parametrize("bad_row", ["0.02 oops 1", "text"])
def test_loader_rejects_interrupted_data(tmp_path: Path, bad_row: str) -> None:
    """A corrupted row must not silently truncate the data."""
    path = tmp_path / "a.dat"
    path.write_text(f"0.01 9 1\n{bad_row}\n0.03 7 1\n0.04 6 1\n")
    with pytest.raises(ValueError, match="interrupted"):
        load_experimental_data(str(path))


def test_loader_missing_file() -> None:
    with pytest.raises(ValueError, match="Could not parse"):
        load_experimental_data("does_not_exist.dat")


# --- Units of q ---


def test_q_unit_nm_is_converted() -> None:
    path = str(DATA / "SASDAB2.dat")
    q_raw, i_raw, _ = load_experimental_data(path)
    q, intensity, _ = load_experimental_data(path, q_unit="nm")
    np.testing.assert_allclose(q, q_raw / 10)
    np.testing.assert_allclose(intensity, i_raw)


def test_warns_when_q_looks_like_nm(caplog: pytest.LogCaptureFixture) -> None:
    path = str(DATA / "SASDAB2.dat")
    with caplog.at_level(logging.WARNING):
        load_experimental_data(path, q_unit="nm")
        assert "unusually high" not in caplog.text
        load_experimental_data(path)
        assert "unusually high" in caplog.text


def test_invalid_q_unit() -> None:
    with pytest.raises(ValueError, match="q_unit"):
        load_experimental_data(str(DATA / "SASDAB2.dat"), q_unit="furlong")


def test_cli_fits_sasbdb_file_in_nm(
    monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
) -> None:
    """The CLI fits an unmodified SASBDB file, with a physical (small) background."""
    argv = ["synth-saxs", str(DATA / "1UBQ.pdb"), "--fit", str(DATA / "SASDAQ2.dat")]
    monkeypatch.setattr("sys.argv", [*argv, "--q-unit", "nm"])
    with caplog.at_level(logging.INFO):
        main()
    assert "Fit Results" in caplog.text
    assert "unusually high" not in caplog.text


# --- Nucleic acids ---


def _residues(names: list[str]) -> struc.AtomArray:
    atoms = struc.AtomArray(len(names))
    atoms.coord = np.zeros((len(names), 3))
    atoms.res_name = np.array(names)
    return atoms


def test_keep_nucleic_acids_false_removes_only_nucleic_acids() -> None:
    atoms = _residues(["ALA", "DG", "A", "U", "ATP", "HEM", "ZN", "HOH"])
    kept = preprocess_structure(atoms, keep_nucleic_acids=False)
    assert list(kept.res_name) == ["ALA", "ATP", "HEM", "ZN"]
    kept = preprocess_structure(atoms)
    assert list(kept.res_name) == ["ALA", "DG", "A", "U", "ATP", "HEM", "ZN"]


def test_keep_nucleic_acids_false_with_stack() -> None:
    stack = struc.stack([_residues(["ALA", "DG"]), _residues(["ALA", "DG"])])
    kept = preprocess_structure(stack, keep_nucleic_acids=False)
    assert kept.stack_depth() == 2
    assert list(kept.res_name) == ["ALA"]


# --- Elements ---

ATOMIC_NUMBERS = {
    "D": 1, "F": 9, "K": 19, "CA": 20, "MN": 25, "CO": 27,
    "NI": 28, "CU": 29, "SE": 34, "BR": 35, "I": 53,
}  # fmt: skip


@pytest.mark.parametrize(("element", "z"), ATOMIC_NUMBERS.items())
def test_new_elements_scatter_with_their_own_electrons(
    element: str, z: int, caplog: pytest.LogCaptureFixture
) -> None:
    with caplog.at_level(logging.WARNING):
        f = get_form_factor(element, np.linspace(0, 4, 50))
    assert "Unknown element" not in caplog.text
    assert f[0] == pytest.approx(z, abs=0.05)
    assert np.all(np.diff(f) < 0)


def test_p_dist_warns_once_about_unknown_elements(caplog: pytest.LogCaptureFixture) -> None:
    """P(r) used to treat unknown elements as carbon without any warning."""
    atoms = struc.AtomArray(3)
    atoms.coord = np.array([[0, 0, 0], [1, 0, 0], [0, 2, 0]], dtype=float)
    atoms.element = np.array(["XX", "XX", "C"])
    with caplog.at_level(logging.WARNING):
        calculate_p_dist(atoms)
    assert caplog.text.count("Unknown element 'XX'") == 1
