"""Tests of the hydrogens, displaced volumes, hydration shell and solvent fit of 0.2.0."""

import logging
from pathlib import Path
from unittest.mock import patch

import biotite.structure as struc
import biotite.structure.io.pdb as pdb_io
import numpy as np
import pytest

from synth_saxs import calculate_saxs_profile, fit_structure
from synth_saxs.cli import main
from synth_saxs.engine import FORM_FACTOR_COEFFS, _missing_hydrogens, get_form_factor

DATA = Path(__file__).parent / "data"


@pytest.fixture(scope="module")
def ubiquitin() -> struc.AtomArray:
    structure = pdb_io.PDBFile.read(DATA / "1UBQ.pdb").get_structure(model=1)
    return structure[~structure.hetero]


def _curve_rg(structure: struc.AtomArray, **settings: float) -> float:
    q, intensity = calculate_saxs_profile(structure, q_max=0.09, n_points=40, **settings)
    return float(np.sqrt(-3 * np.polyfit(q[1:] ** 2, np.log(intensity[1:]), 1)[0]))


def test_matches_the_exact_debye_sum(ubiquitin: struc.AtomArray) -> None:
    """The histogram of distances must not change the result noticeably."""
    q, intensity = calculate_saxs_profile(
        ubiquitin, n_points=26, include_solvent=False, add_hydrogens=False
    )
    f = np.array([get_form_factor(element, q) for element in ubiquitin.element])
    r = np.linalg.norm(ubiquitin.coord[:, None] - ubiquitin.coord[None, :], axis=-1)
    exact = [f[:, i] @ np.sinc(value * r / np.pi) @ f[:, i] for i, value in enumerate(q)]
    np.testing.assert_allclose(intensity, exact, rtol=2e-4)


def test_adds_the_hydrogens_of_ubiquitin(ubiquitin: struc.AtomArray) -> None:
    """Ubiquitin is C378 H629 N105 O118 S1. Charges and ends can differ by a few atoms."""
    assert abs(_missing_hydrogens(ubiquitin).sum() - 629) < 20


def test_does_not_add_hydrogens_twice(ubiquitin: struc.AtomArray) -> None:
    first = ubiquitin[ubiquitin.res_id == 1]
    hydrogen = struc.AtomArray(1)
    hydrogen.coord = first.coord[:1] + 1.0
    hydrogen.element[:] = "H"
    hydrogen.atom_name[:] = "H1"
    for name in ["chain_id", "res_id", "res_name"]:
        getattr(hydrogen, name)[:] = getattr(first, name)[0]
    assert _missing_hydrogens(first).sum() > 0
    assert _missing_hydrogens(first + hydrogen).sum() == 0


def test_displaced_volume_of_a_protein(ubiquitin: struc.AtomArray) -> None:
    """Proteins have 1.2 to 1.3 A^3 per dalton. The volumes before 0.2.0 gave more than 1.4."""
    volumes = sum(FORM_FACTOR_COEFFS[e]["volume"] for e in ubiquitin.element)
    volumes += _missing_hydrogens(ubiquitin).sum() * FORM_FACTOR_COEFFS["H"]["volume"]
    assert 1.2 < volumes / 8565 < 1.3


def test_hydration_shell_makes_the_protein_look_larger(ubiquitin: struc.AtomArray) -> None:
    """The shell is at the surface. Before 0.2.0, it only changed the contrast."""
    rg = [_curve_rg(ubiquitin, hydration_shell_density=density) for density in (0.0, 0.01, 0.03)]
    assert rg[0] + 0.3 < rg[1] < rg[2] - 0.3


def test_fit_recovers_known_solvent(ubiquitin: struc.AtomArray) -> None:
    q, intensity = calculate_saxs_profile(
        ubiquitin, 0.01, 0.3, 150, hydration_shell_density=0.02, volume_scale=1.02
    )
    result = fit_structure(ubiquitin, q, 3e-6 * intensity + 0.01, 3e-8 * intensity)
    assert result.shell_density == pytest.approx(0.02, abs=0.001)
    assert result.volume_scale == pytest.approx(1.02, abs=0.003)
    assert result.scale == pytest.approx(3e-6, rel=0.02)
    assert result.chi_squared < 0.05
    assert result.at_limit == ()


def test_fit_reports_limits(ubiquitin: struc.AtomArray, caplog: pytest.LogCaptureFixture) -> None:
    q, intensity = calculate_saxs_profile(
        ubiquitin, 0.01, 0.3, 100, hydration_shell_density=0.12, volume_scale=1.0
    )
    with caplog.at_level(logging.WARNING):
        result = fit_structure(ubiquitin, q, intensity, 0.01 * intensity)
    assert "shell_density" in result.at_limit
    assert result.shell_density <= 0.06
    assert "limit" in caplog.text


def test_fit_with_a_wider_volume_range(
    ubiquitin: struc.AtomArray, caplog: pytest.LogCaptureFixture
) -> None:
    q, intensity = calculate_saxs_profile(
        ubiquitin, 0.01, 0.3, 150, hydration_shell_density=0.02, volume_scale=1.1
    )
    data = (q, intensity, 0.01 * intensity)
    assert "volume_scale" in fit_structure(ubiquitin, *data).at_limit
    assert "not realistic" not in caplog.text

    with caplog.at_level(logging.WARNING):
        result = fit_structure(ubiquitin, *data, volume_range=(0.86, 1.16))
    assert result.volume_scale == pytest.approx(1.1, abs=0.003)
    assert result.at_limit == ()
    assert "10% larger" in caplog.text


@pytest.mark.parametrize("volume_range", [(1.05, 0.95), (0.0, 1.0), (1.0, 1.0), (0.9, np.nan)])
def test_fit_rejects_an_invalid_volume_range(
    ubiquitin: struc.AtomArray, volume_range: tuple[float, float]
) -> None:
    q = np.linspace(0.01, 0.3, 20)
    with pytest.raises(ValueError, match="volume_range"):
        fit_structure(ubiquitin, q, q, q, volume_range=volume_range)


def test_fit_rejects_unusable_input(ubiquitin: struc.AtomArray) -> None:
    q = np.linspace(0.01, 0.3, 4)
    with pytest.raises(ValueError, match="q-points"):
        fit_structure(ubiquitin, q, q, q)
    with pytest.raises(ValueError, match="empty"):
        fit_structure(ubiquitin[:0], q, q, q)


def test_warns_about_c_alpha_models(
    ubiquitin: struc.AtomArray, caplog: pytest.LogCaptureFixture
) -> None:
    with caplog.at_level(logging.WARNING):
        calculate_saxs_profile(ubiquitin[ubiquitin.atom_name == "CA"], n_points=3)
    assert "C-alpha" in caplog.text


def _run(*arguments: str) -> None:
    with patch("sys.argv", ["synth-saxs", *arguments]):
        main()


def test_cli_optimizes_the_solvent(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    pytest.importorskip("matplotlib")
    plot = tmp_path / "fit.png"
    with caplog.at_level(logging.INFO):
        _run(
            *[str(DATA / "SASDFP8.pdb"), "--fit", str(DATA / "SASDFP8.dat"), "--q-unit", "nm"],
            *["--q-max", "0.3", "--n-points", "201", "--optimize-solvent", "--plot", str(plot)],
        )
    values = [float(part.split()[0]) for part in caplog.text.split("chi^2 = ")[1:]]
    assert len(values) == 2
    # The second value uses the profile that is written and plotted, so both must agree
    assert values[0] == pytest.approx(values[1], rel=0.02)
    assert values[0] < 1.5
    assert plot.exists()


def test_cli_removes_water_unless_told_otherwise(tmp_path: Path) -> None:
    structure = str(DATA / "1UBQ.pdb")
    _run(structure, "--output", str(tmp_path / "dry.dat"))
    _run(structure, "--keep-water", "--output", str(tmp_path / "wet.dat"))
    dry, wet = (np.loadtxt(tmp_path / f"{name}.dat") for name in ("dry", "wet"))
    assert wet[0, 1] > 1.05 * dry[0, 1]


@pytest.mark.parametrize(
    "arguments", [["--optimize-solvent"], ["--optimize-solvent", "--fit", "x", "--no-solvent"]]
)
def test_cli_rejects_options_that_do_not_fit_together(arguments: list[str]) -> None:
    with pytest.raises(SystemExit) as error:
        _run("a.pdb", *arguments)
    assert error.value.code == 2
