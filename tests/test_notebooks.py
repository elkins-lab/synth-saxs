import json
import re
from pathlib import Path

import pytest

NOTEBOOK_DIR = Path("examples/interactive_tutorials")
NOTEBOOKS = sorted(NOTEBOOK_DIR.glob("*.ipynb"))


def _notebook_source(path: Path) -> str:
    data = json.loads(path.read_text(encoding="utf-8"))
    return "\n".join(
        "".join(cell.get("source", []))
        for cell in data["cells"]
        if cell["cell_type"] in {"code", "markdown"}
    )


def test_saxs_profile_tutorial_debye_equation_renders():
    """Verify the Debye equation markdown has a valid LaTeX fraction."""
    source = _notebook_source(NOTEBOOK_DIR / "saxs_profile_generation.ipynb")

    assert "\f" not in source
    assert "\\frac{\\sin(q r_{ij})}{q r_{ij}}" in source


def test_end_to_end_tutorial_installs_imported_synth_packages():
    """Verify the Colab install cell includes the synth-suite packages imported later."""
    source = _notebook_source(NOTEBOOK_DIR / "end_to_end_validation.ipynb")

    for package_name in ["synth-nmr", "synth-afm", "synth-cryo-em"]:
        assert package_name in source


def test_hydration_tutorial_caches_bulk_profile():
    """Verify the slider callback does not recompute the invariant bulk profile."""
    source = _notebook_source(NOTEBOOK_DIR / "hydration_shell_analysis.ipynb")

    assert "q_bulk, i_bulk = calculate_saxs_profile" in source
    assert "q = q_bulk" in source


def test_sandbox_shell_slider_is_an_excess_density():
    """The slider once used total densities (0.334 to 0.45), which made the solvent negative."""
    source = _notebook_source(NOTEBOOK_DIR / "interactive_sandbox.ipynb")

    slider = source.split("hydration_shell_density=FloatSlider(")[1]
    assert float(re.search(r"max=([\d.]+)", slider)[1]) <= 0.1
    assert float(re.search(r"value=([\d.]+)", slider)[1]) <= 0.05


def test_bridge_does_not_force_a_ring():
    """cyclic=True placed the first and last residues on top of each other."""
    assert "cyclic=True" not in _notebook_source(NOTEBOOK_DIR / "synth_suite_bridge.ipynb")


@pytest.mark.parametrize("path", NOTEBOOKS, ids=lambda path: path.stem)
def test_notebook_conventions(path):
    source = _notebook_source(path)

    # The third argument of fetch is a folder. A file name creates a folder of that name.
    assert not re.search(r"rcsb\.fetch\([^)]*\.pdb[\"']", source)
    # Only install packages in Colab, not in the environment of the reader
    assert not re.search(r"^[!%]pip install", source, flags=re.MULTILINE)
    assert f"synth-saxs/blob/main/examples/interactive_tutorials/{path.name}" in source
    # Relative links between notebooks do not work on the documentation site
    assert not re.search(r"\]\(\w+\.ipynb\)", source)
    assert (Path("docs/tutorials") / path.name).exists()
