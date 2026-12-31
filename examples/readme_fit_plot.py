"""Creates docs/images/fit.png, the plot at the top of the README.

Run it from the root of the repository: python examples/readme_fit_plot.py
"""

from pathlib import Path

import biotite.structure.io.pdb as pdb_io
import matplotlib.pyplot as plt
import numpy as np

from synth_saxs import fit_structure, load_experimental_data

ROOT = Path(__file__).resolve().parent.parent
BLUE, INK, MUTED, GRID = "#257de0", "#191919", "#666666", "#e4e4e4"

structure = pdb_io.PDBFile.read(ROOT / "tests/data/SASDFP8.pdb").get_structure(model=1)
structure = structure[~np.isin(structure.res_name, ["HOH", "DOD", "WAT"])]
q, intensity, error = load_experimental_data(str(ROOT / "tests/data/SASDFP8.dat"), q_unit="nm")
result = fit_structure(structure, q, intensity, error, q_max=0.3)

used = q <= 0.3
q, intensity, error = q[used], intensity[used], error[used]
scale = result.intensity[0]  # The absolute scale of these data is arbitrary

plt.rcParams.update(
    {"font.size": 11, "text.color": INK, "axes.labelcolor": MUTED, "axes.edgecolor": GRID}
)
fig, (ax, ax_res) = plt.subplots(
    2, 1, figsize=(8, 5.6), height_ratios=[3.4, 1], sharex=True, layout="constrained"
)

shown = intensity > 0  # A logarithmic axis cannot show other values
ax.vlines(
    q[shown],
    np.maximum(intensity - error, 1e-9)[shown] / scale,
    (intensity + error)[shown] / scale,
    color=MUTED,
    alpha=0.18,
    linewidth=1,
)
ax.plot(
    *(q[shown], intensity[shown] / scale, "o"),
    color=MUTED,
    markersize=3,
    alpha=0.45,
    markeredgewidth=0,
    label="Measured (SASBDB SASDFP8)",
)
ax.plot(
    q,
    result.intensity / scale,
    color=BLUE,
    linewidth=2,
    label="Crystal structure (PDB 5A25), fitted by synth-saxs",
)
ax.set_yscale("log")
ax.set_ylabel("Intensity (relative)")
ax.set_title(
    "Carbonic anhydrase 2: measured and fitted SAXS profile", loc="left", fontweight="bold"
)
ax.legend(frameon=False, loc="upper right", markerscale=2)
ax.text(0.02, 0.06, f"χ² = {result.chi_squared:.1f}", transform=ax.transAxes, fontsize=13)

ax_res.plot(
    *(q, (intensity - result.intensity) / error, "o"),
    color=MUTED,
    markersize=2.5,
    alpha=0.45,
    markeredgewidth=0,
)
ax_res.axhline(0, color=BLUE, linewidth=2)
ax_res.set_ylabel("Residual / error")
ax_res.set_xlabel("q (1/Å)")
ax_res.set_xlim(0, 0.303)

for axis in (ax, ax_res):
    axis.grid(color=GRID, linewidth=0.6)
    axis.set_axisbelow(True)
    axis.tick_params(colors=MUTED, which="both", length=0)
    axis.spines[["top", "right"]].set_visible(False)

fig.savefig(ROOT / "docs/images/fit.png", dpi=160, facecolor="white")
print(f"chi^2 = {result.chi_squared:.2f}, at a limit: {result.at_limit}")
