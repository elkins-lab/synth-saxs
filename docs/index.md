# synth-saxs

**synth-saxs** is a lightweight Python library for simulating Small-Angle X-ray Scattering (SAXS) profiles from protein coordinates.

Extracted from the [synth-pdb](https://github.com/elkins-lab/synth-pdb) ecosystem, it provides a physically grounded, education-focused engine for reciprocal space simulation.

---

## 🧪 Key Features

*   **Debye Back-Calculation:** O(N²) scattering intensity from atomic coordinates.
*   **Solvent Modeling:** Displaced solvent, a hydration shell at the surface, and hydrogen atoms that are missing in the structure.
*   **Fitting:** Fit a structure to measured data, including the properties of the solvent.
*   **Guinier & Kratky Analysis:** Built-in tools to determine Radius of Gyration ($R_g$) and assess protein compactness.
*   **Educational Clarity:** Explicit, well-commented implementation of form factors and solvent contrast.

## 🚀 Quick Start

### Installation
```bash
pip install "synth-saxs[viz]"
```

Or with conda, from [Bioconda](https://bioconda.github.io/recipes/synth-saxs/README.html):

```bash
conda install -c conda-forge -c bioconda synth-saxs matplotlib
```

### Basic Usage
```python
import biotite.structure.io.pdb as pdb_io
from synth_saxs import calculate_saxs_profile, plot_saxs_results

# Load a structure
struct = pdb_io.PDBFile.read("protein.pdb").get_structure(model=1)

# Calculate I(q)
q, intensity = calculate_saxs_profile(struct)

# Plot results
plot_saxs_results(q, intensity, plot_type="all")
```

## 📚 Documentation Sections
*   [API Reference](api.md): Detailed function and class signatures.
*   [Scientific Rationale](science.md): The physics and mathematics behind the engine.
*   [Validation Report](validation.md): Comparison with measured data of 11 proteins and with other programs.
*   [Tutorials](tutorials/index.md): Step-by-step guides for common workflows.
*   [Solution and Crystal](https://elkins-lab.github.io/synth-xtal/tutorials/06_solution_and_crystal/): A joint tutorial with [synth-xtal](https://github.com/elkins-lab/synth-xtal), which simulates X-ray crystallography data.
