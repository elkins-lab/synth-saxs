# synth-saxs

**synth-saxs** is a lightweight Python library for simulating Small-Angle X-ray Scattering (SAXS) profiles from protein coordinates.

![Measured SAXS profile of carbonic anhydrase 2 and the fit of its crystal structure, with the residuals below](https://raw.githubusercontent.com/elkins-lab/synth-saxs/main/docs/images/fit.png)

*A crystal structure fitted to measured data with `fit_structure`. This protein was not used to develop the model. The [validation report](https://elkins-lab.github.io/synth-saxs/validation/) shows the results for all 11 proteins, including those that fit less well.*

[![codecov](https://codecov.io/gh/elkins-lab/synth-saxs/branch/main/graph/badge.svg)](https://codecov.io/gh/elkins-lab/synth-saxs)
[![OpenSSF Best Practices](https://www.bestpractices.dev/projects/13300/badge)](https://www.bestpractices.dev/projects/13300)
[![PyPI version](https://img.shields.io/pypi/v/synth-saxs.svg?cacheBust=1)](https://pypi.org/project/synth-saxs/)
[![Bioconda version](https://img.shields.io/conda/vn/bioconda/synth-saxs.svg?label=bioconda)](https://bioconda.github.io/recipes/synth-saxs/README.html)
[![Python](https://img.shields.io/pypi/pyversions/synth-saxs.svg)](https://pypi.org/project/synth-saxs/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.20752799-blue)](https://doi.org/10.5281/zenodo.20752799)
[![Tests](https://github.com/elkins-lab/synth-saxs/actions/workflows/test.yml/badge.svg)](https://github.com/elkins-lab/synth-saxs/actions/workflows/test.yml)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)
[![Checked with mypy](https://img.shields.io/badge/type%20checked-mypy-blue)](https://mypy-lang.org/)

Extracted from the [synth-pdb](https://github.com/elkins-lab/synth-pdb) ecosystem, it provides a physically grounded, education-focused engine for reciprocal space simulation.

---

### 🧪 For Structural Biologists
*   **Guinier & Kratky Analysis:** Built-in plots to determine Radius of Gyration ($R_g$), forward scattering $I(0)$, and assess protein compactness.
*   **Solvent Modeling:** Displaced solvent and a hydration shell at the surface, with missing hydrogen atoms accounted for.
*   **Fitting:** Fit a structure to measured data, including the properties of the solvent.

### 🤖 For Machine Learning Researchers
*   **Debye Back-Calculation:** O(N²) scattering intensity from atomic coordinates, to compare structures with measured or synthetic data. For gradients, see [diff-biophys](https://github.com/elkins-lab/diff-biophys).
*   **Educational Clarity:** Explicit, well-commented implementation of form factors and solvent contrast — easy to audit and extend.

---

## Features
- **Debye Formula**: O(N²) calculation of scattering intensity.
- **Solvent Model**: Displaced volumes of Fraser *et al.* (1978) and a hydration shell on the accessible surface.
- **Hydrogens**: Hydrogen atoms missing in a crystal structure are accounted for.
- **Tested on Real Data**: [Benchmark](docs/validation.md) on 11 proteins from SASBDB, next to CRYSOL, FoXS, Pepsi-SAXS and WAXSiS.
- **Atomic Form Factors**: Standard coefficients from the *International Tables for Crystallography*.
- **Visualization**: Built-in support for Kratky and Guinier plots.

## 📚 Tutorials

Experience **synth-saxs** directly in your browser:

- [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/elkins-lab/synth-saxs/blob/main/examples/interactive_tutorials/saxs_profile_generation.ipynb) **SAXS Profile Generation** — Learn how to compute I(q) from coordinates and perform Kratky analysis.
- [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/elkins-lab/synth-saxs/blob/main/examples/interactive_tutorials/fitting_experimental_data.ipynb) **Fitting Experimental Data** — Fit a structure to a real measurement of lysozyme, and test what the fit tells you.
- [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/elkins-lab/synth-saxs/blob/main/examples/interactive_tutorials/hydration_shell_analysis.ipynb) **Hydration Shell Analysis** — See how the water at the surface changes the profile and the apparent size of a protein.
- [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/elkins-lab/synth-saxs/blob/main/examples/interactive_tutorials/end_to_end_validation.ipynb) **One Protein, Four Techniques** — Simulate NMR, SAXS, AFM and cryo-EM data for one protein.
- [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/elkins-lab/synth-saxs/blob/main/examples/interactive_tutorials/synth_suite_bridge.ipynb) **Synth Suite Bridge** — Generate a peptide in two shapes with `synth-pdb`, and compare their profiles.
- [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/elkins-lab/synth-saxs/blob/main/examples/interactive_tutorials/hiv1_rt_hinge_motion.ipynb) **Allosteric Hinge Motions** — Use $P(r)$ distance distributions to detect conformational changes in HIV-1 RT.
- [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/elkins-lab/synth-saxs/blob/main/examples/interactive_tutorials/interactive_sandbox.ipynb) **Interactive Sandbox** — Real-time SAXS profile manipulation.
- [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/elkins-lab/synth-saxs/blob/main/examples/interactive_tutorials/idp_vs_folded.ipynb) **IDPs vs Folded Proteins** — Contrast a folded protein with an ensemble of a disordered one.
- [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/elkins-lab/synth-xtal/blob/main/examples/interactive_tutorials/06_solution_and_crystal.ipynb) **[Solution and Crystal](https://elkins-lab.github.io/synth-xtal/tutorials/06_solution_and_crystal/)** — Compare the SAXS curve of lysozyme with its crystal diffraction, using [synth-xtal](https://github.com/elkins-lab/synth-xtal).

## Installation
```bash
# Basic installation
pip install synth-saxs

# Installation with visualization support
pip install "synth-saxs[viz]"

# Documentation tooling for contributors
pip install "synth-saxs[docs]"
```

Or with conda, from [Bioconda](https://bioconda.github.io/recipes/synth-saxs/README.html):

```bash
# Add matplotlib for visualization support
conda install -c conda-forge -c bioconda synth-saxs matplotlib
```

## Command-Line Interface (CLI)

`synth-saxs` provides a CLI for rapid simulation and plotting:

```bash
# Basic simulation
synth-saxs protein.pdb --output profile.dat

# Plotting with Kratky analysis
synth-saxs protein.pdb --plot report.png --plot-type kratky

# Advanced modeling (Hydration Shell + P(r) distribution)
synth-saxs protein.pdb --shell-density 0.02 --p-dist pr.png --p-dist-dat pr.dat

# Fit to experimental data (SASBDB files often give q in 1/nm)
synth-saxs protein.pdb --fit SASDFP8.dat --q-unit nm --q-max 0.3 --plot fit.png

# Also fit the hydration shell and the displaced volume
synth-saxs protein.pdb --fit SASDFP8.dat --q-unit nm --q-max 0.3 --optimize-solvent
```

### CLI Arguments
- `input`: Path to PDB/mmCIF file.
- `--output`: Save $I(q)$ data to a `.dat` file.
- `--plot`: Path to save a SAXS report image.
- `--shell-density`: Excess density of the hydration shell in e/Å³ (default: 0.01).
- `--no-hydrogens`: Do not account for missing hydrogen atoms.
- `--keep-water`: Keep the water molecules of the input file, which are removed by default.
- `--fit`: Path to an experimental `.dat` file to fit against.
- `--q-unit`: Unit of $q$ in the `--fit` file: `A` for 1/Å (default) or `nm` for 1/nm.
- `--optimize-solvent`: With `--fit`, also fit the hydration shell and the displaced volume.
- `--p-dist`: Save a plot of the $P(r)$ distribution.
- `--p-dist-dat`: Save raw $P(r)$ data to a `.dat` file.

## Quick Start

### 1. Single Structure Simulation
```python
import biotite.structure.io.pdb as pdb_io
from synth_saxs import calculate_saxs_profile, add_noise

# Load a structure
struct = pdb_io.PDBFile.read("protein.pdb").get_structure(model=1)

# Calculate I(q) and add realistic noise
q, I = calculate_saxs_profile(struct)
I_noisy = add_noise(I, noise_level=0.02)
```

### 2. Ensemble Averaging
The `SaxsSimulator` can handle both Biotite stacks and standard Python lists of structures.
```python
from synth_saxs import SaxsSimulator

# List of different conformation models
models = [model1, model2, model3]

sim = SaxsSimulator(q_max=0.3)
avg_intensity = sim.simulate(models)
```

### 3. Pair Distance Distribution P(r)
```python
from synth_saxs import calculate_p_dist, plot_p_dist

r, pr = calculate_p_dist(struct)
plot_p_dist(r, pr, output_path="p_dist.png")
```

### 4. Fitting Measured Data
```python
from synth_saxs import fit_structure, load_experimental_data

q, i, err = load_experimental_data("SASDFP8.dat", q_unit="nm")
result = fit_structure(struct, q, i, err)  # struct without water molecules
print(result.chi_squared, result.shell_density, result.volume_scale, result.at_limit)
```

### 5. Visualization
```python
from synth_saxs import plot_saxs_results

plot_saxs_results(q, I, plot_type="all", output_path="saxs_report.png")
```

## Scientific Rationale
The engine is designed for numerical stability and educational clarity. It correctly handles the delicate balance between atomic contrast and solvent displacement decay to ensure monotonic scattering curves in the Guinier regime.

For the comparison with measured data and other programs, see the [Scientific Validation Report](docs/validation.md).

## References
- *International Tables for Crystallography*, Vol. C (1992), Table 6.1.1.4.
- Fraser, R.D.B., MacRae, T.P. & Suzuki, E. (1978). J. Appl. Cryst. 11, 693-694.
- Schneidman-Duhovny, D., et al. (2013). Biophys. J. 105, 962-974.
- Svergun, D., et al. (1995). J. Appl. Cryst. 28, 768-773.

## Related Projects

This library is part of the **synth-pdb ecosystem** for synthetic biophysics data generation:

- [synth-pdb](https://github.com/elkins-lab/synth-pdb) — Core protein structure generator (CLI + API)
- [synth-nmr](https://github.com/elkins-lab/synth-nmr) — NMR observables simulator
- [synth-cryo-em](https://github.com/elkins-lab/synth-cryo-em) — Cryo-EM density map simulator
- [synth-dynamics](https://github.com/elkins-lab/synth-dynamics) — ANM/Langevin dynamics engine
- [diff-biophys](https://github.com/elkins-lab/diff-biophys) — Differentiable JAX biophysics kernels
- [diff-ensemble](https://github.com/elkins-lab/diff-ensemble) — IDP structural ensemble generator

## Contributing

Contributions are welcome! Please open an issue or pull request on [GitHub](https://github.com/elkins-lab/synth-saxs). The project uses `ruff` for linting/formatting and `mypy` for type checking — run `pre-commit run --all-files` before submitting.

See [CONTRIBUTING.md](CONTRIBUTING.md) for more details.

## Community & Security

-   **Code of Conduct**: We expect all participants to follow our [Code of Conduct](CODE_OF_CONDUCT.md).
-   **Security**: Please report security vulnerabilities privately according to our [Security Policy](SECURITY.md).

## License

MIT License — see [LICENSE](LICENSE) for details.

## Citation

If you use synth-saxs in your research, please cite:

```bibtex
@software{synth_saxs,
  author  = {Elkins, George},
  title   = {synth-saxs: SAXS profile simulation from protein coordinates},
  year    = {2026},
  url     = {https://github.com/elkins-lab/synth-saxs},
  version = {0.3.0}
}
```
