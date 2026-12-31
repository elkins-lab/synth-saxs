# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.3.0] - 2026-12-30

### Added
- A plot of a fit to measured data at the top of the README, and the script that creates it.
- An analysis in the validation report of why apoferritin fits poorly, and of whether blurring the calculated curve helps.
- `volume_range` argument of `fit_structure`, for a wider range of the displaced volume. A warning is logged if the fitted volume is not realistic.
- An analysis in the validation report of why xylose isomerase fits poorly.
- A note on metal ions in the tutorials that remove hetero atoms.

## [0.2.0] - 2026-12-30

**This version changes the calculated profile of every structure.** Do not mix profiles from this and earlier versions. The new profiles agree better with measured data for all 11 proteins of the [validation report](https://elkins-lab.github.io/synth-saxs/validation/).

### Changed
- Hydrogen atoms that are missing in the structure are accounted for. Use `add_hydrogens=False` or `--no-hydrogens` to turn this off.
- The displaced volumes of nitrogen, oxygen and phosphorus are now those of Fraser *et al.* (1978). The previous ones were too large.
- `hydration_shell_density` now describes a layer of water at the surface, which makes the protein look larger. Before, it reduced the density of the solvent everywhere. The default is 0.01 e/Å³ instead of 0, also for `--shell-density`. Values chosen for earlier versions, such as 0.03, are too high for most proteins.
- `load_experimental_data` keeps intensities that are zero or negative. They are valid after subtracting the background, and leaving them out biases a fit. Points without a positive error are still removed.
- The command line removes water molecules from the structure. Use `--keep-water` to keep them.
- Profiles of large structures need much less time and memory. Apoferritin with 33,552 atoms takes about 13 seconds and 2 GB.

### Added
- `fit_structure` and the option `--optimize-solvent` fit the hydration shell and the displaced volume within physical limits, and warn if a value ends at a limit.
- `volume_scale` argument of `calculate_saxs_profile`.
- A warning for structures with only C-alpha atoms, for which the solvent model does not work.
- A validation report with 11 proteins, wrong structures as a control, and the published fits of other programs.
- A tutorial that fits a calculated profile to a real measurement of lysozyme, and tests what the fit tells you with wrong models.

### Fixed
- On Python 3.14, NumPy 2.3.2 or later is now required. Older versions of NumPy do not support Python 3.14, and can silently give wrong profiles.
- A reference for the solvent model that could not be found was replaced.
- The validation tests used a correlation, which wrong structures also pass. They now compare the fits of right and wrong structures. The skipped test of myoglobin in fact used catalase, and now runs.
- The Interactive Sandbox tutorial used total instead of excess densities for the hydration shell, which made the solvent density negative. It now also uses all atoms instead of only the C-alpha atoms.
- The Hydration Shell Analysis tutorial claimed that the shell parameter makes the protein appear larger. In the model before this version, it did not. The tutorial now shows the new model, in which it does. It also counted the crystal waters as protein.
- The Synth Suite Bridge tutorial produced a structure with overlapping residues. It now compares two sound structures of a peptide.
- The End-to-End Validation tutorial fitted a profile to itself, which validates nothing. It is now called One Protein, Four Techniques, and shows the whole protein in the AFM image.
- The SAXS Profile Generation tutorial included crystal waters in the command-line fit, which gave a much worse fit than the Python one.
- The Allosteric Hinge Motions tutorial overstated the effect of DNA on the intensity. It now also tests how much of the difference comes from the thumb.
- Two tutorials created a folder named `1AKI.pdb`, and failed if a file of that name existed.

## [0.1.13] - 2026-12-30

### Added
- Instructions to install the package with conda, from Bioconda.
- `load_experimental_data` has a `q_unit` argument, and the CLI a `--q-unit` option, for data with q in 1/nm. A warning is logged if q looks like it is in 1/nm but is read as 1/Å.
- Form factors of fluorine, potassium, calcium, manganese, cobalt, nickel, copper, selenium, bromine, iodine and deuterium. They were treated as carbon. **This changes profiles and P(r) of structures that contain them**, including selenomethionine.

### Fixed
- Experimental data files from SASBDB can now be loaded. Their text headers caused an error.
- `preprocess_structure(keep_nucleic_acids=False)` now removes DNA and RNA. It previously had no effect.
- `calculate_p_dist` now warns about unknown elements, as `calculate_saxs_profile` does.
- The validation tests compared intensities at slightly different q values when the experimental ones were not evenly spaced.
- Broken and outdated links to the repositories of the ecosystem.

## [0.1.12] - 2026-12-30

### Added
- The tutorials are now readable pages on the documentation site, with results and plots. The Tutorials link on the home page previously led nowhere.
- A link to a joint tutorial with synth-xtal, which compares the SAXS curve of lysozyme with its crystal diffraction.

### Fixed
- The Synth Suite Bridge tutorial failed in Colab, because it did not install OpenMM.
- The End-to-End Validation tutorial failed with current versions of its libraries.
- The IDPs vs Folded Proteins tutorial presented a folded yeast domain (2L42) as disordered p53. It now uses an ensemble of random conformations of the disordered p53 N-terminal region.
- The Allosteric Hinge Motions tutorial compared structures with different contents, including DNA, and swapped the names of two thumb positions. It now compares the same protein residues in all three structures.
- Equations in the documentation are now displayed as equations.

## [0.1.11] - 2026-12-30

### Fixed
- Corrected the atomic form factor of chlorine. It was 7 electrons at q = 0 instead of 17, and too small at all angles. **This changes profiles of structures that contain chlorine**, including chloride ions.
- Corrected the atomic form factors of iron and zinc. They were right at q = 0 but fell off too slowly with angle, by less than 0.5% up to q = 0.5 and by about 13% at q = 4. **This slightly changes profiles of structures that contain iron or zinc.**
- The form factor coefficients were credited to Waasmaier & Kirfel (1995). They are from the *International Tables for Crystallography*, Vol. C.
- Replaced the placeholder contact address. Vulnerabilities can now be reported privately through GitHub.

## [0.1.10] - 2026-06-28

### Fixed
- Fixed mypy not ignoring the `tests/` directory when executed via pre-commit, which was causing false positive type errors (especially on Windows).

## [0.1.9] - 2026-06-28

### Fixed
- Fixed mypy untyped definitions errors in test suite.
- Fixed trailing whitespace in test data files (1UBQ.pdb).

## [0.1.8] - 2026-06-28

### Added
- Documented `synth_saxs.fitting` and `synth_saxs.cli` in `docs/api.md`.
- Added missing docstring to `cli.main()`.

### Fixed
- Fixed CI failure by removing `python_version = "3.10"` from mypy config and migrating to `pre-commit` in CI to ensure environment parity with local checks.

## [0.1.7] - 2026-06-18

### Added
- Added `preprocess_structure` utility with `keep_nucleic_acids=True` support to explicitly preserve DNA/RNA chains during SAXS buffer subtraction.
- Added interactive tutorial on detecting allosteric hinge motions using HIV-1 Reverse Transcriptase as a model system.
- Added interactive tutorial bridging `synth-pdb` and `synth-saxs`.

### Fixed
- Fixed Jupyter Notebook `ModuleNotFoundError` issues in Colab by isolating package installations into separate execution cells.
- Fixed codecov badge path mapping by adding `codecov.yml` configuration.

## [0.1.4] - 2026-06-18

### Added
- OpenSSF Best Practices badge support, issue templates, security policy, and contributing guidelines.
- Community and security files (`CODE_OF_CONDUCT.md`, `LICENSE`, `SECURITY.md`, `CONTRIBUTING.md`).
- Reached 100% test coverage in CLI, engine, and visualization modules.
- Peer-reviewed validation suite against SASBDB datasets.
- Interactive hydration shell tutorial and Google Colab integration.

### Fixed
- Resolved Windows CI build issues (TclError and UnicodeDecodeError).
- Fixed missing `hypothesis` dependency for property-based testing.
- Standardized Google Colab setup blocks across all notebooks.
- Restructured tutorials and updated documentation links to the elkins-lab organization.
- Improved `docs/index.md` landing page.

## [0.1.3] - 2026-06-07

### Changed
- Maintenance release: General updates, dependency pins, and CI/CD workflow improvements.
