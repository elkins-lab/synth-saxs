# Scientific Validation Report

This page compares profiles calculated by `synth-saxs` with measured data of 11 proteins from the [Small Angle Scattering Biological Data Bank](https://www.sasbdb.org/) (SASBDB), and with other programs. The numbers are for version 0.2.0.

## Method

**Data.** The entries come from the benchmark collection of SASBDB. They were selected by the quality of the data, before any of them was compared with `synth-saxs`: X-ray data of a single protein with an atomic structure, two consistent estimates of the radius of gyration, and a measured mass close to the expected one. Entries whose published model is a flexible ensemble were left out.

**Development and test set.** Six proteins were used to choose the design and the default settings. The other five were kept aside, and calculated once after the code was final. They show how well the model works on proteins it was not adjusted to.

**Score.** The table lists the reduced χ² for $q \le 0.3$ 1/Å, after fitting a scale and a constant background. The structure is the one published with the data, without water molecules.

- **0.1.13**: the model of the previous version with its default settings.
- **Default**: version 0.2.0 without any adjustment of the solvent.
- **Fitted**: `fit_structure`, which also fits the hydration shell and the displaced volume.
- **Other programs**: the fits published with the entry, scored in the same way. A dash means that none was published under the name of that program.

A value close to 1 means that the difference is as large as the measurement error. Do not compare values between proteins, because the errors differ a lot. The entries starting with SASDP combine many measurements, so their errors are very small. According to SASBDB, this gives large values for all programs.

## Results

### Development set
| Protein | Data | 0.1.13 | Default | Fitted | CRYSOL | FoXS | Pepsi-SAXS | WAXSiS |
|---|---|--:|--:|--:|--:|--:|--:|--:|
| Ribonuclease A | [SASDPP4](https://www.sasbdb.org/data/SASDPP4/) | 1553 | 67.8 | **53.3** | 164 | 216 | 47.1 | 149 |
| Xylanase | [SASDPS4](https://www.sasbdb.org/data/SASDPS4/) | 564 | 299 | **12.1** | 14.7 | 16.9 | 16.9 | 27.3 |
| Bovine serum albumin | [SASDFQ8](https://www.sasbdb.org/data/SASDFQ8/) | 23.6 | 2.6 | **1.7** | 1.6 | – | – | – |
| Uricase | [SASDPQ4](https://www.sasbdb.org/data/SASDPQ4/) | 628 | 64.8 | **41.3** | 115 | 41.3 | 68.6 | 33.6 |
| Aldolase | [SASDA68](https://www.sasbdb.org/data/SASDA68/) | 10.5 | 8.9 | **5.4** | 6.4 | – | – | – |
| Apoferritin | [SASDFN8](https://www.sasbdb.org/data/SASDFN8/) | 87.7 | 75.5 | **72.9** | 14.0 | – | – | – |

### Test set
| Protein | Data | 0.1.13 | Default | Fitted | CRYSOL | FoXS | Pepsi-SAXS | WAXSiS |
|---|---|--:|--:|--:|--:|--:|--:|--:|
| Lysozyme | [SASDPT4](https://www.sasbdb.org/data/SASDPT4/) | 413 | 182 | **10.6** | 14.7 | 11.8 | 12.3 | 39.8 |
| Carbonic anhydrase 2 | [SASDFP8](https://www.sasbdb.org/data/SASDFP8/) | 30.5 | 2.2 | **1.3** | 1.1 | – | – | – |
| Human serum albumin | [SASDAA6](https://www.sasbdb.org/data/SASDAA6/) | 3.3 | 1.9 | **1.0** | – | – | – | – |
| Alcohol dehydrogenase | [SASDFS8](https://www.sasbdb.org/data/SASDFS8/) | 23.6 | 4.1 | **1.7** | 1.6 | – | – | – |
| Xylose isomerase | [SASDPR4](https://www.sasbdb.org/data/SASDPR4/) | 521 | 146 | **80.6** | 134 | 24.5 | 35.3 | 22.7 |

Human serum albumin has several published fits of unnamed programs, with values from 1.0 to 1.8.

### Can the fit recognise a wrong structure?
A fit is only informative if a wrong structure fits worse. Each data set was also fitted with another protein of the benchmark, with the same freedom to adjust the solvent.

| Data | Right structure | Wrong structure | χ² right | χ² wrong |
|---|---|---|--:|--:|
| SASDPP4 | Ribonuclease A | Lysozyme | 53.3 | 793 |
| SASDPS4 | Xylanase | Carbonic anhydrase 2 | 12.1 | 7434 |
| SASDFQ8 | Bovine serum albumin | Human serum albumin | 1.7 | 2.0 |
| SASDPQ4 | Uricase | Alcohol dehydrogenase | 41.3 | 6403 |
| SASDA68 | Aldolase | Xylose isomerase | 5.4 | 160 |
| SASDFN8 | Apoferritin | Aldolase | 72.9 | 15485 |
| SASDPT4 | Lysozyme | Ribonuclease A | 10.6 | 127 |
| SASDFP8 | Carbonic anhydrase 2 | Xylanase | 1.3 | 7.5 |
| SASDAA6 | Human serum albumin | Bovine serum albumin | 1.0 | 1.0 |
| SASDFS8 | Alcohol dehydrogenase | Uricase | 1.7 | 150 |
| SASDPR4 | Xylose isomerase | Aldolase | 80.6 | 8668 |

The albumins are the exception. They have nearly the same shape, and these data do not distinguish them.

### Fitted solvent
| Protein | Shell density (e/Å³) | Volume scale | At a limit |
|---|--:|--:|---|
| Ribonuclease A | 0.013 | 0.950 | volume |
| Xylanase | 0.000 | 1.026 | – |
| Bovine serum albumin | 0.018 | 0.950 | volume |
| Uricase | 0.008 | 1.050 | volume |
| Aldolase | 0.006 | 0.950 | volume |
| Apoferritin | 0.005 | 1.050 | volume |
| Lysozyme | 0.000 | 1.046 | shell |
| Carbonic anhydrase 2 | 0.005 | 1.050 | volume |
| Human serum albumin | 0.049 | 0.950 | volume |
| Alcohol dehydrogenase | 0.014 | 0.966 | – |
| Xylose isomerase | 0.004 | 1.050 | volume |

## Interpretation

- **Version 0.2.0 fits better than 0.1.13 for all 11 proteins**, with default settings and with a fitted solvent.
- **With a fitted solvent, the results are mostly similar to those of the established programs**, but not always. The fit of apoferritin, a hollow sphere, is about five times worse than that of CRYSOL. The fit of xylose isomerase is two to four times worse than those of FoXS, Pepsi-SAXS and WAXSiS.
- **The default settings are a compromise.** Without fitting the solvent, χ² can be more than ten times higher, as for xylanase and lysozyme. Use `fit_structure` to compare a structure with measured data.
- **The fitted values are not measurements of the solvent.** 9 of the 11 fits end at a limit of the allowed range, mostly that of the volume. The fit probably compensates for approximations of the model or for differences between the crystal and the solution.

## Limits of this comparison
- The other programs were not run again. Their published fits can use a different range of $q$, a different version or slightly different coordinates.
- `fit_structure` optimises χ² for exactly the range that is scored here, which is an advantage over published fits.
- The published fits were visible when the entries were selected.
- There are only 11 proteins, all of them folded. Nucleic acids, membrane proteins and disordered proteins were not tested.

## Data that are not used any more
Earlier versions of this page reported a correlation of 0.98 for lysozyme and the data SASDAB2. This did not show that the calculation was right. Every SAXS curve falls steeply, so wrong structures also reach correlations above 0.96. In fact, the smaller protein ubiquitin fits these data better (χ² = 1.2) than lysozyme (7.7). Their radius of gyration is about 13 Å, while other measurements of lysozyme give 14 to 15 Å. The [fitting tutorial](tutorials/fitting_experimental_data.ipynb) looks at this case.

The automatic tests repeat a part of this comparison, including wrong structures, for every change of the code.

## References
- Trewhella, J., et al. (2022). A round-robin approach provides a detailed assessment of biomolecular small-angle scattering data reproducibility and yields consensus curves for benchmarking. Acta Cryst. D78, 1315-1336.
- Svergun, D., et al. (1995). J. Appl. Cryst. 28, 768-773. (CRYSOL)
- Schneidman-Duhovny, D., et al. (2013). Biophys. J. 105, 962-974. (FoXS)
- Fraser, R.D.B., MacRae, T.P. & Suzuki, E. (1978). J. Appl. Cryst. 11, 693-694.
