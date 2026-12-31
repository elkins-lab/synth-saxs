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
- **With a fitted solvent, the results are mostly similar to those of the established programs**, but not always. The fit of apoferritin, a hollow sphere, is about five times worse than that of CRYSOL ([see below](#why-does-apoferritin-fit-poorly)). The fit of xylose isomerase is two to four times worse than those of FoXS, Pepsi-SAXS and WAXSiS ([see below](#why-does-xylose-isomerase-fit-poorly)).
- **The default settings are a compromise.** Without fitting the solvent, χ² can be more than ten times higher, as for xylanase and lysozyme. Use `fit_structure` to compare a structure with measured data.
- **The fitted values are not measurements of the solvent.** 9 of the 11 fits end at a limit of the allowed range, mostly that of the volume. The fit probably compensates for approximations of the model or for differences between the crystal and the solution.

## Why does apoferritin fit poorly?
Apoferritin is a hollow sphere. Its curve has very sharp minima, so small errors of the model become visible. To find the reason, the model was extended in several ways, one at a time. Each version was fitted to the benchmark data and to three independent measurements of horse spleen apoferritin from other instruments. This is an analysis after the fact. The extensions are not part of `synth-saxs`.

The table lists χ² for $q \le 0.2$ 1/Å, so the values differ from those above.

| Model | [SASDFN8](https://www.sasbdb.org/data/SASDFN8/) | [SASDE55](https://www.sasbdb.org/data/SASDE55/) | [SASDW94](https://www.sasbdb.org/data/SASDW94/) | [SASDWV6](https://www.sasbdb.org/data/SASDWV6/) |
|---|--:|--:|--:|--:|
| `fit_structure` | 110 | 21.4 | 1.4 | 55.6 |
| Share of dimers | 110 | 21.8 | 1.4 | 55.8 |
| Denser cavity | 5.5 | 10.6 | 1.0 | 3.6 |
| Separate shell on the inner surface | 9.3 | 8.5 | 1.0 | 3.5 |
| Blurred curve | 15.3 | 2.1 | 1.1 | 12.6 |
| Denser cavity and blurred curve | 1.4 | 2.2 | 1.0 | 2.7 |
| CRYSOL (published) | 20.2 | 25.1 | 1.1 | 26.9 |

- **The inside of the particle is slightly denser than in the model.** An excess of about 0.005 e/Å³ in the cavity, 1.5% of the density of water, describes all four data sets reasonably well (χ² of 1.0 to 4.3, with a separate blurring for each). This is about 1,100 electrons in the whole particle.
- **The data do not show what this density is.** Remaining iron and ions attracted by the charged inner surface are possible explanations. A denser water layer on the inner surface fits nearly as well.
- **The curve is less sharp than calculated.** See the next section.
- **Dimers do not explain the misfit.** Their fitted share is zero in all four data sets.
- **The result depends on complete chains.** The crystal structure 2W0O lacks four residues of each chain. With it, χ² is about twice as high for three of the data sets.

### Does blurring help in general?
A measured curve is less sharp than a calculated one because of the instrument, and also if the molecules move or are not all identical. For this test, the calculated curve was averaged over a range of $q$ with a Gaussian. Its width was fitted between 0 and 0.006 1/Å, for $q \le 0.3$ 1/Å. The values without blurring differ slightly from those above, because the curves were calculated on a finer grid.

| Protein | Without | With blurring | Width (1/Å) |
|---|--:|--:|--:|
| Ribonuclease A | 53.5 | 53.5 | 0 |
| Xylanase | 12.1 | 12.1 | 0 |
| Bovine serum albumin | 1.7 | 1.7 | 0 |
| Uricase | 41.4 | 15.6 | 0.0040 |
| Aldolase | 5.4 | 5.3 | 0.0033 |
| Apoferritin | 72.6 | 11.1 | 0.0045 |
| Lysozyme | 10.6 | 10.6 | not determined |
| Carbonic anhydrase 2 | 1.3 | 1.3 | 0 |
| Human serum albumin | 1.0 | 1.0 | not determined |
| Alcohol dehydrogenase | 1.7 | 1.7 | 0.0027 |
| Xylose isomerase | 81.0 | 42.8 | 0.0051 |

Blurring clearly improves three proteins: apoferritin, uricase and xylose isomerase. All of them are large, symmetric assemblies with sharp minima. For the others, it makes almost no difference.

The instrument alone probably does not explain this. Apoferritin, bovine serum albumin and carbonic anhydrase were measured in the same study with the same type of setup, but only apoferritin needs blurring. A width of 0.003 1/Å makes the fit of bovine serum albumin slightly worse (1.75 instead of 1.66). The width therefore probably also compensates for movements of the molecules or errors of the model. Because its meaning is not clear, `fit_structure` does not include it.

## Why does xylose isomerase fit poorly?
The fit of xylose isomerase ends at the upper limit of the displaced volume. `fit_structure` allows a change of 5%. FoXS allows 5% for the *radius* of the atoms, which is about -14% to +16% for the volume. The table shows what such a wide range does (`volume_range=(0.86, 1.16)`). The wrong structures are those of the table above. The curves were calculated on a finer grid, so some values differ slightly from those above. As in the previous section, this is an analysis after the fact.

| Protein | χ² | χ², wide range | Volume scale | Wrong structure | Wrong structure, wide range |
|---|--:|--:|--:|--:|--:|
| Ribonuclease A | 53.5 | 45.5 | 0.86 | 793 | 751 |
| Xylanase | 12.1 | 12.1 | 1.03 | 7433 | 6591 |
| Bovine serum albumin | 1.7 | 1.5 | 0.86 | 2.0 | 1.7 |
| Uricase | 41.4 | 38.4 | 1.07 | 6398 | 6019 |
| Aldolase | 5.4 | 5.2 | 0.86 | 160 | 159 |
| Apoferritin | 72.6 | 63.8 | 1.16 | 15485 | 13728 |
| Lysozyme | 10.6 | 10.6 | 1.05 | 127 | 114 |
| Carbonic anhydrase 2 | 1.3 | 1.0 | 1.10 | 7.5 | 2.7 |
| Human serum albumin | 1.0 | 1.0 | 0.89 | 1.0 | 1.0 |
| Alcohol dehydrogenase | 1.7 | 1.7 | 0.97 | 150 | 150 |
| Xylose isomerase | 81.0 | 27.5 | 1.11 | 8666 | 8275 |

Four other measurements of xylose isomerase give a similar volume, so this is not a problem of one data set:

| Data | χ² | χ², wide range | Volume scale |
|---|--:|--:|--:|
| [SASDPK7](https://www.sasbdb.org/data/SASDPK7/) | 5.5 | 4.9 | 1.09 |
| [SASDCK2](https://www.sasbdb.org/data/SASDCK2/) | 1.0 | 1.0 | 1.10 |
| [SASDCJ8](https://www.sasbdb.org/data/SASDCJ8/) | 26.4 | 16.3 | 1.09 |
| [SASDVT9](https://www.sasbdb.org/data/SASDVT9/) | 1.1 | 1.1 | 1.13 |

With the wide range, the fit of xylose isomerase is about as good as that of FoXS (24.5). `fit_structure` still uses the narrow range by default, for these reasons:

- **The volumes are not realistic.** Proteins have a specific volume of about 0.70 to 0.76 cm³/g. The wide range gives 0.83 for xylose isomerase and 0.63 for ribonuclease A. The volume therefore probably compensates for another error, which was not found.
- **Wrong structures are harder to recognise.** The fit of carbonic anhydrase 2 improves a little, but that of the wrong protein improves much more.
- **For most proteins, the fit improves only a little.**

**Metal ions matter.** The structure contains eight magnesium and calcium ions. Without them, χ² increases from 81 to 146. Keep metal ions that are bound to the protein in solution, and be careful with filters that remove all hetero atoms.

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
