# Scientific Background

**synth-saxs** is built on a robust set of fundamental biophysical equations for simulating Small-Angle X-ray Scattering (SAXS) from atomic coordinates. This document outlines the physical models and their limits of validity.

## 1. The Debye Formula
The total scattering intensity $I(q)$ of a molecule in a vacuum is computed by summing the interference between all pairs of atoms $i$ and $j$:

$$I_{vac}(q) = \sum_i \sum_j f_i(q) f_j(q) \frac{\sin(q r_{ij})}{q r_{ij}}$$

Where:

- $q$ is the momentum transfer magnitude ($q = \frac{4\pi \sin(\theta)}{\lambda}$).
- $r_{ij}$ is the Euclidean distance between atom $i$ and atom $j$.
- $f_i(q)$ is the atomic scattering factor for atom $i$.

### Atomic Form Factors (Cromer-Mann)
To accurately represent how individual atoms scatter X-rays, we use the Cromer-Mann parameterization, which models the atomic scattering factor as a sum of Gaussians:

$$f_i(q) = c_i + \sum_{k=1}^4 a_{i,k} \exp\left(-b_{i,k} \left(\frac{q}{4\pi}\right)^2\right)$$

The constants $a$, $b$, and $c$ are element-specific and derived from quantum mechanical calculations of electron density. They are those of neutral atoms in the *International Tables for Crystallography*, Vol. C (1992), Table 6.1.1.4.

---

## 2. The Solvent
In solution, scattering is driven by the **contrast** between the protein and the solvent. `synth-saxs` uses an implicit model with three parts, similar to that of FoXS (Schneidman-Duhovny *et al.*, 2013).

### Displaced Solvent
Each atom takes the place of some solvent. Its scattering is subtracted:

$$f_{eff}(q) = f_{vac}(q) - \rho_{sol} V_i \exp\left(-\frac{q^2 R_i^2}{10}\right), \qquad V_i = \frac{4}{3} \pi R_i^3$$

Where:

- $\rho_{sol}$ is the electron density of the solvent (0.334 e/Å³ for water).
- $V_i$ is the volume displaced by atom $i$, from Fraser *et al.* (1978).

The exponential is the low-angle approximation of the scattering of a uniform sphere with radius $R_i$, whose squared radius of gyration is $\frac{3}{5} R_i^2$. With these volumes, a protein displaces about 1.2 to 1.3 Å³ per dalton, close to the value of 1.21 that is usually assumed for proteins.

### Hydrogen Atoms
Most crystal structures contain no hydrogen atoms, although they are about half of the atoms of a protein. For residues without any, `synth-saxs` adds the scattering and the displaced volume of the missing hydrogen atoms to the atoms that carry them. Their number comes from the Chemical Component Dictionary of the PDB. No positions are generated. This is accurate at low $q$, and becomes less so at high $q$. Residues that already contain hydrogen atoms are not changed.

### Hydration Shell
The water at the surface of a protein is on average slightly denser than bulk water. Each atom at the surface gets additional scattering in proportion to its solvent-accessible area $A_i$:

$$N_i = A_i \cdot 3 \text{ Å} \cdot \Delta\rho_{shell}$$

$N_i$ is the number of excess electrons, and $\Delta\rho_{shell}$ the excess density over the bulk solvent. The shell lies *outside* the protein, so it increases the radius of gyration of the curve. The default of 0.01 e/Å³ was chosen on six proteins of the [validation report](validation.md).

### Fitting the Solvent
The best values differ from one sample to the next. `fit_structure` adjusts $\Delta\rho_{shell}$ between 0 and 0.06 e/Å³, and all displaced volumes by up to 5%, together with the scale and a constant background. A wider range for the volume can be set with `volume_range`, but [often gives unrealistic values](validation.md#why-does-xylose-isomerase-fit-poorly). A value at one of these limits is reported. It means that the model compensates for something else, so interpret the values with care.

---

## 3. Analytical Tools: Guinier and Kratky Plots

`synth-saxs` provides built-in visualization tools to analyze the overall shape and flexibility of the simulated structure.

### The Guinier Approximation
At very low angles ($q \cdot R_g < 1.3$), the scattering curve can be approximated by a Gaussian:

$$I(q) \approx I(0) \exp\left(-\frac{q^2 R_g^2}{3}\right)$$

By plotting $\ln(I(q))$ against $q^2$ (a **Guinier Plot**), the $y$-intercept gives the forward scattering $I(0)$ (proportional to molecular weight), and the slope gives the Radius of Gyration ($R_g$), a measure of the protein's overall size.

### The Kratky Plot
A **Kratky Plot** displays $q^2 \cdot I(q)$ versus $q$.

- **Folded proteins** exhibit a distinct bell-shaped peak, as the intensity falls off rapidly according to Porod's Law ($I(q) \propto q^{-4}$).
- **Unfolded or highly flexible proteins** lack a well-defined boundary, causing the curve to plateau or rise at higher $q$ values.

---

## 4. Limits of Validity

1. **Range of $q$:** The model was tested on data up to $q = 0.3$ 1/Å. At wide angles, the scattering becomes sensitive to individual water molecules and to the positions of the hydrogen atoms. This needs explicit-solvent calculations, such as those of WAXSiS.
2. **Hydration shell:** The shell has the same density everywhere, also in cavities that are large enough for a water molecule. Charges and the chemistry of the surface are ignored. The inside of hollow particles is treated like bulk solvent, which does not describe apoferritin well ([details](validation.md#why-does-apoferritin-fit-poorly)).
3. **Complete structures:** Hydrogen atoms are accounted for, but missing residues, side chains, sugars, cofactors or metal ions are not. Do not remove those that are bound in solution. A model with only C-alpha atoms does not work with the solvent model, and gives a warning.
4. **Crystal waters:** Remove them first, because the model already includes the water. The command line does this by default.
5. **Static representation:** A single structure is a snapshot, while SAXS measures the average over all conformations in solution. For flexible proteins, average over an ensemble with `SaxsSimulator`.

## References
- *International Tables for Crystallography*, Vol. C (1992), Table 6.1.1.4.
- Fraser, R.D.B., MacRae, T.P. & Suzuki, E. (1978). J. Appl. Cryst. 11, 693-694.
- Schneidman-Duhovny, D., et al. (2013). Biophys. J. 105, 962-974.
- Svergun, D., et al. (1995). J. Appl. Cryst. 28, 768-773.
