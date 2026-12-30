"""
# EDUCATIONAL OVERVIEW - SAXS Curve Simulation:
# ---------------------------------------------
# Small-Angle X-ray Scattering (SAXS) is a fundamental technique for studying
# protein structure and dynamics in solution. This module computes synthetic
# scattering curves (I(q) vs q) from atomic coordinates.
#
# SCIENTIFIC PRINCIPLES:
# ----------------------
# 1. The Debye Formula: The scattering intensity I(q) is computed by summing the
#    interference between all pairs of atoms in the molecule.
#    I(q) = sum_i sum_j f_i(q) f_j(q) * sin(q * r_ij) / (q * r_ij)
#    where q is the scattering vector magnitude and r_ij is the distance between
#    atoms i and j.
#
# 2. Atomic Form Factors: Atoms of different elements scatter X-rays with
#    different efficiencies. We use q-dependent form factors approximated by
#    a sum of Gaussians (International Tables for Crystallography, Vol. C).
#
# 3. Solvent Contrast (Solvation Shell): In SAXS, we measure the "excess"
#    scattering of the protein relative to the solvent. We subtract the
#    scattering contribution of the displaced solvent volume (V) for each atom.
#
#    CRITICAL PHYSICAL STABILITY NOTE:
#    The effective scattering factor is f_eff(q) = f_vac(q) - rho_sol * V * exp(-q^2 * R^2 / 10).
#    If the volume V is underestimated (e.g., V=0 for H), the f_eff(q) contrast
#    profile becomes unstable. Specifically, the upward "pressure" from the
#    decaying solvent term can exceed the downward "pressure" from the protein's
#    interferometry, causing non-physical increases in I(q) at low q.
#    Maintaining standard volumes (Pavlov & Svergun, 1997) is essential.
#
# REFERENCES:
# -----------
# - International Tables for Crystallography, Vol. C (1992), Table 6.1.1.4.
#   Coefficients for analytical approximation to the scattering factors.
# - Pavlov, M.Y. & Svergun, D.I. (1997). A dataset for testing the
#   algorithms of small-angle scattering data analysis. J. Appl. Cryst. 30, 712-717.
# - Svergun, D., Barberato, C. & Koch, M. H. (1995). CRYSOL - a program to
#   evaluate X-ray solution scattering of biological macromolecules from
#   atomic coordinates. J. Appl. Cryst. 28, 768-773.
"""

import logging
from numbers import Integral
from typing import Any, cast

import biotite.structure as struc
import numpy as np

logger = logging.getLogger(__name__)

# Atomic Form Factor Coefficients for neutral atoms
# (International Tables for Crystallography, Vol. C, 1992, Table 6.1.1.4)
# f(s) = sum_{i=1}^4 a_i * exp(-b_i * s^2) + c, where s = q / (4 * pi)
#
# SCIENTIFIC NOTE - Atomic Volumes:
# ---------------------------------
# Volumes (A^3) are derived from Pavlov & Svergun (1997).
# These "displaced volumes" are critical for the solvent subtraction model.
# Even Hydrogen must have a non-zero volume (~5.15 A^3) to ensure that
# the solvent-corrected form factor f_eff(q) behaves monotonically at low q.
FORM_FACTOR_COEFFS: dict[str, dict[str, Any]] = {
    "H": {
        "a": [0.489918, 0.262477, 0.196767, 0.050479],
        "b": [20.6593, 7.74039, 49.5519, 2.20159],
        "c": 0.00037,
        "volume": 5.15,
    },
    "C": {
        "a": [2.31, 1.02, 1.5886, 0.865],
        "b": [20.8439, 10.2075, 0.5687, 51.6512],
        "c": 0.2156,
        "volume": 16.44,
    },
    "N": {
        "a": [12.2126, 3.1322, 2.0125, 1.1663],
        "b": [0.0057, 9.8933, 28.9974, 0.5826],
        "c": -11.529,
        "volume": 14.0,
    },
    "O": {
        "a": [3.0485, 2.2868, 1.5463, 0.867],
        "b": [13.2771, 5.7011, 0.3239, 32.908],
        "c": 0.2508,
        "volume": 12.0,
    },
    "S": {
        "a": [6.9053, 5.2034, 1.4379, 1.5861],
        "b": [1.4679, 22.2151, 0.2536, 56.172],
        "c": 0.8669,
        "volume": 19.86,
    },
    "P": {
        "a": [6.4345, 4.1791, 1.782, 1.4908],
        "b": [1.9067, 27.157, 0.526, 68.1641],
        "c": 1.1149,
        "volume": 24.4,
    },
    "CL": {
        "a": [11.4604, 7.1964, 6.2556, 1.6455],
        "b": [0.0104, 1.1662, 18.5194, 47.7784],
        "c": -9.5574,
        "volume": 22.45,
    },
    "NA": {
        "a": [4.7626, 3.1736, 1.2674, 1.1128],
        "b": [3.285, 8.8422, 0.3136, 129.424],
        "c": 0.676,
        "volume": 4.0,
    },
    "MG": {
        "a": [5.4204, 2.1735, 1.2269, 2.3073],
        "b": [2.8275, 79.2611, 0.3808, 7.1939],
        "c": 0.8584,
        "volume": 5.0,
    },
    "FE": {
        "a": [11.7695, 7.3573, 3.5222, 2.3045],
        "b": [4.7611, 0.3072, 15.3535, 76.8805],
        "c": 1.0369,
        "volume": 9.0,
    },
    "ZN": {
        "a": [14.0743, 7.0318, 5.1652, 2.41],
        "b": [3.2655, 0.2333, 10.3163, 58.7097],
        "c": 1.3041,
        "volume": 10.0,
    },
    # The displaced volumes of the elements below are those used by FoXS
    # (Schneidman-Duhovny et al., 2013, Biophys. J. 105, 962-974).
    "F": {
        "a": [3.5392, 2.6412, 1.517, 1.0243],
        "b": [10.2825, 4.2944, 0.2615, 26.1476],
        "c": 0.2776,
        "volume": 4.19,
    },
    "K": {
        "a": [8.2186, 7.4398, 1.0519, 0.8659],
        "b": [12.7949, 0.7748, 213.187, 41.6841],
        "c": 1.4228,
        "volume": 9.0,
    },
    "CA": {
        "a": [8.6266, 7.3873, 1.5899, 1.0211],
        "b": [10.4421, 0.6599, 85.7484, 178.437],
        "c": 1.3751,
        "volume": 9.0,
    },
    "MN": {
        "a": [11.2819, 7.3573, 3.0193, 2.2441],
        "b": [5.3409, 0.3432, 17.8674, 83.7543],
        "c": 1.0896,
        "volume": 9.0,
    },
    "CO": {
        "a": [12.2841, 7.3409, 4.0034, 2.3488],
        "b": [4.2791, 0.2784, 13.5359, 71.1692],
        "c": 1.0118,
        "volume": 9.0,
    },
    "NI": {
        "a": [12.8376, 7.292, 4.4438, 2.38],
        "b": [3.8785, 0.2565, 12.1763, 66.3421],
        "c": 1.0341,
        "volume": 9.0,
    },
    "CU": {
        "a": [13.338, 7.1676, 5.6158, 1.6735],
        "b": [3.5828, 0.247, 11.3966, 64.8126],
        "c": 1.191,
        "volume": 9.0,
    },
    "SE": {
        "a": [17.0006, 5.8196, 3.9731, 4.3543],
        "b": [2.4098, 0.2726, 15.2372, 43.8163],
        "c": 2.8409,
        "volume": 9.0,
    },
    "BR": {
        "a": [17.1789, 5.2358, 5.6377, 3.9851],
        "b": [2.1723, 16.5796, 0.2609, 41.4328],
        "c": 2.9557,
        "volume": 9.0,
    },
    "I": {
        "a": [20.1472, 18.9949, 7.5138, 2.2735],
        "b": [4.347, 0.3814, 27.766, 66.8776],
        "c": 4.0712,
        "volume": 11.47,
    },
}
# Deuterium has the same electron density as hydrogen, so X-rays do not distinguish them.
FORM_FACTOR_COEFFS["D"] = FORM_FACTOR_COEFFS["H"]


def _get_coefficients(element: str) -> dict[str, Any]:
    """Look up an element's coefficients, falling back to carbon with a warning."""
    element = element.upper()
    if element not in FORM_FACTOR_COEFFS:
        logger.warning(f"Unknown element '{element}'. Falling back to Carbon ('C') form factors.")
        element = "C"
    return FORM_FACTOR_COEFFS[element]


def get_form_factor(element: str, q: np.ndarray) -> np.ndarray:
    """Compute the q-dependent form factor for a given element.

    Args:
        element: Element symbol (e.g. 'C', 'N', 'O').
        q: 1D array of scattering vector magnitudes (Angstroms^-1).

    Returns:
        np.ndarray: Form factor values for each q.
    """
    coeffs = _get_coefficients(element)
    s2 = (q / (4 * np.pi)) ** 2

    f = np.full_like(q, coeffs["c"])
    for a, b in zip(coeffs["a"], coeffs["b"], strict=False):
        f += a * np.exp(-b * s2)

    return f


def calculate_radius_of_gyration(structure: struc.AtomArray) -> float:
    """Calculate the Radius of Gyration (Rg) of a structure.

    Args:
        structure: Biotite AtomArray.

    Returns:
        float: Radius of gyration in Angstroms.
    """
    return float(struc.gyration_radius(structure))


def calculate_saxs_profile(
    structure: struc.AtomArray,
    q_min: float = 0.0,
    q_max: float = 0.5,
    n_points: int = 51,
    include_solvent: bool = True,
    solvent_density: float = 0.334,  # e/A^3 (Water)
    hydration_shell_density: float = 0.0,  # Excess density (e/A^3), typically 0.02-0.05
) -> tuple[np.ndarray, np.ndarray]:
    """Calculate the SAXS profile I(q) for a protein structure.

    This implements the Debye formula with O(N^2) complexity.

    Args:
        structure: Biotite AtomArray (full atom recommended).
        q_min: Minimum q value (default 0.0).
        q_max: Maximum q value (default 0.5).
        n_points: Number of q points.
        include_solvent: If True, subtracts displaced solvent volume.
        solvent_density: Electron density of the bulk solvent.
        hydration_shell_density: Excess electron density of the hydration shell.

    Returns:
        Tuple of (q_values, intensity_values).
    """
    if not isinstance(n_points, Integral) or isinstance(n_points, bool) or n_points <= 0:
        raise ValueError("n_points must be a positive integer.")
    try:
        q_min = float(q_min)
        q_max = float(q_max)
    except (TypeError, ValueError):
        raise ValueError("q_min and q_max must be numeric values.")
    if not np.isfinite(q_min) or not np.isfinite(q_max):
        raise ValueError("q_min and q_max must be finite values.")
    if q_max < q_min:
        raise ValueError("q_max must be greater than or equal to q_min.")

    n_atoms = structure.array_length()
    q = np.linspace(q_min, q_max, n_points)

    if n_atoms == 0:
        logger.warning("Attempted to calculate SAXS profile for an empty structure.")
        return q, np.zeros(n_points)

    logger.info(f"Calculating SAXS profile for {n_atoms} atoms...")

    # 1. Precompute inter-atomic distances (N x N matrix)
    coords = structure.coord
    if coords.ndim == 3:
        # If passed an AtomArrayStack with 1 model, flatten to 2D
        coords = coords[0]
    if coords.ndim != 2 or coords.shape[1] != 3:
        raise ValueError("structure coordinates must have shape (n_atoms, 3).")
    if not np.all(np.isfinite(coords)):
        raise ValueError("structure coordinates must be finite.")

    # Use scipy pdist for memory-efficient distance calculation (returns only upper triangle)
    from scipy.spatial.distance import pdist

    r_ij = pdist(coords)

    # 2. Vectorized form factor calculation
    elements = structure.element
    unique_elements = np.unique(elements)
    f_atoms_array = np.zeros((n_atoms, n_points))

    for elem in unique_elements:
        mask = elements == elem
        f_atom = get_form_factor(elem, q)

        if include_solvent:
            # Solvent displacement: f_eff = f_vac - rho_sol * V * exp(-q^2 * R^2 / 10)
            #
            # SCIENTIFIC NOTE - Monotonicity and Decay:
            # ----------------------------------------
            # The exponent -q^2 * R^2 / K represents the decay of the solvent
            # displacement volume. Using K=6 (Radius of Gyration of a sphere)
            # is physically standard but can lead to non-monotonicity if
            # atomic volumes are small. We use K=10.0 for improved numerical
            # stability across all structure sizes, ensuring the protein's
            # interference always dominates the solvent decay at low q.
            #
            # Hydration Shell:
            # ----------------
            # We add a term representing the higher density of the bound water layer.
            # Following CRYSOL-like approaches, this is modeled as an additional
            # contrast term scaled by the atomic volume.
            # f_eff = f_vac - (rho_sol - rho_shell_excess) * V * exp(...)

            v = FORM_FACTOR_COEFFS.get(elem.upper(), FORM_FACTOR_COEFFS["C"])["volume"]
            decay_rate = ((3 * v) / (4 * np.pi)) ** (2 / 3) / 10.0

            # The shell density is added to the bulk density for the displaced volume
            # in the immediate vicinity of the atom.
            effective_density = solvent_density - hydration_shell_density
            f_sol = effective_density * v * np.exp(-(q**2) * decay_rate)
            f_atom = f_atom - f_sol

        f_atoms_array[mask] = f_atom

    # 3. Apply Debye formula: I(q) = sum_i f_i^2 + 2 * sum_{i<j} f_i f_j sinc(q r_ij)
    intensity = np.zeros(n_points)

    # Pre-extract upper triangle indices for O(N^2/2) optimization
    triu_i, triu_j = np.triu_indices(n_atoms, k=1)

    # Process cross-terms in chunks to drastically reduce peak memory
    chunk_size = 5_000_000

    for i in range(n_points):
        qi = q[i]
        fi = f_atoms_array[:, i]

        if qi < 1e-7:
            # At q=0, sinc(qr) = 1, so I(0) = (sum f_i) ** 2
            intensity[i] = np.sum(fi) ** 2
        else:
            # Self-terms: sum f_i^2
            self_terms = np.sum(fi**2)

            # Cross-terms: 2 * sum_{i<j} f_i * f_j * sinc(q * r_ij)
            cross_terms = 0.0

            # Chunk the evaluation to prevent >10GB memory spikes on large complexes (e.g. HIV-1 RT)
            for start in range(0, len(r_ij), chunk_size):
                end = start + chunk_size
                f_prod = fi[triu_i[start:end]] * fi[triu_j[start:end]]
                sinc_qr = np.sinc((qi * r_ij[start:end]) / np.pi)
                cross_terms += 2.0 * np.sum(f_prod * sinc_qr)

            intensity[i] = self_terms + cross_terms

    return q, intensity


class SaxsSimulator:
    """Stateful SAXS simulator for ensembles."""

    def __init__(
        self,
        q_min: float = 0.0,
        q_max: float = 0.5,
        n_points: int = 51,
        include_solvent: bool = True,
        hydration_shell_density: float = 0.0,
    ):
        self.q_min = q_min
        self.q_max = q_max
        self.n_points = n_points
        self.include_solvent = include_solvent
        self.hydration_shell_density = hydration_shell_density

    def simulate(
        self, structure: struc.AtomArray | struc.AtomArrayStack | list[struc.AtomArray]
    ) -> np.ndarray:
        """Computes the averaged SAXS profile for a structure or ensemble."""
        # Handle lists of AtomArrays
        if isinstance(structure, list):
            if not structure:
                logger.warning("Attempted to simulate SAXS on an empty list.")
                return np.zeros(self.n_points)

            all_intensities = []
            for item in structure:
                _, intensity = calculate_saxs_profile(
                    item,
                    q_min=self.q_min,
                    q_max=self.q_max,
                    n_points=self.n_points,
                    include_solvent=self.include_solvent,
                    hydration_shell_density=self.hydration_shell_density,
                )
                all_intensities.append(intensity)
            return cast(np.ndarray, np.mean(all_intensities, axis=0))

        if hasattr(structure, "stack_depth") and structure.stack_depth() > 0:
            # For ensembles, average the intensities
            all_intensities = []
            for i in range(structure.stack_depth()):
                _, intensity = calculate_saxs_profile(
                    cast(struc.AtomArray, structure[i]),
                    q_min=self.q_min,
                    q_max=self.q_max,
                    n_points=self.n_points,
                    include_solvent=self.include_solvent,
                    hydration_shell_density=self.hydration_shell_density,
                )
                all_intensities.append(intensity)

            return cast(np.ndarray, np.mean(all_intensities, axis=0))

        if isinstance(structure, struc.AtomArrayStack) and structure.stack_depth() == 0:
            logger.warning("Attempted to simulate SAXS on an empty ensemble.")
            return np.zeros(self.n_points)

        # Single structure
        _, intensity = calculate_saxs_profile(
            structure,  # type: ignore[arg-type]
            q_min=self.q_min,
            q_max=self.q_max,
            n_points=self.n_points,
            include_solvent=self.include_solvent,
            hydration_shell_density=self.hydration_shell_density,
        )
        return intensity


def export_saxs_profile(q: np.ndarray, intensity: np.ndarray, output_file: str) -> None:
    """Export SAXS data to a standard .dat file (q, I, error)."""
    # For synthetic data, we can provide a small dummy error (1% of intensity)
    error = intensity * 0.01
    data = np.column_stack([q, intensity, error])
    header = "Generated by synth-saxs\nq (A^-1)   I(q)       error"
    np.savetxt(output_file, data, header=header, fmt="%.6e")
    logger.info(f"SAXS profile exported to {output_file}")


def calculate_p_dist(
    structure: struc.AtomArray,
    bins: int = 50,
    r_max: float | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Calculate the Pair Distance Distribution Function P(r).

    P(r) represents the distribution of distances between all pairs of atoms
    weighted by their scattering power. It is the Fourier transform of I(q).

    Args:
        structure: Biotite AtomArray.
        bins: Number of bins for the histogram.
        r_max: Maximum distance to consider. If None, uses max inter-atomic distance.

    Returns:
        Tuple of (r_values, p_r_values).
    """
    if not isinstance(bins, Integral) or isinstance(bins, bool) or bins <= 0:
        raise ValueError("bins must be a positive integer.")
    if r_max is not None:
        try:
            r_max = float(r_max)
        except (TypeError, ValueError):
            raise ValueError("r_max must be numeric.")
        if not np.isfinite(r_max) or r_max <= 0:
            raise ValueError("r_max must be a positive finite value.")

    coords = structure.coord
    if coords.ndim == 3:
        coords = coords[0]
    if coords.ndim != 2 or coords.shape[1] != 3:
        raise ValueError("structure coordinates must have shape (n_atoms, 3).")
    if not np.all(np.isfinite(coords)):
        raise ValueError("structure coordinates must be finite.")

    n_atoms = len(coords)
    if n_atoms < 2:
        logger.warning("P(r) requires at least 2 atoms. Returning zeros.")
        return np.linspace(0, r_max or 10.0, bins), np.zeros(bins)

    from scipy.spatial.distance import pdist

    r_ij = pdist(coords)
    triu_i, triu_j = np.triu_indices(n_atoms, k=1)

    # Weight by scattering power at q=0: f_i(0) * f_j(0)
    elements = structure.element
    f0_arr = np.zeros(n_atoms)
    for elem in np.unique(elements):
        coeffs = _get_coefficients(elem)
        f0_arr[elements == elem] = sum(coeffs["a"]) + coeffs["c"]

    weights = f0_arr[triu_i] * f0_arr[triu_j]

    if r_max is None:
        r_max = float(np.max(r_ij) * 1.02)

    hist, bin_edges = np.histogram(r_ij, bins=bins, range=(0, r_max), weights=weights)
    r_vals = (bin_edges[:-1] + bin_edges[1:]) / 2.0

    # Normalize P(r) such that its integral is 1 (optional, but standard for comparisons)
    # Here we just return the raw weighted histogram
    return r_vals, hist


def add_noise(intensity: np.ndarray, noise_level: float = 0.02) -> np.ndarray:
    """Add proportional Gaussian noise to an intensity profile.

    Args:
        intensity: Input intensity array.
        noise_level: Standard deviation of noise as a fraction of intensity.

    Returns:
        np.ndarray: Noisy intensity values (minimum clamped to 1e-10).
    """
    noise = np.random.normal(0, noise_level * intensity, size=intensity.shape)
    return cast(np.ndarray, np.maximum(1e-10, intensity + noise))


def preprocess_structure(
    structure: struc.AtomArray, keep_nucleic_acids: bool = True
) -> struc.AtomArray:
    """Safely preprocess a structure for SAXS simulation.

    This function removes common crystallization buffers and water molecules
    that should not be included in the protein/complex scattering profile.
    Everything else is kept, including ligands and cofactors (e.g. ATP, heme, zinc).

    Args:
        structure: The input Biotite AtomArray.
        keep_nucleic_acids: If False, DNA and RNA residues are also removed.

    Returns:
        struc.AtomArray: The filtered structure.
    """
    # Keep everything EXCEPT known buffers/water,
    # because proteins might have functional ligands (e.g. ATP, Heme, Zinc).
    # Let's define common unwanted hetero residues:
    unwanted_res_names = {
        "HOH",
        "DOD",
        "WAT",
        "SO4",
        "GOL",
        "PEG",
        "EDO",
        "ACT",
        "PO4",
        "CL",
        "NA",
        "MG",
    }

    mask = ~np.isin(structure.res_name, list(unwanted_res_names))
    if not keep_nucleic_acids:
        mask &= ~struc.filter_nucleotides(structure)

    if isinstance(structure, struc.AtomArrayStack):
        filtered = structure[:, mask]
    else:
        filtered = structure[mask]
    return filtered
