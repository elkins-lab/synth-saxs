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
# 3. Solvent Contrast: In SAXS, we measure the "excess" scattering of the protein
#    relative to the solvent. Each atom displaces a volume V of solvent, which is
#    subtracted: f_eff(q) = f_vac(q) - rho_sol * V * exp(-q^2 * R^2 / 10), where R is
#    the radius of a sphere of volume V. The exponent is the exact low-q limit of the
#    scattering amplitude of a uniform sphere.
#
# 4. Hydrogen Atoms: Most crystal structures lack them, but they make up about half of
#    the atoms of a protein. Missing ones are added to the atom that carries them.
#
# 5. Hydration Shell: The water at the surface of a protein is slightly denser than
#    bulk water. It is represented by one point per surface atom, placed outside the
#    protein, and weighted by the solvent-accessible area of that atom.
#
# REFERENCES:
# -----------
# - International Tables for Crystallography, Vol. C (1992), Table 6.1.1.4.
#   Coefficients for analytical approximation to the scattering factors.
# - Fraser, R.D.B., MacRae, T.P. & Suzuki, E. (1978). An improved method for calculating
#   the contribution of solvent to the X-ray diffraction pattern of biological molecules.
#   J. Appl. Cryst. 11, 693-694. Displaced volumes.
# - Schneidman-Duhovny, D., Hammel, M., Tainer, J.A. & Sali, A. (2013). Accurate SAXS
#   profile computation and its assessment by contrast variation experiments.
#   Biophys. J. 105, 962-974. FoXS.
# - Svergun, D., Barberato, C. & Koch, M. H. (1995). CRYSOL - a program to
#   evaluate X-ray solution scattering of biological macromolecules from
#   atomic coordinates. J. Appl. Cryst. 28, 768-773.
"""

import logging
from functools import cache
from numbers import Integral
from typing import Any, cast

import biotite.structure as struc
import biotite.structure.info as struc_info
import numpy as np
from scipy.spatial import cKDTree

logger = logging.getLogger(__name__)

# Excess density of the hydration shell (e/A^3). Chosen on six of the proteins in
# docs/validation.md, and checked on five others.
DEFAULT_SHELL_DENSITY = 0.01

# Atomic Form Factor Coefficients for neutral atoms
# (International Tables for Crystallography, Vol. C, 1992, Table 6.1.1.4)
# f(s) = sum_{i=1}^4 a_i * exp(-b_i * s^2) + c, where s = q / (4 * pi)
#
# SCIENTIFIC NOTE - Atomic Volumes:
# ---------------------------------
# The displaced volumes (A^3) of H, C, N, O and S are those of Fraser et al. (1978), as used
# by CRYSOL and FoXS. For a protein with all its hydrogen atoms, they add up to about
# 1.21 A^3 per dalton, which is the measured value (0.73 cm^3/g).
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
        "volume": 2.49,
    },
    "O": {
        "a": [3.0485, 2.2868, 1.5463, 0.867],
        "b": [13.2771, 5.7011, 0.3239, 32.908],
        "c": 0.2508,
        "volume": 9.13,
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
        "volume": 5.73,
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


# Atoms that carry a hydrogen in the free molecule, but not in a chain at neutral pH
_NO_HYDROGEN = {"C", "OXT", "OP2", "OP3", "O3'"}
_NO_HYDROGEN_IN_RESIDUE = {"ASP": {"OD2"}, "GLU": {"OE2"}}

# Van der Waals radii (A) of heavy atoms, used to find the surface
_RADII = {"C": 1.7, "N": 1.55, "O": 1.52, "S": 1.8, "P": 1.8}
_PROBE_RADIUS = 1.4  # A, a water molecule
_SHELL_THICKNESS = 3.0  # A
_BIN_WIDTH = 0.02  # A, spacing of the distance grid


@cache
def _hydrogens_of_residue(res_name: str) -> dict[str, int]:
    """Number of hydrogen atoms bonded to each heavy atom of a residue in a chain."""
    try:
        residue = struc_info.residue(res_name)
    except KeyError:
        return {}
    if residue.bonds is None:
        return {}
    counts: dict[str, int] = {}
    for i, j, _ in residue.bonds.as_array():
        for heavy, hydrogen in ((i, j), (j, i)):
            if residue.element[hydrogen] == "H" and residue.element[heavy] != "H":
                name = str(residue.atom_name[heavy])
                counts[name] = counts.get(name, 0) + 1
    if "CA" in residue.atom_name and "N" in counts:
        counts["N"] = 0 if res_name == "PRO" else 1
    for name in _NO_HYDROGEN | _NO_HYDROGEN_IN_RESIDUE.get(res_name, set()):
        counts.pop(name, None)
    return counts


def _missing_hydrogens(structure: struc.AtomArray) -> np.ndarray:
    """Number of hydrogen atoms to add to each atom.

    Residues that already contain hydrogen atoms are left as they are. So are residues
    that are not in the Chemical Component Dictionary.
    """
    elements = np.char.upper(structure.element.astype(str))
    is_hydrogen = np.isin(elements, ["H", "D"])
    missing = np.zeros(structure.array_length(), dtype=int)
    residue_key = list(
        zip(
            structure.chain_id.tolist(),
            structure.res_id.tolist(),
            structure.ins_code.tolist(),
            structure.res_name.tolist(),
            strict=True,
        )
    )
    complete = {key for key, hydrogen in zip(residue_key, is_hydrogen, strict=True) if hydrogen}
    for i, (key, name) in enumerate(zip(residue_key, structure.atom_name.tolist(), strict=True)):
        if key[3] and key not in complete:
            missing[i] = _hydrogens_of_residue(key[3]).get(name, 0)
    return missing


def _surface(coords: np.ndarray, elements: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Solvent-accessible area of each atom, and the mean position of that area."""
    n_test = 96
    k = np.arange(n_test) + 0.5
    polar, azimuth = np.arccos(1 - 2 * k / n_test), np.pi * (1 + 5**0.5) * k
    sphere = np.stack(
        [np.cos(azimuth) * np.sin(polar), np.sin(azimuth) * np.sin(polar), np.cos(polar)], axis=1
    )
    # Turn the test points with the molecule, so that its orientation does not matter
    centred = coords - coords.mean(axis=0)
    axes = np.linalg.eigh(centred.T @ centred)[1]
    skewness = ((centred @ axes) ** 3).sum(axis=0)
    axes = axes * np.where(skewness < 0, -1.0, 1.0)
    sphere = sphere @ axes.T

    radii = np.array([_RADII.get(e, 1.7) for e in elements]) + _PROBE_RADIUS
    neighbours = cKDTree(coords).query_ball_point(coords, radii + radii.max())
    area, position = np.zeros(len(coords)), coords.copy()
    for i, near in enumerate(neighbours):
        others = np.array([j for j in near if j != i], dtype=int)
        points = coords[i] + radii[i] * sphere
        distances = ((points[:, None] - coords[others]) ** 2).sum(axis=-1)
        exposed = np.all(distances >= radii[others] ** 2, axis=1)
        if exposed.any():
            area[i] = 4 * np.pi * radii[i] ** 2 * exposed.mean()
            position[i] = points[exposed].mean(axis=0)
    return area, position


def _distance_histograms(
    coords: np.ndarray, types: np.ndarray, weights: np.ndarray, n_types: int
) -> tuple[np.ndarray, np.ndarray]:
    """Weighted histogram of the distances between all pairs, for each pair of types.

    Only a block of rows is kept in memory, so the memory does not grow with the number
    of pairs.
    """
    coords = coords - coords.mean(axis=0)
    norm = (coords**2).sum(axis=1)
    n_bins = int(2 * np.sqrt(norm.max()) / _BIN_WIDTH) + 3
    histogram = np.zeros(n_types * n_types * n_bins)
    n_points = len(coords)
    block = max(1, min(400, 4_000_000 // n_points))
    for start in range(0, n_points, block):
        stop = min(start + block, n_points)
        squared = norm[start:stop, None] + norm[None, start:]
        squared -= 2 * coords[start:stop] @ coords[start:].T
        position = np.sqrt(np.maximum(squared, 0)) / _BIN_WIDTH
        index = position.astype(np.int64)
        fraction = position - index
        index += (types[start:stop, None] * n_types + types[None, start:]) * n_bins
        pair_weights = weights[start:stop, None] * weights[None, start:]
        size = stop - start
        pair_weights[:, :size] *= np.triu(np.ones((size, size)), k=1)  # Count each pair once
        # Share each distance between the two nearest grid points (linear interpolation)
        upper = pair_weights * fraction
        lower = pair_weights - upper
        histogram += np.bincount(index.ravel(), lower.ravel(), minlength=len(histogram))
        histogram += np.bincount(index.ravel() + 1, upper.ravel(), minlength=len(histogram))
    return histogram.reshape(n_types, n_types, n_bins), np.arange(n_bins) * _BIN_WIDTH


class _ScatteringModel:
    """Pair sums of a structure, from which profiles for any solvent follow quickly.

    The Debye formula is a sum over pairs of atoms. Atoms of the same element with the same
    number of added hydrogens have the same scattering factor, so the sum over distances is
    done once for each pair of such types.
    """

    def __init__(
        self, structure: struc.AtomArray, q: np.ndarray, add_hydrogens: bool, with_shell: bool
    ):
        self.q = q
        coords = structure.coord.astype(float)
        elements = np.char.upper(structure.element.astype(str))
        if add_hydrogens:
            hydrogens = _missing_hydrogens(structure)
        else:
            hydrogens = np.zeros(len(coords), dtype=int)
        labels = list(zip(elements.tolist(), hydrogens.tolist(), strict=True))
        self.atom_types = sorted(set(labels))
        lookup = {label: i for i, label in enumerate(self.atom_types)}
        types = np.array([lookup[label] for label in labels])
        weights = np.ones(len(coords))
        n_types = len(self.atom_types) + 1

        if with_shell:
            heavy = ~np.isin(elements, ["H", "D"])
            if heavy.any():
                area, position = _surface(coords[heavy], elements[heavy])
                exposed = area > 0
                coords = np.concatenate([coords, position[exposed]])
                types = np.concatenate([types, np.full(exposed.sum(), n_types - 1)])
                weights = np.concatenate([weights, area[exposed]])

        self._total = np.bincount(types, weights, minlength=n_types)
        histogram, distances = _distance_histograms(coords, types, weights, n_types)
        own = np.diag(np.bincount(types, weights**2, minlength=n_types))
        self._pairs = np.empty((len(q), n_types, n_types))
        for i, q_i in enumerate(q):
            cross = histogram @ np.sinc(q_i * distances / np.pi)
            self._pairs[i] = own + cross + cross.T

        self._coefficients = [_get_coefficients(element) for element, _ in self.atom_types]
        self._vacuum = [get_form_factor(element, q) for element, _ in self.atom_types]

    def intensity(
        self,
        include_solvent: bool = True,
        solvent_density: float = 0.334,
        shell_density: float = 0.0,
        volume_scale: float = 1.0,
    ) -> np.ndarray:
        """Intensity for the given properties of the solvent."""
        f_hydrogen = get_form_factor("H", self.q)
        volume_hydrogen = FORM_FACTOR_COEFFS["H"]["volume"]
        factors = []
        for (_, n_hydrogen), coefficients, vacuum in zip(
            self.atom_types, self._coefficients, self._vacuum, strict=True
        ):
            f = vacuum + n_hydrogen * f_hydrogen
            if include_solvent:
                volume = coefficients["volume"] + n_hydrogen * volume_hydrogen
                radius_squared = (3 * volume / (4 * np.pi)) ** (2 / 3)
                displaced = solvent_density * volume_scale * volume
                f = f - displaced * np.exp(-(self.q**2) * radius_squared / 10)
            factors.append(f)
        # The shell points scatter like water molecules, normalized to one electron
        f_water = (get_form_factor("O", self.q) + 2 * f_hydrogen) / 10
        shell = shell_density if include_solvent else 0.0
        factors.append(shell * _SHELL_THICKNESS * f_water)
        f_all = np.array(factors).T
        intensity = np.einsum("qa,qab,qb->q", f_all, self._pairs, f_all)
        # Exact at q = 0, where all pairs are in phase
        at_zero = np.abs(self.q) < 1e-7
        intensity[at_zero] = (f_all[at_zero] @ self._total) ** 2
        return cast(np.ndarray, intensity)


def _check_coordinates(structure: struc.AtomArray) -> struc.AtomArray:
    """Return a single model with valid coordinates."""
    if structure.coord.ndim == 3:
        structure = cast(struc.AtomArray, structure[0])
    if structure.coord.ndim != 2 or structure.coord.shape[1] != 3:
        raise ValueError("structure coordinates must have shape (n_atoms, 3).")
    if not np.all(np.isfinite(structure.coord)):
        raise ValueError("structure coordinates must be finite.")
    return structure


def calculate_saxs_profile(
    structure: struc.AtomArray,
    q_min: float = 0.0,
    q_max: float = 0.5,
    n_points: int = 51,
    include_solvent: bool = True,
    solvent_density: float = 0.334,  # e/A^3 (Water)
    hydration_shell_density: float = DEFAULT_SHELL_DENSITY,
    add_hydrogens: bool = True,
    volume_scale: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Calculate the SAXS profile I(q) of a structure with the Debye formula.

    Every atom of the structure is included. Remove the water molecules of a crystal
    structure first, for example with `preprocess_structure`.

    Args:
        structure: Biotite AtomArray.
        q_min: Minimum q value (default 0.0).
        q_max: Maximum q value (default 0.5).
        n_points: Number of q points.
        include_solvent: If True, subtracts the displaced solvent and adds the hydration shell.
        solvent_density: Electron density of the bulk solvent (e/A^3).
        hydration_shell_density: Excess electron density of the hydration shell over the bulk
            solvent (e/A^3), in a layer of 3 A at the surface. Usually between 0 and 0.03.
        add_hydrogens: If True, accounts for the hydrogen atoms of residues that have none.
        volume_scale: Factor for the volumes of the displaced solvent, usually within 5% of 1.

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

    q = np.linspace(q_min, q_max, n_points)
    if structure.array_length() == 0:
        logger.warning("Attempted to calculate SAXS profile for an empty structure.")
        return q, np.zeros(n_points)

    structure = _check_coordinates(structure)
    if structure.array_length() > 1 and np.all(structure.atom_name == "CA"):
        logger.warning(
            "The structure contains only C-alpha atoms. The solvent model needs all atoms, "
            "so the profile will not be realistic."
        )
    logger.info(f"Calculating SAXS profile for {structure.array_length()} atoms...")
    with_shell = include_solvent and hydration_shell_density != 0
    model = _ScatteringModel(structure, q, add_hydrogens, with_shell)
    return q, model.intensity(
        include_solvent, solvent_density, hydration_shell_density, volume_scale
    )


class SaxsSimulator:
    """Stateful SAXS simulator for ensembles."""

    def __init__(
        self,
        q_min: float = 0.0,
        q_max: float = 0.5,
        n_points: int = 51,
        include_solvent: bool = True,
        hydration_shell_density: float = DEFAULT_SHELL_DENSITY,
        add_hydrogens: bool = True,
    ):
        self.q_min = q_min
        self.q_max = q_max
        self.n_points = n_points
        self.include_solvent = include_solvent
        self.hydration_shell_density = hydration_shell_density
        self.add_hydrogens = add_hydrogens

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
                    add_hydrogens=self.add_hydrogens,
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
                    add_hydrogens=self.add_hydrogens,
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
            add_hydrogens=self.add_hydrogens,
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
