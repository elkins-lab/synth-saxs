import argparse
import logging
import sys
from typing import cast

import biotite.structure as struc
import biotite.structure.io as strucio
import numpy as np

from synth_saxs.engine import (
    DEFAULT_SHELL_DENSITY,
    calculate_p_dist,
    calculate_radius_of_gyration,
    calculate_saxs_profile,
    export_saxs_profile,
)
from synth_saxs.fitting import (
    fit_profile,
    fit_structure,
    interpolate_profile,
    load_experimental_data,
)
from synth_saxs.visualization import plot_p_dist, plot_saxs_results

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
logger = logging.getLogger(__name__)


def main() -> None:
    """Main entry point for the synth-saxs command line interface."""
    parser = argparse.ArgumentParser(
        description="synth-saxs: Simulate SAXS profiles from protein coordinates."
    )
    parser.add_argument("input", help="Input structure file (PDB or mmCIF).")
    parser.add_argument("-o", "--output", help="Output .dat file for the SAXS profile.")
    parser.add_argument("--q-max", type=float, default=0.5, help="Maximum q value (A^-1).")
    parser.add_argument("--n-points", type=int, default=51, help="Number of q points.")
    parser.add_argument(
        "--solvent-density", type=float, default=0.334, help="Solvent electron density (e/A^3)."
    )
    parser.add_argument(
        "--shell-density",
        type=float,
        default=DEFAULT_SHELL_DENSITY,
        help="Excess density of the hydration shell over the solvent (e/A^3, default: %(default)s).",
    )
    parser.add_argument(
        "--no-hydrogens",
        action="store_false",
        dest="add_hydrogens",
        help="Do not account for hydrogen atoms that are missing in the structure.",
    )
    parser.add_argument(
        "--keep-water",
        action="store_true",
        help="Keep the water molecules of the input file. They are removed by default, "
        "because the model already includes a hydration shell.",
    )
    parser.add_argument(
        "--no-solvent", action="store_false", dest="include_solvent", help="Disable solvent model."
    )
    parser.add_argument("--fit", help="Path to experimental .dat file to fit against.")
    parser.add_argument(
        "--q-unit",
        choices=["A", "nm"],
        default="A",
        help="Unit of q in the --fit file: A (1/Angstrom, default) or nm (1/nm, common in SASBDB).",
    )
    parser.add_argument(
        "--optimize-solvent",
        action="store_true",
        help="With --fit: also fit the hydration shell density and the displaced volume, "
        "within physical limits. Replaces --shell-density.",
    )
    parser.add_argument("--plot", help="Output path for the SAXS plot (e.g. report.png).")
    parser.add_argument(
        "--plot-type",
        choices=["standard", "kratky", "guinier", "porod", "all"],
        default="standard",
        help="Type of plot to generate.",
    )
    parser.add_argument("--p-dist", help="Calculate and save P(r) distribution plot (e.g. pr.png).")
    parser.add_argument(
        "--p-dist-dat", help="Calculate and save P(r) distribution data (r, P(r)) to .dat file."
    )

    args = parser.parse_args()
    if args.optimize_solvent and not args.fit:
        parser.error("--optimize-solvent requires --fit.")
    if args.optimize_solvent and not args.include_solvent:
        parser.error("--optimize-solvent cannot be combined with --no-solvent.")

    try:
        # 1. Load Structure
        logger.info(f"Loading structure from {args.input}...")
        structure = strucio.load_structure(args.input)
        if isinstance(structure, struc.AtomArrayStack):
            if structure.stack_depth() > 1:
                logger.info(f"Detected stack with {structure.stack_depth()} models. Using model 1.")
            structure = structure[0]
        structure = cast(struc.AtomArray, structure)
        if not args.keep_water:
            water = np.isin(structure.res_name, ["HOH", "DOD", "WAT"])
            if water.any():
                logger.info(
                    f"Removing {water.sum()} atoms of water. Use --keep-water to keep them."
                )
                structure = structure[~water]

        shell_density, volume_scale = args.shell_density, 1.0
        experiment = None
        if args.fit:
            experiment = load_experimental_data(args.fit, q_unit=args.q_unit)
            if args.optimize_solvent:
                logger.info("Fitting the hydration shell and the displaced volume...")
                best = fit_structure(
                    structure,
                    *experiment,
                    q_max=args.q_max,
                    add_hydrogens=args.add_hydrogens,
                    solvent_density=args.solvent_density,
                )
                shell_density, volume_scale = best.shell_density, best.volume_scale
                logger.info(
                    f"Solvent: shell density = {shell_density:.4f} e/A^3, "
                    f"volume scale = {volume_scale:.3f}, chi^2 = {best.chi_squared:.4f}"
                )

        # 2. Calculate SAXS Profile
        logger.info("Calculating SAXS profile...")
        q, intensity = calculate_saxs_profile(
            structure,
            q_max=args.q_max,
            n_points=args.n_points,
            include_solvent=args.include_solvent,
            solvent_density=args.solvent_density,
            hydration_shell_density=shell_density,
            add_hydrogens=args.add_hydrogens,
            volume_scale=volume_scale,
        )

        # 3. Fitting
        exp_data = None
        if experiment is not None:
            logger.info(f"Fitting to experimental data from {args.fit}...")
            q_exp, i_exp, err_exp = experiment
            i_calc_interp = interpolate_profile(q_exp, q, intensity)
            c, k, chi_sq = fit_profile(i_exp, err_exp, i_calc_interp)
            logger.info(f"Fit Results: c_scale = {c:.4e}, k_offset = {k:.4e}, chi^2 = {chi_sq:.4f}")
            exp_data = (q_exp, i_exp, err_exp, c, k)

        # 4. Export Data
        if args.output:
            export_saxs_profile(q, intensity, args.output)

        # 5. Visualization
        if args.plot:
            rg = calculate_radius_of_gyration(structure)
            plot_saxs_results(
                q,
                intensity,
                plot_type=args.plot_type,
                output_path=args.plot,
                rg=float(rg),
                exp_data=exp_data,
            )

        # 5. P(r) Calculation
        if args.p_dist or args.p_dist_dat:
            logger.info("Calculating P(r) distribution...")
            r, p_r = calculate_p_dist(structure)

            if args.p_dist_dat:
                data = np.column_stack([r, p_r])
                np.savetxt(args.p_dist_dat, data, header="r (A)      P(r)", fmt="%.6e")
                logger.info(f"P(r) data saved to {args.p_dist_dat}")

            if args.p_dist:
                plot_p_dist(r, p_r, output_path=args.p_dist)

    except Exception as e:
        logger.error(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
