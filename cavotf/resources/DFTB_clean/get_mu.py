# =============================================================================
#  Project:     cavOTF.py
#  File:        dftb.py
#  Author:      Sachith Wickramasinghe
#  Last update: 02/02/2026
#
#  Description:
#  DFTB+ input generator and dmu calculator.
# =============================================================================
from __future__ import annotations

import argparse
import os
import pathlib
import time

import numpy as np
from ase import Atoms
from ase.io import write

from dftb import cell_lengths, configure_calculator, getForcesCharges, getdµ
from funcLM import param

try:
    from cavotf.config import load_config
    from cavotf.dynamics import apply_physics_overrides, make_param
except Exception:  # noqa: BLE001
    load_config = None
    apply_physics_overrides = None
    make_param = None


ATM_SYMBOLS = "O33H66"  # Retained to preserve legacy behavior


def apply_config_overrides(params: param, config_path: pathlib.Path | None) -> None:
    """Apply configuration overrides from ``input.txt`` if available."""
    if not config_path or load_config is None or apply_physics_overrides is None:
        return

    cfg = load_config(config_path)
    apply_physics_overrides(params, cfg.physics)

    if cfg.hpc.dftb_prefix:
        os.environ["DFTB_PREFIX"] = str(cfg.hpc.dftb_prefix)
    if cfg.hpc.dftb_command:
        os.environ["DFTB_COMMAND"] = cfg.hpc.dftb_command
    print(f"Using calculator backend: {cfg.calculator.engine}", flush=True)
    configure_calculator(
        cfg.calculator.engine,
        dftb_options=cfg.dftb.parameters,
        orbmol_options=vars(cfg.orbmol),
        aimnet2_options=vars(cfg.aimnet2),
    )
    
def parse_args(argv=None):
    parser = argparse.ArgumentParser()
    directories = parser.add_mutually_exclusive_group()
    directories.add_argument("--workdir", type=str, default=None, help="Directory containing initXYZ.dat and initPxPyPz.dat")
    directories.add_argument("--workdirs", type=str, nargs="+", default=None,help="Box directories to process one after another")
    parser.add_argument("--config", type=str, default=None, help="Path to cavotf input.txt")
    parser.add_argument("--atm-symbols", type=str, default=ATM_SYMBOLS, help="Atomic symbols for the system")
    return parser.parse_args(argv)

def calculate_box(args) -> None:
    workdir = pathlib.Path(args.workdir) if args.workdir else pathlib.Path.cwd()
    os.chdir(workdir)

    config_path = pathlib.Path(args.config) if args.config else None
    cfg = load_config(pathlib.Path(args.config))
    if make_param is not None:
        params = make_param(param, cfg.physics)
    else:
        params = param()
    apply_config_overrides(params, config_path)

    print("Start")
    t0 = time.time()
    bhr = 1.8897259886
    evdivA = 27.2114 * bhr
    AngdivPs2AU = bhr / 41341.3733365614

    natoms = params.natoms
    dt = params.dt
    thermal_steps = params.thermal_steps

    coordina_initial = np.loadtxt("initXYZ.dat", usecols=(2, 3, 4))
    velocity_initial = np.loadtxt("initPxPyPz.dat", usecols=(0, 1, 2))
    coordinates = np.array(coordina_initial) * bhr  # a.u.

    atm_symbols = str(cfg.dftb.parameters.get("label", args.atm_symbols))

    atoms = Atoms(atm_symbols, positions=coordinates / bhr)
    mass = atoms.get_masses() * 1822.8884
    box = params.box
    atoms.set_cell(cell_lengths(box))
    atoms.set_pbc(True)

    coordinates = atoms.get_positions(wrap=False) * bhr
    atoms.set_positions(coordinates / bhr)

    write("coordinates.xyz", atoms, format="xyz", append=True)

    rxj, ryj, rzj = coordinates[:, 0], coordinates[:, 1], coordinates[:, 2]
    rj = np.concatenate((rxj, ryj, rzj))
    Rcom = np.sum(rj[:natoms] * mass) / np.sum(mass)

    fj, charges = getForcesCharges(rj, natoms, atm_symbols, box)
    µj = np.sum(charges * rxj)

    np.savetxt("dmu.dat", [µj], fmt="%.6f")
    print(f"Completed in {time.time() - t0:.2f} s")
    
def main(argv=None) -> None:
    args = parse_args(argv)
    starting_dir = pathlib.Path.cwd()

    # Resolve paths before changing into any box directory.
    workdirs = args.workdirs or [args.workdir or str(starting_dir)]
    workdirs = [pathlib.Path(path).resolve() for path in workdirs]

    if args.config:
        args.config = str(pathlib.Path(args.config).resolve())

    try:
        for index, workdir in enumerate(workdirs, start=1):
            box_args = argparse.Namespace(**vars(args))
            box_args.workdir = str(workdir)
            print(f"[get_mu] Box {index}/{len(workdirs)}: {workdir}", flush=True)
            calculate_box(box_args)
    finally:
        os.chdir(starting_dir)


if __name__ == "__main__":
    main()
