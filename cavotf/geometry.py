# =============================================================================
#  Project:     cavOTF.py
#  File:        geometry.py
#  Author:      Amir H. Amini <amiramini@tamu.edu>
#  Modified by: Sachith Wickramasinghe <sachithpw@tamu.edu>
#  Last update: 03/16/202625
#  Description:
#      Geometry preparation utilities for cavOTF.py simulations.
# =============================================================================
from __future__ import annotations

import logging
import random
import shutil
from pathlib import Path
from typing import Iterable, List

from .config import Config

LOGGER = logging.getLogger(__name__)


def _copy_tree(src: Path, dst: Path) -> None:
    if not src.exists():
        raise FileNotFoundError(f"Template directory not found: {src}")
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(src, dst)


def collect_geometry_cases(geometry_path: Path) -> List[Path]:
    # Retrieve all subdirectories under the specified geometry path.
    if not geometry_path.is_dir():
        raise FileNotFoundError(f"Geometry path does not exist: {geometry_path}")
    entries = [p for p in geometry_path.iterdir() if p.is_dir()]
    if not entries:
        raise FileNotFoundError(f"No geometry subfolders found under {geometry_path}")
    return entries


def prepare_run_directories(config: Config, dry_run: bool = False, extend: bool = False) -> List[Path]:
    # Create run directories, each initialized with geometry and velocity files.
    logger = LOGGER.getChild("prepare")
    base = config.path.parent
    
    if extend:
        run_dirs = [base / f"run-{idx}" for idx in range(config.physics.nk)]
        logger.info("Using %s existing run directories for extend mode", len(run_dirs))

        if dry_run:
            return run_dirs

        for run_dir in run_dirs:
            if not run_dir.exists():
                raise FileNotFoundError(f"Extend mode requested but run directory does not exist: {run_dir}")
            if not (run_dir / "midpoint.dat").is_file():
                raise FileNotFoundError(f"Extend mode requested but midpoint.dat not found in: {run_dir}")

        return run_dirs
    
    cases = collect_geometry_cases(config.general.geometry_path)
    if len(cases) == 0:
        raise ValueError(f"No geometry folders found in: {config.general.geometry_path}")

    if len(cases) < config.physics.nk:
        logger.warning(
            f"\033[91mFound {len(cases)} geometry folders but need "
            f"{config.physics.nk} for nk trajectories\033[0m"
        )
        random.shuffle(cases)
        selected = (cases * ((config.physics.nk + len(cases) - 1) // len(cases)))[:config.physics.nk]
    else:
        random.shuffle(cases)
        selected = cases[: config.physics.nk]
    level = logging.DEBUG if config.hpc.execution == "local" else logging.INFO
    logger.log(level, "Preparing %s run directories from %s geometries", config.physics.nk, len(cases))

    run_dirs: List[Path] = []
    # base = config.path.parent
    for idx, case in enumerate(selected):
        run_dir = base / f"run-{idx}"
        run_dirs.append(run_dir)
        logger.debug("Setting up %s from source %s", run_dir, case)
        if dry_run:
            continue
        # if extend:
        #     if not run_dir.exists():
        #         raise FileNotFoundError(f"Extend mode requested but run directory does not exist: {run_dir}")
        #     if not (run_dir / "midpoint.dat").is_file():
        #         raise FileNotFoundError(f"Extend mode requested but midpoint.dat not found in: {run_dir}")
        #     continue
        
        if config.hpc.execution != "local" and run_dir.exists():
            shutil.rmtree(run_dir)
        run_dir.mkdir(parents=True)
        xyz_src = case / config.general.init_xyz_file
        vel_src = case / config.general.init_vel_file
        if not xyz_src.is_file():
            raise FileNotFoundError(f"Initial geometry file not found: {xyz_src}")
        if not vel_src.is_file():
            raise FileNotFoundError(f"Initial velocity file not found: {vel_src}")
        shutil.copy2(xyz_src, run_dir / "initXYZ.dat")
        shutil.copy2(vel_src, run_dir / "initPxPyPz.dat")
    return run_dirs

