# =============================================================================
#  Project:     cavOTF.py
#  File:        dftb.py
#  Author:      Amir H. Amini <amiramini@tamu.edu>
#  Modified by: Sachith Wickramasinghe <sachithpw@tamu.edu>
#  Last update: 03/16/2026
#  Description:
#      DFTB+ integration routines.
#      Note: I will consider renaming this script later to avoid conflict.
# =============================================================================
from __future__ import annotations

import logging
from pathlib import Path
from typing import Iterable, List
import shlex

from .config import Config
from .resources import server_script_path

LOGGER = logging.getLogger(__name__)


def build_multiprog_commands(commands: Iterable[str]) -> List[str]:
    # Build multiprog commands with indices.
    return [f"{idx}  {cmd}" for idx, cmd in enumerate(commands)]


def write_conf(commands: Iterable[str], path: Path, dry_run: bool = False) -> Path:
    # Write the multiprog configuration file.
    lines = list(commands)
    LOGGER.debug("Writing multiprog configuration to %s", path)
    if not dry_run:
        path.write_text("\n".join(lines) + "\n")
    return path


def prepare_get_mu(config: Config, run_dirs: List[Path], dry_run: bool = False) -> Path:
    # Generate one initialization command per group of boxes.
    base = config.path.parent
    script = config.general.clean_template_dir / "get_mu.py"
    boxes_per_worker = getattr(config.hpc, "boxes_per_worker", 1)

    if (not isinstance(boxes_per_worker, int) or isinstance(boxes_per_worker, bool) or boxes_per_worker < 1):
        raise ValueError("boxes_per_worker must be a positive integer")

    commands = []

    for first in range(0, len(run_dirs), boxes_per_worker):
        group = run_dirs[first:first + boxes_per_worker]

        if boxes_per_worker == 1:
            command = ["python", str(script),"--workdir", str(group[0]),]
        else:
            command = ["python", str(script),"--workdirs", *map(str, group),]

        command.extend(["--config", str(config.path)])
        commands.append(shlex.join(command))

    # Keep the limit of 200 worker commands per submitted job.
    if len(commands) > 200:
        nc = len(commands)
        nfiles = (nc + 199) // 200
        conf_list = []

        for n in range(nfiles):
            prefixed = build_multiprog_commands(commands[n * 200:(n + 1) * 200])
            conf_list.append(write_conf(prefixed, base / f"get_mu{n}.conf", dry_run=dry_run,))
        return conf_list

    prefixed = build_multiprog_commands(commands)
    return write_conf(prefixed, base / "get_mu.conf", dry_run=dry_run)


def prepare_run(config: Config,run_dirs: List[Path], dry_run: bool = False, extend: bool = False,) -> Path:
    base = config.path.parent
    client_script = config.general.clean_template_dir / "client_DFTB.py"
    boxes_per_worker = getattr(config.hpc, "boxes_per_worker", 1)

    if (not isinstance(boxes_per_worker, int) or isinstance(boxes_per_worker, bool) or boxes_per_worker < 1):
        raise ValueError("boxes_per_worker must be a positive integer")

    # The server still receives the total number of physical boxes.
    commands = [shlex.join(["python", str(server_script_path()), str(len(run_dirs)), "--config", str(config.path),])]

    for first in range(0, len(run_dirs), boxes_per_worker):
        group = run_dirs[first:first + boxes_per_worker]

        if boxes_per_worker == 1:
            # Preserve the existing single-box command.
            command = ["python", str(client_script), str(first), "--workdir", str(group[0]), "--base", str(base), "--config", str(config.path),]
        else:
            # The final group may contain fewer boxes.
            indices = range(first, first + len(group))
            command = ["python", str(client_script), "--indices", *map(str, indices), "--workdirs", *map(str, group), "--base", str(base), "--config", str(config.path), ]

        if extend:
            command.append("--extend")

        commands.append(shlex.join(command))

    # All synchronized dynamics workers belong in the same job.
    
    
    # Split server + worker commands into jobs of at most 200 tasks.
    # if len(commands) > 200:
    #     conf_list = []
    #     for first in range(0, len(commands), 200):
    #         chunk = commands[first:first + 200]
    #         prefixed = build_multiprog_commands(chunk)
    #         path = base / f"run_{first // 200}.conf"
    #         conf_list.append(
    #             write_conf(prefixed, path, dry_run=dry_run)
    #         )
    #     return conf_list
    tasks_per_job = config.hpc.dynamics_tasks_per_job
    if len(commands) > tasks_per_job:
        conf_list = []
        for first in range(0, len(commands), tasks_per_job):
            chunk = commands[first:first + tasks_per_job]
            prefixed = build_multiprog_commands(chunk)
            path = base / f"run_{first // tasks_per_job}.conf"
            conf_list.append(write_conf(prefixed, path, dry_run=dry_run))
        return conf_list

    prefixed = build_multiprog_commands(commands)
    return write_conf(prefixed, base / "run.conf", dry_run=dry_run)

