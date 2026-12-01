# =============================================================================
#  Project:     cavOTF.py
#  File:        workflow.py
#  Author:      Amir H. Amini <amiramini@tamu.edu>
#  Modified by: Sachith Wickramasinghe <sachithpw@tamu.edu>
#  Last update: 03/16/2026
#  Description:
#      Workflow management for cavOTF.py simulations, including validation and execution.
# =============================================================================


from __future__ import annotations

import logging
import time
from pathlib import Path
from typing import Optional

from .config import Config
from .dftb import prepare_get_mu, prepare_run
from .dynamics import initialize_cavity
from .geometry import prepare_run_directories
from .hpc import render_sbatch, submit_job, write_sbatch

LOGGER = logging.getLogger(__name__)


def validate_workflow(config: Config) -> None:
    if config.hpc.execution == "local":
        from .local import validate_local_workflow

        return validate_local_workflow(config)

    # This routine performs a dry run of the workflow to validate configurations without executing any jobs.
    LOGGER.info("Validating workflow from %s", config.path)
    run_dirs = prepare_run_directories(config, dry_run=True)
    boxes_per_worker = config.hpc.boxes_per_worker
    nworkers = (len(run_dirs) + boxes_per_worker - 1) // boxes_per_worker
    get_mu_conf = prepare_get_mu(config, run_dirs, dry_run=True)
    run_conf = prepare_run(config, run_dirs, dry_run=True)
    LOGGER.info("Would create %s run directories", len(run_dirs))
    LOGGER.info("get_mu multiprog: %s", get_mu_conf)
    LOGGER.info("run multiprog: %s", run_conf)

    if config.hpc.run_get_mu:
        conf_files = (get_mu_conf if isinstance(get_mu_conf, list)else [get_mu_conf])
        for i, conf_path in enumerate(conf_files):
            ntask = min(200, nworkers - 200 * i)
            script_text = render_sbatch(config, conf_path, job_name="getMU", ntasks=ntask)
            LOGGER.info("Would submit get_mu sbatch script:\n%s", script_text)

    if config.hpc.run_dynamics:
        tasks_per_job = config.hpc.dynamics_tasks_per_job
        conf_files = (run_conf if isinstance(run_conf, list)else [run_conf])

        for i, conf_path in enumerate(conf_files):
            ntask = min(tasks_per_job, nworkers + 1 - tasks_per_job * i)
            script_text = render_sbatch(config, conf_path, job_name="Run", ntasks=ntask)
            LOGGER.info("Would submit dynamics sbatch script:\n%s", script_text)


def run_workflow(config: Config, extend: bool = False) -> None:
    if config.hpc.execution == "local":
        from .local import run_local_workflow

        return run_local_workflow(config, extend=extend)

    # This routine executes the full workflow, including job submission and monitoring.
    if extend:
        LOGGER.info("Extending workflow from %s", config.path)
    else:
        LOGGER.info("Running workflow from %s", config.path)
    run_dirs = prepare_run_directories(config, dry_run=False, extend=extend)
    boxes_per_worker = config.hpc.boxes_per_worker
    nworkers = (len(run_dirs) + boxes_per_worker - 1) // boxes_per_worker
    
    if extend:
        checkpoint_steps = {int((run_dir / "midpoint.dat").read_text().split()[0])for run_dir in run_dirs}

        if len(checkpoint_steps) != 1:
            raise ValueError("All boxes must restart from the same midpoint step")
    
    if not extend:
        get_mu_conf = prepare_get_mu(config, run_dirs, dry_run=False)
        if config.hpc.run_get_mu:
            if isinstance(get_mu_conf, list):
                for i in range(len(get_mu_conf)):
                    ntask = min(200, nworkers - 200 * i)
                    script_text = render_sbatch(config, get_mu_conf[i], job_name="getMU", ntasks=ntask)
                    script_path = write_sbatch(script_text, config.path.parent / f"get_mu_{i}.sh")
                    submit_job(script_path, dry_run=False)
        
            else:
                script_text = render_sbatch(config, get_mu_conf, job_name="getMU", ntasks=nworkers)
                script_path = write_sbatch(script_text, config.path.parent / "get_mu.sh")
                submit_job(script_path, dry_run=False)
            _wait_for_dipoles(run_dirs)
    
        # Initialize cavity coordinates using dmu.dat produced by get_mu.
        initialize_cavity(config, run_dirs, dry_run=False)
    else:
        LOGGER.info("Extend mode: skipping get_mu and cavity initialization")

    run_conf = prepare_run(config, run_dirs, dry_run=False, extend=extend)

    if config.hpc.run_dynamics:
        tasks_per_job = config.hpc.dynamics_tasks_per_job
        (config.path.parent / "server_hostname.txt").unlink(missing_ok=True)

        if isinstance(run_conf, list):
            for i in range(len(run_conf)):
                ntask = min(tasks_per_job, nworkers + 1 - tasks_per_job * i)
                script_text = render_sbatch(config, run_conf[i], job_name="Run", ntasks=ntask)
                script_path = write_sbatch(script_text, config.path.parent / f"run_{i}.sh")
                submit_job(script_path, dry_run=False)

        else:
            script_text = render_sbatch(config, run_conf, job_name="Run", ntasks=nworkers + 1)
            script_path = write_sbatch(script_text, config.path.parent / "run.sh")
            submit_job(script_path, dry_run=False)


def _wait_for_dipoles(run_dirs: list[Path], poll_interval: int = 30, timeout: Optional[int] = None) -> None:
    # This routine waits for all dmu.dat files to be produced, then proceeds.

    missing = _missing_dipoles(run_dirs)
    if not missing:
        return

    LOGGER.info("Waiting for %s dmu.dat files to be produced", len(missing))
    start = time.monotonic()
    while missing:
        if timeout is not None and (time.monotonic() - start) > timeout:
            missing_list = ", ".join(str(path) for path in sorted(missing))
            raise TimeoutError(f"Timed out waiting for dipole files: {missing_list}")

        time.sleep(poll_interval)
        missing = _missing_dipoles(run_dirs)

    LOGGER.info("All dmu.dat files detected; proceeding ...")


def _missing_dipoles(run_dirs: list[Path]) -> set[Path]:
    return {run_dir / "dmu.dat" for run_dir in run_dirs if not (run_dir / "dmu.dat").is_file()}

