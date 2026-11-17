# =============================================================================
#  Project:     cavOTF.py
#  File:        hpc.py
#  Author:      Amir H. Amini <amiramini@tamu.edu>
#  Last update: 11/16/2026
#
#  Description:
#      Management for sbatch script generation and job submission to HPC systems.
# =============================================================================

from __future__ import annotations

import logging
import os
import shlex
import subprocess
from pathlib import Path
from typing import Dict

from .config import Config

LOGGER = logging.getLogger(__name__)

DEFAULT_TEMPLATE = """#!/bin/bash
#SBATCH --job-name={{job_name}}
#SBATCH --time={{walltime}}
#SBATCH --nodes=1
#SBATCH --ntasks={{ntasks}}
#SBATCH --cpus-per-task={{cpus}}
#SBATCH --mem={{memory}}
#SBATCH --partition={{partition}}
#SBATCH --output=out.%j
{{account_line}}

export DFTB_PREFIX={{dftb_prefix}}
export DFTB_COMMAND="{{dftb_command}}"
export CACHED_PATH_CACHE_ROOT="${CACHED_PATH_CACHE_ROOT:-${XDG_CACHE_HOME:-$HOME/.cache}/cached_path}"
export TORCHINDUCTOR_CACHE_DIR="${TORCHINDUCTOR_CACHE_DIR:-${XDG_CACHE_HOME:-$HOME/.cache}/torchinductor}"
export TORCHDYNAMO_DISABLE="${TORCHDYNAMO_DISABLE:-1}"
export TORCH_COMPILE_DISABLE="${TORCH_COMPILE_DISABLE:-1}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-${SLURM_CPUS_PER_TASK:-1}}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-${SLURM_CPUS_PER_TASK:-1}}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-${SLURM_CPUS_PER_TASK:-1}}"
export TORCH_NUM_THREADS="${TORCH_NUM_THREADS:-${SLURM_CPUS_PER_TASK:-1}}"

srun --multi-prog {{conf_path}}
"""


def _render_template(template: str, context: Dict[str, str]) -> str:
    rendered = template
    for key, value in context.items():
        rendered = rendered.replace(f"{{{{{key}}}}}", value)
    return rendered


def render_sbatch(config: Config, conf_path: Path, job_name: str, ntasks: int) -> str:
    # This routine generates an sbatch script text based on the provided 
    # configuration and template.
    template_path = config.hpc.sbatch_template
    if template_path:
        template_text = template_path.read_text()
    else:
        template_text = DEFAULT_TEMPLATE

    account_line = f"#SBATCH --account={config.hpc.account}" if config.hpc.account else ""
    gpu_partition = config.hpc.gpu_partition if job_name == "Run" else None
    context = {
        "job_name": job_name,
        "walltime": config.hpc.walltime,
        "ntasks": str(ntasks),
        "cpus": str(config.hpc.cpus_per_job),
        "memory": config.hpc.memory,
        #"partition": config.hpc.partition or "compute",
        "partition": gpu_partition or config.hpc.partition or "compute",
        "gpu_line": "#SBATCH --gres=gpu:1" if gpu_partition else "",
        "account_line": account_line,
        "dftb_prefix": str(config.hpc.dftb_prefix or ""),
        "dftb_command": config.hpc.dftb_command or "dftb+ > PREFIX.out",
        "conf_path": str(conf_path),
        "config_path": shlex.quote(str(config.path)),
        "gpu_calculator_path": shlex.quote(str(config.general.clean_template_dir / "gpu_calculator.py")),
    }
    return _render_template(template_text, context)


def write_sbatch(script_text: str, path: Path, dry_run: bool = False) -> Path:
    LOGGER.info("Writing sbatch script to %s", path)
    if not dry_run:
        path.write_text(script_text)
        os.chmod(path, 0o755)
    return path


def submit_job(script_path: Path, dry_run: bool = False) -> None:
    # This routine submits the sbatch script to the job scheduler.
    cmd = ["sbatch", str(script_path)]
    LOGGER.info("Submitting job: %s", " ".join(cmd))
    if dry_run:
        return
    try:
        subprocess.run(cmd, check=True)
    except FileNotFoundError as exc:  # noqa: BLE001
        raise RuntimeError("sbatch command not found in PATH") from exc
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(f"sbatch submission failed: {exc}") from exc
