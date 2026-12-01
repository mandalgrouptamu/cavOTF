# cavOTF usage guide

This guide covers configuration, run directories, and local and Slurm execution. Use it alongside `input.txt.example` when customizing your own runs.

## Command line interface

- `cavotf --config input.txt validate` performs a dry run. Local validation checks settings, input paths and output paths. Slurm validation also renders the planned job scripts. Validation writes no simulation files and starts no jobs.
- `cavotf --config input.txt run` executes the workflow using `[hpc] execution`. Local runs launch Python processes on the current computer. Slurm runs submit jobs with `sbatch`.
- `cavotf --config input.txt extend` restarts an existing Slurm run from its checkpoint.

`python -m cavotf` is equivalent to invoking the `cavotf` console script.

## Configuration parsing

`cavotf.config` reads INI-style configuration files into dataclasses. All paths are resolved relative to the config file directory unless already absolute. The following sections are required:

### [general]
- `geometry_path`: directory containing one subfolder per trajectory seed. Each subfolder must include the geometry and velocity files specified below.
- `init_xyz_file`: filename (inside each geometry subfolder) holding atomic positions for the starting frame.
- `init_vel_file`: filename holding velocities for the same frame.
- `trajectory_prefix`: prefix used when generating trajectory names.
- `clean_template_dir` (optional): override path for the bundled `cavotf/resources/DFTB_clean` templates; defaults to the packaged copy.
- Thermostat settings (`use_thermostat`, `thermostat_type`, `thermostat_steps`, `collision_frequency`, `thermostat_reassign_particles`) mirror the defaults used in the packaged templates.

### [physics]

- `totaltime`: production simulation duration in femtoseconds (default `6000`, or 6 ps). The bundled timestep remains 0.3 fs, giving 20,000 steps by default. Nonmultiples are rounded down to whole steps; the duration must cover at least one step. This is separate from cavity `thermal_steps` and scheduler `walltime`. Set it before preparing a new run; editing it does not change running jobs.
- `nk`: number of trajectories/clients to spawn; must not exceed the number of geometry subfolders present under `geometry_path`.
- `beta`, `lambda`, `omega_c`, `eta_b`: cavity parameters forwarded into the bundled parameter object.
- Thermostat options: same meanings as in `[general]`; can be overridden per-physics section.
- `calculate_dipole_derivatives`, `dipole_derivative_method`, and `dipole_derivative_interval`: control whether dipole derivatives are computed, how they are computed, and how frequently. Methods are `charges`, `finite-difference`, and `autograd`; `autograd` is available with OrbMol-v2 and AIMNet2.
- `thermal_steps`: number of warmup steps used when initializing cavity coordinates.

### [outputs]
Booleans controlling which artifacts are produced during dynamics:
- `write_logfile`, `write_results`: enable logging and final results files.
- `record_k_space`, `print_k_space`: control whether k-space coordinates are recorded or echoed.
- `write_xyz_trajectory`, `write_histogram`, `write_output_client`, `write_midpoint_snapshots`: toggle client-side outputs written by the dynamics routines.

### [calculator]
Selects the ASE-compatible calculator backend used by both dipole collection and dynamics:
- `engine = dftb` keeps the existing DFTB+ behavior.
- `engine = orbmol-v2` loads OrbMol-v2 from `orb-models` and uses it for forces plus exposed latent charges.
- `engine = aimnet2` loads AIMNet2 from `aimnet` and uses it for forces plus predicted charges.

### [orbmol]
Used only when `[calculator] engine = orbmol-v2`:
- `device`: `cpu`, `cuda`, or another device string accepted by PyTorch. Use `cpu` for normal cavOTF CPU-parallel Access jobs.
- `precision`: forwarded to `pretrained.orbmol_v2`, for example `float32-high`.
- `charge`: system-level total charge stored as `atoms.info["charge"]`.
- `spin`: spin multiplicity stored as `atoms.info["spin"]`.
- `pbc`: whether the ASE atoms passed to OrbMol-v2 use periodic boundary conditions.
- `compile`: controls model compilation in `orb-models`; defaults to `false` so CPU-only cluster jobs do not require a working C++ compiler for `torch.compile`.
- `expose_experimental_charges`: defaults to true so cavOTF can use OrbMol-v2 latent charges in its dipole coupling.

Install the optional backend with `pip install "orb-models>=0.7.0"` or `pip install "cavotf[orbmol]"`. OrbMol-v2 currently requires Python 3.12 or newer through `orb-models`. For CPU-only installs, install CPU PyTorch first with `pip install torch --index-url https://download.pytorch.org/whl/cpu`, then install cavOTF/OrbMol-v2.

OrbMol-v2 checkpoints are downloaded through `cached-path`. On clusters, set `CACHED_PATH_CACHE_ROOT` to a scratch directory, for example `/scratch/user/<netid>/cache/cached_path`, before prefetching the weights and before submitting Slurm jobs.

### [aimnet2]
Used only when `[calculator] engine = aimnet2`:
- `model`: AIMNet2 model identifier; defaults to `aimnet2`.
- `device`: `cpu`, `cuda`, or another device string accepted by PyTorch.
- `charge`: system-level total charge passed to AIMNet2.
- `spin`: spin multiplicity passed to AIMNet2.
- `pbc`: whether periodic boundary conditions are passed with the simulation cell.
- `compile`: controls model compilation; defaults to `false` for CPU-only cluster jobs.
- `lrcoulomb_method`: AIMNet2 long-range Coulomb method; defaults to `ewald` for periodic water boxes. Set to `none` to skip configuration.
- `ewald_accuracy`, `cutoff`, `dsf_alpha`, and `ensemble_member`: optional AIMNet2 calculator settings.

Install the optional backend with `pip install "aimnet>=0.2.0"` or `pip install "cavotf[aimnet2]"`. AIMNet2 downloads model weights through the Hugging Face cache, so set `HF_HOME`, `XDG_CACHE_HOME`, and `TORCH_HOME` to scratch on quota-limited clusters.

### [dftb]
Provides overrides for ASE Dftb calculator keywords. Values are parsed intelligently:
- Numeric strings are converted to integers or floats when possible.
- `off`, `none`, or `false` (case-insensitive) remove an option from the defaults.
- String values are cleaned to avoid stray newlines in generated input.

### [hpc]

- `execution` defaults to `slurm`. Set it to `local` for a fresh run with `[physics] nk = 1`.
- `cpus_per_job` is a positive integer with a default of 1. Locally it sets the BLAS and OpenMP thread environment for each subprocess and the PyTorch intra-op thread count for the ML backends. PyTorch inter-op threads are set to 1.
- `run_get_mu` must be true in local mode because each fresh run needs its own `dmu.dat`. Set `run_dynamics = false` to stop after generating `initial.dat`.
- `dftb_prefix`: SK path exported as `DFTB_PREFIX` for ASE/DFTB+.
- `dftb_command` is the ASE command template for DFTB+ (defaults to `dftb+ > PREFIX.out`).
- `partition`, `account`, `walltime`, `memory`, and `sbatch_template` apply to Slurm jobs and can be omitted for local runs.

## Local run files

The molecular client writes scientific outputs such as `qt.out`, `WaterMD_Cavity.xyz`, and `midpoint.dat` in `run-0` beside the configuration file. The server writes outputs such as `qkpk.dat`, `results.txt`, and `time.dat` directly beside the configuration. Existing run directories or server outputs prevent a fresh run. For another run, use a new calculation directory with its own configuration file.

Local execution uses the bundled scripts and manages a loopback socket automatically. It retains `get_mu.log`, `server.log`, `client.log`, and the production timing log in `run-0`. The launcher removes its endpoint file and directory lock on success, error, or Ctrl+C. If the launcher is forcibly killed, check that its processes have stopped before removing a stale `.cavotf-local.lock`. Local checkpoint restart is currently unavailable. For Linux AIMNet2 CPU installation and platform details, see the [README](../../README.md#run-on-a-personal-computer).

## Workflow steps

1. **Geometry preparation (`cavotf.geometry`)**
   - Discovers all subfolders under `geometry_path` and ensures at least `nk` exist.
   - Randomly selects `nk` cases and copies `init_xyz_file` and `init_vel_file` into `run-<index>` directories.

2. **Calculator and multiprog setup (`cavotf.dftb`)**
   - Builds configuration files for the `get_mu` and dynamics phases using parameters from `[calculator]`, `[dftb]`, `[orbmol]`, `[outputs]`, and `[hpc]`.
   - Writes multiprog definitions consumed by `srun --multi-prog` in the sbatch script.

3. **Cavity initialization (`cavotf.dynamics`)**
   - Imports the parameter module bundled in the clean template directory and overrides key fields from `[physics]`.
   - Reads dipole values (`dmu.dat`) produced by the `get_mu` jobs, thermalizes cavity coordinates, and writes `initial.dat` to each run directory.

4. **Slurm integration (`cavotf.hpc`)**
   - Renders sbatch scripts using either the default template or a custom one. Context variables include job name, walltime, CPUs, memory, partition/account, DFTB paths, and the multiprog config.
   - Writes scripts to disk and submits them with `sbatch` unless the workflow is running in validation mode.

## Preparing geometry seeds

Each entry under `geometry_path` must look like:

```
geometry_path/
├─ case-000/
│  ├─ <init_xyz_file>
│  └─ <init_vel_file>
├─ case-001/
│  ├─ <init_xyz_file>
│  └─ <init_vel_file>
└─ ...
```

The names for `<init_xyz_file>` and `<init_vel_file>` come directly from the `[general]` section. If fewer than `nk` subfolders are present, the workflow raises an error during validation before any jobs are launched.

## Customizing sbatch scripts

If you need site-specific scheduler directives, point `sbatch_template` at a template file. Any placeholder surrounded by `{{...}}` in the template will be replaced with values from the workflow context. The default template sets `DFTB_PREFIX`, `DFTB_COMMAND`, and runs `srun --multi-prog` against the generated configuration file.

## Troubleshooting tips

- Use the `validate` command before `run` to confirm geometry counts, template resolution, and sbatch rendering.
- Ensure `sbatch` and `srun` are available in your environment; otherwise `run` will raise an error when trying to submit jobs.
- When overriding `clean_template_dir`, confirm the replacement directory contains the expected scripts (e.g., `funcLM.py`) required by `cavotf.dynamics.load_param`.
