<h1 align="center">cavOTF</h1>


<p align="center">
  <strong>On-the-fly cavity–molecular dynamics for vibrational polaritons</strong></br>
  <strong>Sachith Wickramasinghe, Amirhosein Amini, Arkajit Mandal, PCCP (2026)</strong>
</p>


<p align="center">
  <a href="https://pypi.org/project/cavotf/">
    <img src="https://img.shields.io/pypi/v/cavotf?color=blue" alt="PyPI">
  </a>
  <a href="https://www.python.org/">
    <img src="https://img.shields.io/badge/Python-%E2%89%A53.9-blue" alt="Python">
  </a>
  <a href="https://github.com/mandalgrouptamu/cavOTF/blob/main/LICENSE">
    <img src="https://img.shields.io/github/license/mandalgrouptamu/cavOTF" alt="License">
  </a>
  <a href="https://doi.org/10.1039/D5CP04879F">
    <img src="https://img.shields.io/badge/DOI-10.1039%2FD5CP04879F-red" alt="DOI">
  </a>
</p>





<p align="center">
  <img src="/logo.png" alt="CavityOTF" width="300"/>
</p>

Development code: https://github.com/msachithpw/cavityDFTB

**cavOTF** simulates molecular dynamics in optical cavities using DFTB+, AIMNet2, or OrbMol-v2. It supports Slurm on HPC systems and single-box local runs on a personal computer.

## Installation

If you select the DFTB+ backend, install DFTB+ and the Slater–Koster parameters for your system. The non-MPI build of DFTB+ has been tested with cavOTF. See the [DFTB+ Installation Guide](https://dftbplus-recipes.readthedocs.io/en/latest/introduction.html).

The package uses the **setuptools** build system and includes most required Python modules and resource templates. Ensure you have an up-to-date version of `setuptools` before installation.

To install **cavOTF**, you can simply run:

```bash
pip install cavotf
```
to get the most stable version.

You can also clone the repository and run:

```bash
pip install .
```
or directly

```bash
pip install git+https://github.com/mandalgrouptamu/cavOTF.git
```

To enable the OrbMol-v2 backend, install the optional dependency:

```bash
pip install "cavotf[orbmol]"
```

OrbMol-v2 support requires `orb-models>=0.7.0`, which currently requires Python 3.12 or newer.
On CPU-only clusters, install the CPU PyTorch wheel first to avoid downloading CUDA/Triton packages:

```bash
pip install torch --index-url https://download.pytorch.org/whl/cpu
pip install "cavotf[orbmol]"
```

The OrbMol-v2 CPU example sets `compile = false` to avoid requiring a C++ compiler for `torch.compile` on compute nodes.

To enable the AIMNet2 backend, install:

```bash
pip install "cavotf[aimnet2]"
```

On clusters, set `HF_HOME`, `XDG_CACHE_HOME`, and `TORCH_HOME` to scratch before prefetching the model weights or submitting jobs.

### Available Entry Points

Once installed, you can use the following commands:

- `cavotf --config input.txt validate` — Perform a dry run and show the planned workflow.
- `cavotf --config input.txt run` — Execute locally or submit jobs to Slurm according to `[hpc] execution`.
- `cavotf --config input.txt extend` — Continue a Slurm simulation from a previous run.
- `python -m cavotf --config input.txt ...` — Invoke the module programmatically, equivalent to the CLI.

## Quickstart

### Run on a personal computer

Install cavOTF with the AIMNet2 extra in a virtual environment. Use a Python version supported by AIMNet2 and PyTorch.

```bash
git clone https://github.com/mandalgrouptamu/cavOTF.git
cd cavOTF
python -m venv .venv
source .venv/bin/activate
python -m pip install '.[aimnet2]'
```

The local AIMNet2 example uses one periodic box of 33 water molecules from the repository's geometry files and runs 100 MD steps (30 fs) on one CPU thread. [Example input](examples/local_aimnet2/input.txt)

From the repository root, validate and run the example.

```bash
cavotf --config examples/local_aimnet2/input.txt validate
cavotf --config examples/local_aimnet2/input.txt run
```

cavOTF writes the example outputs under `examples/local_aimnet2/`. To run it again, copy `input.txt` to a fresh subdirectory of `examples/` so its relative geometry path still works.

For your own calculations, set `[physics] nk = 1` and `[hpc] execution = local`. Set `[hpc] cpus_per_job` to choose the numerical thread count.

cavOTF starts and stops its own loopback cavity server and MD client. AIMNet2 runs on the local CPU without Slurm, MPI, or DFTB+. AIMNet2 may fetch its weights on the first run. Validation reads the input and checks paths without starting calculators, fetching models, or writing simulation files.

The configuration directory holds the server outputs and a `run-0` directory for molecular outputs and diagnostic logs. Use a fresh calculation directory for each run. cavOTF refuses to overwrite existing outputs and retains partial results after a failure. Use `--verbose` before `run` to capture per-step client details in `run-0/client.log`.

Local execution currently supports one box and uses the bundled templates. Restart with `extend` is available for Slurm. Local AIMNet2 CPU execution was verified on x86-64 Linux. macOS, including Apple Silicon, is a target where the calculator dependencies are available. Native Windows, local DFTB+, and local OrbMol-v2 have not been tested for this change. See the [configuration guide](cavotf/docs/USAGE.md#hpc).

### Run through Slurm

1. Copy the `input.txt.example` file and modify the paths and parameters according to your system. Detailed descriptions of input options are provided within the file.
2. Ensure your geometry directory contains one subfolder per trajectory seed, with corresponding coordinate (`init_xyz_file`) and velocity (`init_vel_file`) files.
3. Run the following command to validate the sbatch scripts and ensure that the run directories will be created correctly:
   ```bash
   cavotf --config input.txt validate
   ```
4. Execute the full workflow with:
   ```bash
   cavotf --config input.txt run
   ```
   This will create the necessary run folders, initialize the cavity coordinates, and submit the required jobs through Slurm.
5. Optionally, modify the provided sbatch template to fit your cluster’s requirements. We recommend using the maximum allowable wall time to ensure the simulations run smoothly.

<!-- During execution, **cavOTF** will:

- Parse the configuration file into strongly-typed dataclasses (located in `cavotf.config`).
- Prepare the run directories and copy the seed geometries (handled by `cavotf.geometry`).
- Build the DFTB+ input files and multiprog definitions for dipole collection and dynamics (using `cavotf.dftb`).
- Render Slurm sbatch scripts, incorporating any custom template provided (`cavotf.hpc`).
- Initialize cavity coordinates based on generated dipoles before launching dynamics simulations (`cavotf.dynamics`). -->

## Configuration Overview

The `input.txt.example` file provides an example configuration, including all supported keys. Key sections include:

- **[general]** — Specifies the geometry path, initial coordinate/velocity filenames and optional overrides for bundled `DFTB_clean` templates. Modifications to the `DFTB_clean` folder should be done cautiously.
- **[physics]** — Defines the number of clients (`nk`), cavity parameters (`beta`, `lambda`, `omega_c`, `eta_b`), thermostat controls, dipole derivative options (`charges`, `finite-difference`, or ML `autograd`), and thermalization steps for cavity initialization.
- **[outputs]** — Controls for logfile and results generation, k-space tracking, and client-side outputs such as `qt.dat` and trajectory histograms.
- **[calculator]** — Selects the force/charge backend. The default is `engine = dftb`; use `engine = orbmol-v2` for OrbMol-v2 or `engine = aimnet2` for AIMNet2.
- **[orbmol]** — OrbMol-v2 runtime settings such as `device`, `precision`, total `charge`, and spin multiplicity. OrbMol-v2 requires the optional `orb-models` package and cavOTF uses its exposed latent charges for dipole coupling.
- **[aimnet2]** — AIMNet2 runtime settings such as `model`, `device`, total `charge`, spin multiplicity, PBC, and long-range Coulomb method. AIMNet2 requires the optional `aimnet` package and cavOTF uses AIMNet2 charges for dipole coupling.
- **[dftb]** — Override ASE DFTB+ calculator settings. Set values to `off` or `none` to omit default lines. The provided defaults are configured for a 99-atom water simulation, so modify these as needed.
- **[hpc]** — Selects `execution = local` or `execution = slurm` (the default). Also controls numerical threads, DFTB+ paths, and Slurm job settings.

## Atomic charges in the trajectory

When `write_xyz_trajectory = true`, the bundled MD client appends extended XYZ
frames to `WaterMD_Cavity.xyz`. Each atomic row contains `element x y z charge`,
with unwrapped coordinates in Å and the calculator's atomic charge in units of
the elementary charge. The header includes the cell, PBC flags, MD `step`, and
`time_fs`. With `engine = aimnet2`, these are the same AIMNet2 charges used to
calculate the corresponding `mu` in `qt.out`; no extra model evaluations are
performed. Other backends also write their already-computed charges.

Read the charges and reconstruct the recorded, center-of-mass-referenced dipole:

```python
import numpy as np
from ase.io import iread

for frame in iread("WaterMD_Cavity.xyz", format="extxyz"):
    q = frame.get_charges()
    x = frame.positions[:, 0] * 1.8897259886  # Å -> bohr, as in the MD client
    xcom = np.average(x, weights=frame.get_masses())
    mu_x = np.sum(q * (x - xcom))            # e * bohr
    print(frame.info["step"], frame.info["time_fs"], mu_x)
```

Match frames to `qt.out` using `step`, rather than the XYZ frame index. Snapshot
frequency still follows `[physics] dipole_derivative_interval`: `1` saves every
MD step, including when `calculate_dipole_derivatives = false`. Increasing the
interval reduces output size but also reduces the sampling rate available for
charge analysis. Existing frames are not rewritten; extending an old plain-XYZ
trajectory appends charge-bearing frames, but its older frames have no charges.
Readers that assume a blank comment line or exactly four columns must be updated
to accept extended XYZ. The initialization-only `coordinates.xyz` remains plain
XYZ.

<!-- Refer to `docs/USAGE.md` for a more detailed walkthrough of how these settings are parsed and utilized throughout the workflow. -->

<!-- ## Bundled Resources

The package includes the default `DFTB_clean` templates and `server_DFTB.py`, making these resources available even when running from an installed package. You can override the template directory via the `clean_template_dir` option in the `[general]` section if custom DFTB+ input files are required. -->

## Performance

Time scaling with number of atoms

<p align="left">
  <img src="/scaling_plot.png" alt="CavityOTF" width="600"/>
</p>
---


**Authors:**  
Sachith Wickramasinghe, Amir H. Amini, Arkajit Mandal  
November 2025, Chemistry Department, Texas A&M University

### Molecular cell

Set `cell` in `[physics]` to three positive orthorhombic lengths in Angstrom, separated by commas or spaces. The default is `10, 10, 10`. This is independent of the cavity length `Lx`. For the 960-atom ice system:

```ini
[physics]
totaltime = 6000   # production simulation time in fs (6 ps)
natoms = 960
cell = 78.228387655643715, 14.707145294364102, 9.036518515423753

[calculator]
engine = aimnet2

[aimnet2]
pbc = true

[dftb]
label = O320H640
```

The legacy `label` supplies the atom composition even with AIMNet2. Keep your other input settings. Use the updated built-in template; old custom templates or existing generated run directories must be updated or regenerated. Triclinic cells are not supported by this option.
