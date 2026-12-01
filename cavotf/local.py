"""Single-box execution with locally managed dipole, server, and MD processes."""

from contextlib import contextmanager
import logging
import math
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

from ase import Atoms

from .config import Config, InvalidOptionError
from .dynamics import initialize_cavity
from .geometry import collect_geometry_cases, prepare_run_directories
from .local_progress import ProgressDisplay, format_elapsed
from .resources import default_template_dir, server_script_path
from .timing import DEFAULT_TIMESTEP_FS, steps_for_duration

LOGGER = logging.getLogger(__name__)
ENDPOINT_FILES = ("server_hostname.txt", "server_hostname.txt.tmp")
SERVER_OUTPUTS = ("qkpk.dat", "time.dat", "results.txt", "logfile.txt")
LOCK_DIR = ".cavotf-local.lock"
LOG_FILES = ("get_mu.log", "server.log", "client.log")
THREAD_VARIABLES = (
    "OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "TORCH_NUM_THREADS",
    "CAVOTF_LOCAL_THREADS",
)
# Load the launcher's copy of cavotf before resolving the script's sibling
# imports. The calculation directory can be outside both the checkout and the
# installed package.
_SCRIPT_BOOTSTRAP = """
import sys

if sys.path and sys.path[0] == "":
    del sys.path[0]

import os.path
import runpy

package_root = sys.argv.pop(1)
sys.argv.pop(0)
sys.path.insert(0, package_root)
import cavotf
del sys.path[0]

script = sys.argv[0]
sys.path.insert(0, os.path.dirname(script))
runpy.run_path(script, run_name="__main__")
"""


def _validate_inputs(config: Config, *, extend: bool = False) -> Path:
    if extend:
        raise InvalidOptionError("Local execution does not support extend. Use a fresh calculation directory.")
    if config.physics.nk != 1:
        raise InvalidOptionError("Local execution requires exactly one molecular box. Set [physics] nk = 1.")
    if not config.hpc.run_get_mu:
        raise InvalidOptionError("A fresh local run requires [hpc] run_get_mu = true to create dmu.dat.")
    physics = config.physics
    if physics.natoms < 1 or physics.thermal_steps < 0 or physics.dipole_derivative_interval < 1:
        raise InvalidOptionError(
            "Local execution requires [physics] natoms and dipole_derivative_interval "
            "to be positive and thermal_steps to be nonnegative."
        )
    for name in ("beta", "beta_run0", "Lx", "omega_c"):
        value = getattr(physics, name)
        if not math.isfinite(value) or value <= 0:
            raise InvalidOptionError(f"[physics] {name} must be finite and positive for local execution.")
    if not math.isfinite(physics.lambda_) or physics.lambda_ < 0 or not math.isfinite(physics.eta_b):
        raise InvalidOptionError("[physics] lambda must be finite and nonnegative and eta_b must be finite.")
    if (config.hpc.run_dynamics and config.calculator.engine == "dftb"
            and physics.calculate_dipole_derivatives and physics.dipole_derivative_method == "autograd"):
        raise InvalidOptionError("DFTB+ requires dipole_derivative_method = charges or finite-difference.")
    try:
        atoms = Atoms(str(config.dftb.parameters.get("label", "O33H66")))
    except (KeyError, ValueError) as exc:
        raise InvalidOptionError("Set [dftb] label to the chemical formula of the molecular box.") from exc
    if len(atoms) != physics.natoms:
        raise InvalidOptionError("The atom count in [dftb] label must match [physics] natoms.")

    template = config.general.clean_template_dir
    if template.resolve() != default_template_dir().resolve():
        raise InvalidOptionError("Local execution requires the bundled templates. Remove [general] clean_template_dir.")
    scripts = [template / "get_mu.py", template / "funcLM.py"]
    if config.hpc.run_dynamics:
        scripts.extend((template / "client_DFTB.py", server_script_path()))
    for path in scripts:
        if not path.is_file():
            raise FileNotFoundError(f"Simulation script not found: {path}")

    if config.calculator.engine == "dftb" and config.hpc.dftb_prefix:
        if not config.hpc.dftb_prefix.is_dir():
            raise FileNotFoundError(f"DFTB+ parameter directory not found: {config.hpc.dftb_prefix}")
    for case in collect_geometry_cases(config.general.geometry_path):
        for filename in (config.general.init_xyz_file, config.general.init_vel_file):
            path = case / filename
            if not path.is_file():
                raise FileNotFoundError(f"Initial geometry or velocity file not found: {path}")
    return config.path.parent / "run-0"


def _check_outputs(run_dir: Path) -> None:
    for path in (run_dir, *(run_dir.parent / name for name in SERVER_OUTPUTS)):
        if path.exists() or path.is_symlink():
            raise FileExistsError(f"Existing simulation output at {path}. Use a fresh calculation directory.")
    for name in ENDPOINT_FILES:
        path = run_dir.parent / name
        if path.is_dir() and not path.is_symlink():
            raise FileExistsError(f"Expected an endpoint file, found a directory at {path}.")


@contextmanager
def _calculation_lock(base: Path):
    lock = base / LOCK_DIR
    try:
        lock.mkdir()
    except FileExistsError as exc:
        raise FileExistsError(f"Local calculation directory is locked at {lock}.") from exc
    try:
        yield
    finally:
        lock.rmdir()


def _environment(threads: int) -> dict[str, str]:
    env = os.environ.copy()
    env.update(dict.fromkeys(THREAD_VARIABLES, str(threads)))
    env.pop("CAVOTF_GPU_SOCKET", None)
    return env


def _start_process(command, cwd: Path, env, log: Path):
    options = ({"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP} if os.name == "nt"
               else {"start_new_session": True})
    package_root = Path(__file__).resolve().parents[1]
    with log.open("xb") as stream:
        return subprocess.Popen(
            [sys.executable, "-u", "-c", _SCRIPT_BOOTSTRAP, str(package_root), *map(str, command)],
            cwd=cwd, env=env, stdout=stream, stderr=subprocess.STDOUT, **options,
        )


def _signal_process(process, *, force: bool = False) -> None:
    try:
        if os.name == "nt":
            if force:
                process.kill()
            else:
                process.terminate()
        else:
            os.killpg(process.pid, signal.SIGKILL if force else signal.SIGTERM)
    except ProcessLookupError:
        pass


def _stop_processes(processes) -> None:
    # POSIX process groups also cover calculator subprocesses, such as DFTB+.
    remaining = [process for process in processes if process.poll() != 0]
    for process in remaining:
        _signal_process(process)
    for process in remaining:
        try:
            process.wait(timeout=3)
        except subprocess.TimeoutExpired:
            pass
        if os.name != "nt" or process.poll() is None:
            _signal_process(process, force=True)
        process.wait()


def _remove_endpoints(base: Path) -> None:
    for name in ENDPOINT_FILES:
        (base / name).unlink(missing_ok=True)


def _check_exit(name: str, code, *, early: bool = False) -> None:
    if code is not None and (code != 0 or early):
        detail = "failed" if code else "exited before completing its work"
        raise RuntimeError(f"{name} {detail} (exit code {code}).")


def _wait_for_server(server, endpoint: Path, timeout: float = 30.0) -> None:
    deadline = time.monotonic() + timeout
    while True:
        _check_exit("Cavity server", server.poll(), early=True)
        try:
            host, port = endpoint.read_text(encoding="ascii").splitlines()
            if host == "127.0.0.1" and 1 <= int(port) <= 65535:
                return
        except (FileNotFoundError, ValueError):
            pass
        if time.monotonic() >= deadline:
            raise TimeoutError(f"Timed out after {timeout:g} s waiting for the cavity server endpoint.")
        time.sleep(0.1)


def _wait_for_dynamics(server, client, progress: ProgressDisplay) -> None:
    deadline = None
    while True:
        server_code = server.poll()
        client_code = client.poll()
        progress.refresh()
        finished = progress.completed == progress.total
        _check_exit("Cavity server", server_code, early=not finished)
        _check_exit("MD client", client_code, early=not finished)
        if finished:
            if server_code == client_code == 0:
                return
            if deadline is None:
                deadline = time.monotonic() + 10.0
            if time.monotonic() >= deadline:
                raise TimeoutError("Timed out waiting for the client and server to finish shutting down.")
        time.sleep(0.1)


def _print_plan(config: Config, total: int) -> None:
    physics = config.physics
    engine = config.calculator.engine
    calculator, device = {
        "aimnet2": ("AIMNet2", config.aimnet2.device.upper()),
        "orbmol-v2": ("OrbMol-v2", config.orbmol.device.upper()),
        "dftb": ("DFTB+", "External executable"),
    }[engine]
    derivative = {
        "autograd": "Automatic differentiation",
        "charges": "Charges",
        "finite-difference": "Finite difference",
    }[physics.dipole_derivative_method] if physics.calculate_dipole_derivatives else "Disabled (charges)"
    print(
        "\n================ cavOTF | Local Execution ================\n"
        f"Execution mode       Local\nCalculator           {calculator}\n"
        f"Device               {device}\nMolecular boxes      {physics.nk}\n"
        f"Atoms                {physics.natoms}\nNumerical threads    {config.hpc.cpus_per_job}\n\n"
        f"Cavity energy        {physics.omega_c * 27.2114:.6f} eV\n"
        f"Coupling strength    {physics.eta_b:.6f} a.u.\n"
        f"Dipole derivatives   {derivative}\n"
        f"Derivative interval  {physics.dipole_derivative_interval} step(s)\n\n"
        f"Time step            {DEFAULT_TIMESTEP_FS:.3f} fs\n"
        f"Requested duration   {physics.totaltime:.3f} fs\n"
        f"Actual duration      {total * DEFAULT_TIMESTEP_FS:.3f} fs\n"
        f"Production steps     {total}\n", flush=True,
    )


def validate_local_workflow(config: Config) -> None:
    run_dir = _validate_inputs(config)
    _check_outputs(run_dir)
    lock = run_dir.parent / LOCK_DIR
    if lock.exists() or lock.is_symlink():
        raise FileExistsError(f"Local calculation directory is locked at {lock}.")
    _print_plan(config, steps_for_duration(config.physics.totaltime) if config.hpc.run_dynamics else 0)
    print(f"Would prepare {run_dir}, calculate its initial dipole, and initialize the cavity.")
    if config.hpc.run_dynamics:
        print("Would start a loopback cavity server and one MD client.")
    print("Local validation completed.")


def _print_summary(run_dir: Path, progress: ProgressDisplay, timings, total_time: float) -> None:
    print("\n================ Simulation completed successfully ================" if progress.total
          else "\n================ Local initialization completed ================")
    ps = progress.completed * progress.dt_fs / 1000
    if progress.total:
        print(f"Completed steps         {progress.completed} / {progress.total}")
        print(f"Simulated duration      {ps:.6f} ps\n")
    for label, elapsed in timings.items():
        print(f"{label:<24} {format_elapsed(elapsed)}")
    print(f"{'Total wall time':<24} {format_elapsed(total_time)}")
    if progress.elapsed > 0:
        print(
            f"\nMean MD step time       {1000 * progress.elapsed / progress.completed:.1f} ms\n"
            f"Average MD rate         {progress.completed / progress.elapsed:.2f} steps/s\n"
            f"Simulation throughput   {ps * 3600 / progress.elapsed:.2f} ps/hour"
        )
    print(f"\nOutput directory\n    {run_dir}")


def run_local_workflow(config: Config, extend: bool = False) -> None:
    started = time.perf_counter()
    run_dir = _validate_inputs(config, extend=extend)
    base = run_dir.parent
    template = config.general.clean_template_dir
    total = steps_for_duration(config.physics.totaltime) if config.hpc.run_dynamics else 0
    progress = ProgressDisplay(run_dir, total, DEFAULT_TIMESTEP_FS)
    env = _environment(config.hpc.cpus_per_job)
    config_args = ["--config", config.path]
    work_args = ["--workdir", run_dir, *config_args]
    processes = []
    timings = {}
    stage = "Preparing molecular geometry"
    owns_endpoints = False
    stages = 4 if total else 3

    def launch(command, cwd, log):
        process = _start_process(command, cwd, env, run_dir / log)
        processes.append(process)
        return process

    with _calculation_lock(base):
        _check_outputs(run_dir)
        _print_plan(config, total)
        try:
            try:
                print(f"[1/{stages}] {stage}...", flush=True)
                start = time.perf_counter()
                run_dirs = prepare_run_directories(config)
                timings["Geometry preparation"] = time.perf_counter() - start

                stage = "Calculating initial molecular dipole"
                print(f"[2/{stages}] {stage} (calculator loading and force evaluation)...", flush=True)
                start = time.perf_counter()
                dipole = launch([template / "get_mu.py", *work_args], run_dir, "get_mu.log")
                _check_exit("Initial dipole calculation", dipole.wait())
                if not (run_dir / "dmu.dat").is_file():
                    raise RuntimeError("Initial dipole calculation did not produce dmu.dat.")
                timings["Initial dipole"] = time.perf_counter() - start
                print(f"      Initial dipole ready in {format_elapsed(timings['Initial dipole'])}.", flush=True)

                stage = "Initializing cavity coordinates"
                print(f"[3/{stages}] {stage}...", flush=True)
                start = time.perf_counter()
                initialize_cavity(config, run_dirs)
                timings["Cavity initialization"] = time.perf_counter() - start

                if total:
                    stage = "Starting cavity server"
                    print(f"[4/{stages}] Running cavity molecular dynamics...", flush=True)
                    start = time.perf_counter()
                    owns_endpoints = True
                    _remove_endpoints(base)
                    server = launch([server_script_path(), "1", "--local", *config_args], base, "server.log")
                    _wait_for_server(server, base / ENDPOINT_FILES[0])
                    timings["Server startup"] = time.perf_counter() - start

                    stage = "Running cavity molecular dynamics"
                    print("      Server ready. Loading the MD calculator and evaluating initial forces and derivatives...", flush=True)
                    start = time.perf_counter()
                    command = [template / "client_DFTB.py", "0", "--local", "--base", base, *work_args]
                    if LOGGER.isEnabledFor(logging.DEBUG):
                        command.append("--verbose")
                    client = launch(command, run_dir, "client.log")
                    _wait_for_dynamics(server, client, progress)
                    timings["Client startup and exit"] = max(0.0, time.perf_counter() - start - progress.elapsed)
                    timings["Production MD"] = progress.elapsed
            finally:
                try:
                    _stop_processes(processes)
                finally:
                    if owns_endpoints:
                        _remove_endpoints(base)
        except Exception as exc:
            progress.finish()
            raise RuntimeError(_failure_summary(stage, run_dir, progress, str(exc))) from exc
        except KeyboardInterrupt:
            if total:
                progress.refresh()
            progress.finish()
            print(_failure_summary(stage, run_dir, progress, "Interrupted by Ctrl+C."), file=sys.stderr)
            raise

    progress.finish()
    _print_summary(run_dir, progress, timings, time.perf_counter() - started)


def _failure_summary(stage: str, run_dir: Path, progress: ProgressDisplay, reason: str) -> str:
    lines = [f"Local execution stopped during {stage.lower()}. {reason}"]
    if progress.total:
        lines.append(f"Completed steps         {progress.completed} / {progress.total}")
    for name in LOG_FILES:
        path = run_dir / name
        if path.is_file():
            lines.append(f"Diagnostic log          {path}")
    return "\n".join(lines)
