import io
import os
from pathlib import Path
import re
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
import pytest

from cavotf import cli, local, local_progress, workflow
from cavotf.config import ConfigError, load_config
from cavotf.dynamics import initialize_cavity
from cavotf.geometry import prepare_run_directories
from cavotf.resources.DFTB_clean import dftb


@pytest.fixture
def input_path(tmp_path):
    base = tmp_path / "cálculo local"
    geometry = base / "geometry seeds" / "water box"
    geometry.mkdir(parents=True)
    (geometry / "xyz.dat").write_text("1 O 0 0 0\n2 H 0.9 0 0\n3 H 0 0.9 0\n")
    (geometry / "vel.dat").write_text("0 0 0\n0 0 0\n0 0 0\n")
    path = base / "input file.txt"
    path.write_text(
        "[general]\ngeometry_path = geometry seeds\ninit_xyz_file = xyz.dat\n"
        "init_vel_file = vel.dat\nuse_thermostat = false\n"
        "[physics]\nnk = 1\nLx = 200000\nbeta = 1052.8\nlambda = 0.001\n"
        "omega_c = 0.213 / 27.2114\neta_b = 0.0002\nnatoms = 3\n"
        "thermal_steps = 2\ntotaltime = 0.91\ndipole_derivative_interval = 1\n"
        "dipole_derivative_method = autograd\n"
        "[calculator]\nengine = aimnet2\n[dftb]\nlabel = OH2\n"
        "[hpc]\nexecution = LoCaL\ncpus_per_job = 1\n",
        encoding="utf-8",
    )
    return path


def replace_input(path, old, new):
    path.write_text(path.read_text(encoding="utf-8").replace(old, new), encoding="utf-8")


def test_config_modes_and_case(input_path):
    config = load_config(input_path)
    assert config.hpc.execution == "local"
    assert config.physics.Lx == 200000
    assert config.hpc.partition is config.hpc.account is config.hpc.sbatch_template is None
    replace_input(input_path, "execution = LoCaL\n", "")
    assert load_config(input_path).hpc.execution == "slurm"
    replace_input(input_path, "Lx =", "lx =")
    with pytest.raises(ConfigError, match="Lx"):
        load_config(input_path)


@pytest.mark.parametrize(
    ("old", "new", "message"),
    [
        ("LoCaL", "ssh", "execution must be 'local' or 'slurm'"),
        ("nk = 1", "nk = 2", "Set .*nk = 1"),
        ("cpus_per_job = 1", "cpus_per_job = 0", "cpus_per_job must be a positive integer"),
        ("cpus_per_job = 1", "cpus_per_job = 1.5", "cpus_per_job must be a positive integer"),
    ],
)
def test_invalid_config(input_path, old, new, message):
    replace_input(input_path, old, new)
    with pytest.raises(ConfigError, match=message):
        load_config(input_path)
    assert not (input_path.parent / "run-0").exists()


def test_local_validate_is_read_only(input_path, monkeypatch, capsys):
    def unexpected(*args, **kwargs):
        pytest.fail("Validation attempted to execute the simulation")

    monkeypatch.setattr(workflow, "prepare_get_mu", unexpected)
    monkeypatch.setattr(subprocess, "Popen", unexpected)
    monkeypatch.setattr(local, "initialize_cavity", unexpected)
    base = input_path.parent
    before = set(base.rglob("*"))
    cli.main(["--config", str(input_path), "validate"])
    output = capsys.readouterr().out
    assert output.count("Mandal Group") == 1
    assert output.index("Mandal Group") < output.index("cavOTF | Local Execution")
    assert "Production steps     3" in output
    assert "Requested duration   0.910 fs" in output
    assert "Actual duration      0.900 fs" in output
    assert "Automatic differentiation" in output
    assert "Would start a loopback cavity server" in output
    assert set(base.rglob("*")) == before

    missing = base / "geometry seeds" / "water box" / "vel.dat"
    missing.unlink()
    with pytest.raises(FileNotFoundError, match="vel.dat"):
        workflow.validate_workflow(load_config(input_path))
    assert set(base.rglob("*")) == before - {missing}


def test_slurm_dispatch_still_uses_multiprog(input_path, monkeypatch):
    replace_input(input_path, "execution = LoCaL\n", "")
    config = load_config(input_path)
    monkeypatch.setattr(workflow, "_wait_for_dipoles", lambda *args: None)
    monkeypatch.setattr(workflow, "initialize_cavity", lambda *args, **kwargs: None)
    submissions = []
    monkeypatch.setattr(workflow, "submit_job", lambda path, **kwargs: submissions.append(path.name))
    workflow.validate_workflow(config)
    assert not (input_path.parent / "run-0").exists()
    workflow.run_workflow(config)
    assert submissions == ["get_mu.sh", "run.sh"]
    assert (input_path.parent / "run.conf").is_file()


@pytest.mark.parametrize("existing", ["run-0", "qkpk.dat", local.LOCK_DIR])
def test_protect_existing_results_and_lock(input_path, existing):
    path = input_path.parent / existing
    if existing == "run-0":
        path.mkdir()
        path = path / "qt.out"
    path.write_text("previous output")
    with pytest.raises(FileExistsError):
        workflow.run_workflow(load_config(input_path))
    assert path.read_text() == "previous output"


def test_geometry_preparation_is_exclusive_in_local_mode(input_path):
    run_dir = input_path.parent / "run-0"
    run_dir.mkdir()
    marker = run_dir / "qt.out"
    marker.touch()
    with pytest.raises(FileExistsError):
        prepare_run_directories(load_config(input_path))
    assert marker.is_file()


def test_local_rejects_extend_and_skipping_dipole(input_path):
    with pytest.raises(ConfigError, match="does not support extend"):
        workflow.run_workflow(load_config(input_path), extend=True)
    replace_input(input_path, "cpus_per_job = 1", "cpus_per_job = 1\nrun_get_mu = false")
    with pytest.raises(ConfigError, match="run_get_mu = true"):
        workflow.run_workflow(load_config(input_path))
    assert not (input_path.parent / "run-0").exists()


@pytest.fixture
def lightweight_launch(tmp_path, monkeypatch):
    launch = local._start_process
    processes = []
    scripts = {}

    def start(command, cwd, env, log):
        assert Path(cwd).is_absolute()
        assert "--config" in command
        assert Path(command[command.index("--config") + 1]).is_file()
        assert all(env[name] == "1" for name in local.THREAD_VARIABLES)
        assert "CAVOTF_GPU_SOCKET" not in env
        script = scripts.get(command[0].name)
        if script is not None:
            replacement = tmp_path / command[0].name
            replacement.write_text(script, encoding="utf-8")
            command = [replacement, *command[1:]]
        process = launch(command, cwd, env, log)
        processes.append(process)
        return process

    scripts["get_mu.py"] = "from pathlib import Path; Path('dmu.dat').write_text('0.0')"
    monkeypatch.setenv("CAVOTF_GPU_SOCKET", "do-not-inherit")
    monkeypatch.setattr(local, "_start_process", start)
    yield scripts, processes
    for process in processes:
        if process.poll() is None:
            process.kill()
            process.wait(timeout=5)


def test_setup_only(input_path, lightweight_launch, capsys):
    _, processes = lightweight_launch
    replace_input(input_path, "cpus_per_job = 1", "cpus_per_job = 1\nrun_dynamics = false")
    workflow.run_workflow(load_config(input_path))
    assert len(processes) == 1 and processes[0].returncode == 0
    assert (input_path.parent / "run-0" / "initial.dat").is_file()
    assert "Local initialization completed" in capsys.readouterr().out


@pytest.mark.parametrize(
    ("script", "source", "message"),
    [
        ("get_mu.py", "raise SystemExit(7)", "Initial dipole calculation failed"),
        ("get_mu.py", "pass", "did not produce dmu.dat"),
        ("server_DFTB.py", "pass", "Cavity server exited before completing"),
        ("server_DFTB.py", "import time; time.sleep(60)", "Timed out after"),
        ("client_DFTB.py", "raise SystemExit(9)", "MD client failed"),
    ],
)
def test_failure_reaps_children(input_path, lightweight_launch, monkeypatch, caplog,
                                script, source, message):
    scripts, processes = lightweight_launch
    scripts[script] = source
    if "sleep" in source:
        wait_for_server = local._wait_for_server
        monkeypatch.setattr(local, "_wait_for_server",
                            lambda process, path: wait_for_server(process, path, timeout=0.3))
    with pytest.raises(SystemExit) as exit_code:
        cli.main(["--config", str(input_path), "run"])
    assert exit_code.value.code == 1
    assert message in caplog.text
    assert "Diagnostic log" in caplog.text
    assert all(child.poll() is not None for child in processes)
    assert not (input_path.parent / local.LOCK_DIR).exists()
    assert not (input_path.parent / "server_hostname.txt").exists()
    assert (input_path.parent / "run-0" / "get_mu.log").is_file()


def test_interrupt_reaps_children(input_path, lightweight_launch, monkeypatch, capsys):
    scripts, processes = lightweight_launch
    scripts["client_DFTB.py"] = "import time; time.sleep(60)"

    def interrupt(server, client, progress):
        endpoint = input_path.parent / "server_hostname.txt"
        host, port = endpoint.read_text().splitlines()
        assert host == "127.0.0.1"
        assert 0 < int(port) <= 65535
        raise KeyboardInterrupt

    monkeypatch.setattr(local, "_wait_for_dynamics", interrupt)
    with pytest.raises(SystemExit) as exit_code:
        cli.main(["--config", str(input_path), "run"])
    assert exit_code.value.code == 130
    assert "Interrupted by Ctrl+C" in capsys.readouterr().err
    assert len(processes) == 3 and all(child.poll() is not None for child in processes)
    assert not (input_path.parent / local.LOCK_DIR).exists()
    assert not (input_path.parent / "server_hostname.txt").exists()


def test_normal_server_exit_can_precede_client(tmp_path):
    (tmp_path / local_progress.PROGRESS_FILE).write_text("3 1.5\n")
    progress = local_progress.ProgressDisplay(tmp_path, 3, 0.3)
    client_codes = iter([None, 0])
    local._wait_for_dynamics(
        SimpleNamespace(poll=lambda: 0),
        SimpleNamespace(poll=lambda: next(client_codes)),
        progress,
    )
    assert progress.completed == 3


def test_server_readiness_requires_a_loopback_endpoint(tmp_path):
    endpoint = tmp_path / "server_hostname.txt"
    server = SimpleNamespace(poll=lambda: None)
    endpoint.write_text("0.0.0.0\n12345\n")
    with pytest.raises(TimeoutError, match="cavity server endpoint"):
        local._wait_for_server(server, endpoint, timeout=0)
    endpoint.write_text("127.0.0.1\n12345\n")
    local._wait_for_server(server, endpoint, timeout=0)


@pytest.mark.parametrize("engine", ["aimnet2", "orbmol-v2", "dftb"])
def test_local_configures_torch_only_for_ml_backends(monkeypatch, engine):
    calls = []
    torch = SimpleNamespace(
        set_num_threads=lambda count: calls.append(("intra", count)),
        set_num_interop_threads=lambda count: calls.append(("inter", count)),
    )
    monkeypatch.setitem(sys.modules, "torch", torch)
    monkeypatch.setattr(dftb, "_CALCULATOR_BACKEND", "dftb")
    monkeypatch.setenv("CAVOTF_LOCAL_THREADS", "3")
    dftb.configure_calculator(engine)
    assert calls == ([] if engine == "dftb" else [("intra", 3), ("inter", 1)])


@pytest.mark.parametrize("interactive", [False, True])
def test_progress_timing_refresh_and_eta(tmp_path, monkeypatch, interactive):
    stream = io.StringIO()
    monkeypatch.setattr(stream, "isatty", lambda: interactive)
    monkeypatch.setattr(local_progress.sys, "stdout", stream)
    monkeypatch.setattr(local_progress, "get_terminal_size", lambda: os.terminal_size((120, 24)))
    now = 100.0
    monkeypatch.setattr(local_progress, "perf_counter", lambda: now)
    recorder = local_progress.ProgressRecorder(tmp_path)
    display = local_progress.ProgressDisplay(tmp_path, 10, 0.3)
    recorder.start()
    display.refresh()

    now = 100.2
    recorder.record(1)
    display.refresh()
    assert display.completed == 0

    now = 102.0
    recorder.record(2)
    display.refresh()
    assert display.elapsed == 2.0
    assert "ETA --" in stream.getvalue()
    if interactive:
        assert "1.00 steps/s" in stream.getvalue()
    else:
        assert "2/10" not in stream.getvalue()

    now = 111.0
    recorder.record(5)
    display.refresh()
    assert "50.0% | 5/10 | 11.00 s | 0.45 steps/s | ETA 11.00 s | 1.500 fs" in stream.getvalue()

    now = 112.0
    recorder.record(10, final=True)
    display.refresh()
    display.finish()
    output = stream.getvalue()
    assert "100.0% | 10/10" in output
    assert ("\r" in output) == interactive
    assert "\x1b" not in output


# Execute the bundled scientific scripts with deterministic forces and charges in
# separate Python processes. The server and the TCP exchange remain real.
FAKE_CALCULATOR = """
import runpy
import sys
import time
import types
from pathlib import Path

import numpy as np

script = Path(sys.argv[1])
sys.path.insert(0, str(script.parent))
sys.argv = sys.argv[1:]
backend = types.ModuleType("dftb")
charges = np.array([-0.8, 0.4, 0.4])
backend.configure_calculator = lambda *args, **kw: None
backend.cell_lengths = lambda box: box
backend.getForcesCharges = lambda positions, *args: (-positions * 0.00001, charges)
backend.getCharges = lambda *args: charges
backend.getdµ = lambda *args, **kw: charges
sys.modules["dftb"] = backend
sleep = time.sleep
time.sleep = lambda seconds: sleep(seconds) if seconds != 30 else None
runpy.run_path(str(script), run_name="__main__")
"""


def test_local_preserves_scientific_outputs(input_path, tmp_path, monkeypatch, capsys):
    # Subprocesses start outside the source tree. An unrelated cavotf on their
    # Python path must not override the package used by the launcher.
    other_install = tmp_path / "other installation" / "cavotf"
    other_install.mkdir(parents=True)
    (other_install / "__init__.py").write_text('raise ImportError("unrelated cavotf installation")\n')
    monkeypatch.setenv("PYTHONPATH", str(other_install.parent))

    start_process = local._start_process
    fake_calculator = tmp_path / "fake_calculator.py"
    fake_calculator.write_text(FAKE_CALCULATOR, encoding="utf-8")

    def start(command, cwd, env, log):
        if command[0].name != "server_DFTB.py":
            command = [fake_calculator, *command]
        return start_process(command, cwd, env, log)

    monkeypatch.setattr(local, "_start_process", start)
    initial = input_path.parent
    for name in local.ENDPOINT_FILES:
        (initial / name).write_text("stale endpoint")
    local_config = load_config(input_path)
    np.random.seed(120)
    workflow.run_workflow(local_config)
    initial_run = initial / "run-0"
    assert "Completed steps         3 / 3" in capsys.readouterr().out
    assert not any((initial / name).exists() for name in local.ENDPOINT_FILES)
    assert "Step xyz" not in (initial_run / "client.log").read_text()

    manual = tmp_path / "manual launch"
    manual.mkdir()
    manual_input = manual / input_path.name
    manual_input.write_text(input_path.read_text().replace("geometry seeds", str(local_config.general.geometry_path)))
    replace_input(manual_input, "execution = LoCaL\n", "")
    config = load_config(manual_input)
    run_dir, = prepare_run_directories(config)
    env = local._environment(1)
    work_args = ["--workdir", run_dir, "--config", config.path]
    template = config.general.clean_template_dir
    dipole = start([template / "get_mu.py", *work_args], run_dir, env, run_dir / "get_mu.log")
    assert dipole.wait(timeout=15) == 0
    np.random.seed(120)
    initialize_cavity(config, [run_dir])
    server = start([local.server_script_path(), "1", "--local", "--config", config.path],
                   manual, env, run_dir / "server.log")
    processes = [server]
    try:
        local._wait_for_server(server, manual / "server_hostname.txt")
        client = start([template / "client_DFTB.py", "0", "--base", manual, *work_args],
                       run_dir, env, run_dir / "client.log")
        processes.append(client)
        assert client.wait(timeout=15) == server.wait(timeout=15) == 0
    finally:
        local._stop_processes(processes)

    assert "Step xyz" in (run_dir / "client.log").read_text()
    assert "Step 3 of 3" in (run_dir / "client.log").read_text()
    for name in ("qt.out", "WaterMD_Cavity.xyz", "midpoint.dat", "initial.dat", "dmu.dat"):
        assert (initial_run / name).read_bytes() == (run_dir / name).read_bytes()
    for name in ("qkpk.dat", "results.txt"):
        assert (initial / name).read_bytes() == (manual / name).read_bytes()
    for name in ("time.dat", "logfile.txt"):
        local_log = re.sub(r"\d+\.\d+", "TIME", (initial / name).read_text())
        manual_log = re.sub(r"\d+\.\d+", "TIME", (manual / name).read_text())
        assert local_log == manual_log
    np.testing.assert_array_equal(np.loadtxt(initial_run / "qt.out")[:, 0], [0, 1, 2, 3])
