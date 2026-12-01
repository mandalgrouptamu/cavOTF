# =============================================================================
#  Project:     cavOTF.py
#  File:        client_DFTB.py
#  Author:      Sachith Wickramasinghe <sachithpw@tamu.edu>
#  Last update: 03/16/2026
#
#  Description:
#  This is the main client file to perform DFTB based MD simulations with cavOTF.py
#  Update: It now applies thermostat only for run-0 if enabled in the input.
# =============================================================================

from __future__ import annotations

import argparse
import json
from multiprocessing.connection import Client
import os
import pathlib
import socket
import sys
import time, glob
from types import SimpleNamespace
import subprocess


import numpy as np
from ase import Atoms
from ase.io import write
from cavotf.local_progress import ProgressRecorder
from cavotf.timing import ATOMIC_TIME_PER_FS
from cavotf.trajectory import write_charge_frame
from dftb import cell_lengths, configure_calculator, getForcesCharges, getCharges, getdµ
from funcLM import *  # noqa: F403,
import re

try:
    from cavotf.config import OutputConfig, load_config
    from cavotf.dynamics import apply_physics_overrides, make_param
except Exception:  # noqa: BLE001
    load_config = None
    apply_physics_overrides = None
    make_param = None
    OutputConfig = None


# def comm(msg, host, port):
#     msg["execTime"] = time.time()
#     payload = json.dumps(msg)
#     with socket.socket() as cli:
#         cli.connect((host, port))
#         cli.sendall(payload.encode())
#         reply = cli.recv(4096)
#     return reply.decode().strip()
    
# def comm(msg, host, port, chunk=65536):
#     msg["execTime"] = time.time()
#     payload = json.dumps(msg)
#
#     with socket.socket() as cli:
#         cli.connect((host, port))
#         cli.sendall(payload.encode("utf-8"))
#         cli.shutdown(socket.SHUT_WR)  # tell server we're done sending (often helps)
#
#         parts = []
#         while True:
#             data = cli.recv(chunk)
#             if not data:          # EOF: server closed its sending side
#                 break
#             parts.append(data)
#
#     return b"".join(parts).decode("utf-8").strip()
    
def comm(msg, host, port, chunk=65536):
    msg["execTime"] = time.time()
    payload = json.dumps(msg)

    with socket.socket() as cli:
        cli.connect((host, port))

        # Send one complete JSON message, terminated by newline
        cli.sendall((payload + "\n").encode("utf-8"))

        parts = []
        while True:
            data = cli.recv(chunk)
            if not data:
                break
            parts.append(data)

    return b"".join(parts).decode("utf-8").strip()
    
def request_gpu(path, operation, rj, natoms, atm, box, **options):
    """
    send calculation request thrue local socket and return the reply
    return: JSON object
    """
    request = {
        "operation": operation,          # str, e.g. "forces_charges"
        "rj": rj.tolist(),               # list[float], positions in bohr: x,y,z
        "natoms": int(natoms),
        "atm": atm,
        "box": np.asarray(box).tolist(),
        **options,                      # extra flags, e.g. method="autograd"
    }
    with Client(path, family="AF_UNIX") as connection:    # Open a connection and send request as UTF-8 JSON and decode the reply into a dict
        connection.send_bytes(json.dumps(request).encode("utf-8"))
        reply = json.loads(connection.recv_bytes())
    if "error" in reply:
        raise RuntimeError(reply["error"])
    return reply


def apply_config_overrides(params, cfg, idx: str):
    beta = cfg.physics.beta_run0 if idx == "0" else cfg.physics.beta
    apply_physics_overrides(params, cfg.physics, beta=beta)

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
    
def load_midpoints(path="midpoint.dat"):
    pat = re.compile(r"""
        \s*(\d+)\s*
        (\[[^\]]*\])\s*
        (\[[^\]]*\])\s*
        (\[[^\]]*\])\s*
        (\[[^\]]*\])
    """, re.S | re.X)

    out = []
    with open(path, "r") as f:
        text = f.read()

    for m in pat.finditer(text):
        i  = int(m.group(1))
        xk = np.fromstring(m.group(2)[1:-1], sep=" ")
        pk = np.fromstring(m.group(3)[1:-1], sep=" ")
        rj = np.fromstring(m.group(4)[1:-1], sep=" ")
        pj = np.fromstring(m.group(5)[1:-1], sep=" ")
        out.append((i, xk, pk, rj, pj))

    if not out:
        raise ValueError(f"No valid records found in {path}")

    return out


def _write_input_summary(cfg, params, atm_symbols: str, destination: pathlib.Path) -> None:
    lines = [
        f"Simulation run with configuration: {cfg.path}",
        f"Atomic symbols: {atm_symbols}",
        f"nk={params.nk}",
        f"beta={params.β}",
        f"lambda={params.λ}",
        f"omega_c={params.ωc}",
        f"eta_b={params.ηb}",
        f"steps={params.steps}",
        f"dt={params.dt}",
        f"thermal_steps={params.thermal_steps}",
    ]
    destination.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _default_output_config():
    if OutputConfig:
        return OutputConfig()
    return SimpleNamespace(
        write_logfile=True,
        write_results=True,
        record_k_space=True,
        print_k_space=False,
        write_xyz_trajectory=True,
        write_histogram=True,
        write_output_client=True,
        write_midpoint_snapshots=True,
    )

    
def parse_args(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("idx", type=str, nargs="?", default="0")
    parser.add_argument("--workdir", type=str, default=None, help="Run directory containing input files")
    parser.add_argument("--base", type=str, default=None, help="Base directory containing server_hostname.txt")
    parser.add_argument("--config", type=str, default=None, help="Path to cavotf input.txt")
    parser.add_argument("--atm-symbols", type=str, default="O33H66", help="Atomic symbols for the system")
    parser.add_argument("--extend", action="store_true", help="Continue from midpoint.dat")
    parser.add_argument("--indices", type=int, nargs="+", default=None)
    parser.add_argument("--workdirs", type=str, nargs="+", default=None)
    parser.add_argument("--gpu-socket", default=os.environ.get("CAVOTF_GPU_SOCKET") or None,help="Path to the worker's OrbMol calculator socket",)
    parser.add_argument("--local", action="store_true", help="Run one box with a managed local server")
    parser.add_argument("--verbose", action="store_true", help="Record detailed per-step messages in local mode")
    return parser.parse_args(argv)
    
def wait_for_server(base_dir, retry=True):
    file_path = pathlib.Path(base_dir) / "server_hostname.txt"

    while True:
        try:
            host, port = file_path.read_text().splitlines()[:2]
            return host.strip(), int(port)
        except (OSError, ValueError):
            if not retry:
                raise
            time.sleep(1)
            
def simulate_box(args, progress=None):
    workdir = pathlib.Path(args.workdir or pathlib.Path.cwd()).resolve()
    os.chdir(workdir)
    
    
    idx = args.idx
    local = getattr(args, "local", False)
    log_steps = not local or args.verbose
    output_cfg = _default_output_config()
    #params = param(physics = cfg.physics)
    atm = args.atm_symbols  # Legacy default retained as the CLI default

    derivative_interval = 5
    calculate_dipole_derivatives = True
    derivative_method = "finite-difference"
    thermostat_cfg = None
    if args.config and load_config and apply_physics_overrides:
        try:
            cfg = load_config(pathlib.Path(args.config))
            atm = str(cfg.dftb.parameters.get("label", atm))
            if make_param is not None:
                params = make_param(param, cfg.physics)
            else:
                params = param()
            apply_config_overrides(params, cfg, idx)
            derivative_interval = cfg.physics.dipole_derivative_interval
            calculate_dipole_derivatives = cfg.physics.calculate_dipole_derivatives
            derivative_method = cfg.physics.dipole_derivative_method
            output_cfg = cfg.outputs
            if (
                idx == "0"
                and cfg.general.use_thermostat
                and cfg.general.thermostat_type.lower() == "andersen"
            ):  
                thermostat_cfg = SimpleNamespace(
                    steps=cfg.general.thermostat_steps,
                    reassign_particles=cfg.general.thermostat_reassign_particles,
                    BetaScale = getattr(cfg.physics, "thermostat_BetaScale", 1.0)
                )
            _write_input_summary(cfg, params, atm, workdir / "input.cav")
        except Exception as exc:  # noqa: BLE001
            if local:
                raise
            print(f"Warning: failed to apply config overrides: {exc}")
            

    # time.sleep(30)

    t0 = time.time()
    bhr = 1.8897259886
    evdivA = 27.2114 * bhr
    AngdivPs2AU = bhr / 41341.3733365614
    natoms = params.natoms
    steps = params.steps
    dt = params.dt
    dt2 = dt / 2
    thermal_steps = params.thermal_steps
    # initialization block
    box = params.box
    i_start = 0
    
    gpu_socket =  getattr(args, "gpu_socket", None)
    
    def forces_and_charges(rj, natoms, atm, box):
        """
        get forces and charges, using gpu if a socket is set
        """
        if gpu_socket is None:
            return getForcesCharges(rj, natoms, atm, box)
        reply = request_gpu(gpu_socket, "forces_charges", rj, natoms, atm, box)
        return np.asarray(reply["forces"]), np.asarray(reply["charges"])
        
    def dipole_derivative(natoms, rj, μj, atm, box, dr, method):
        """
        get dipole derivative using gpu if a socket is set
        """
        if gpu_socket is None:
            return getdµ(natoms, rj, μj, atm, box, dr=dr, method=method)
        reply = request_gpu(gpu_socket, "dipole_derivative", rj, natoms, atm, box, mu=float(μj), dr=dr, method=method,)
        return np.asarray(reply["gradient"])
    
    if args.extend:
        records = load_midpoints("midpoint.dat")
        i_start, xk, pk, rj, pj = records[-1]
    
        xk = np.atleast_1d(xk).astype(float)
        pk = np.atleast_1d(pk).astype(float)
        rj = np.asarray(rj, dtype=float)
        pj = np.asarray(pj, dtype=float)
    
        rxj = rj[:natoms]
        ryj = rj[natoms:2 * natoms]
        rzj = rj[2 * natoms:3 * natoms]
        coordinates = np.column_stack((rxj, ryj, rzj))
    
        atoms = Atoms(atm, positions=coordinates / bhr)
        mass = atoms.get_masses() * 1822.8884
        atoms.set_cell(cell_lengths(box))
        atoms.set_pbc(True)
    
        masses = np.concatenate((mass, mass, mass))
    
        fj, charges = forces_and_charges(rj, natoms, atm, box)
        Rcom = np.sum(rj[:natoms] * mass) / np.sum(mass)
        μj = np.sum(charges * (rj[:natoms] - Rcom))
    
        print(f"Restarting from midpoint.dat at step {i_start}")
        
        
    else:
        coordina_initial = np.loadtxt("initXYZ.dat", usecols=(2, 3, 4))
        velocity_initial = np.loadtxt("initPxPyPz.dat", usecols=(0, 1, 2))
        coordinates = np.array(coordina_initial) * bhr
    
        velocity = np.array(velocity_initial) * AngdivPs2AU
        vx, vy, vz = velocity[:, 0], velocity[:, 1], velocity[:, 2]
    
        atoms = Atoms(atm, positions=coordinates / bhr)
        mass = atoms.get_masses() * 1822.8884
        box = params.box
        atoms.set_cell(cell_lengths(box))
        atoms.set_pbc(True)
        px, py, pz = vx * mass, vy * mass, vz * mass
    
        coordinates = atoms.get_positions(wrap=False) * bhr
        atoms.set_positions(coordinates / bhr)
    
        if output_cfg.write_xyz_trajectory:
            write("coordinates.xyz", atoms, format="xyz", append=True)
    
        pj = np.concatenate((px, py, pz))
        masses = np.concatenate((mass, mass, mass))
        rxj, ryj, rzj = coordinates[:, 0], coordinates[:, 1], coordinates[:, 2]
        rj = np.concatenate((rxj, ryj, rzj))
    
        fj, charges = forces_and_charges(rj, natoms, atm, box)
        μj = np.sum(charges * rxj)
    
        xk, pk = init(μj, params)  # noqa: F405
        x_save = np.zeros((int(thermal_steps * 0.1)))
        
    
        xk, pk = np.loadtxt("initial.dat").T
        xk = np.array([xk])
        pk = np.array([pk])
    
    # if output_cfg.write_histogram:
    #     data = np.histogram(x_save, bins=100)
    #     np.savetxt
    if output_cfg.write_histogram and not args.extend:
        data = np.histogram(x_save, bins=100)
        np.savetxt("hist_coupled.txt", np.c_[data[1][1:], data[0]])
    print("Thermalization done")
    
    with open("cavity_params.dat", "w") as f:
        f.write("=== Cavity parameters (sanity check) ===\n")
        f.write(f"nk              = {params.nk}\n")
        f.write(f"omega_c (Ha)    = {params.ωc:.8f}\n")
        f.write(f"omega_l (Ha)    = {params.ωl:.8f}\n")
        f.write(f"omega_lm (Ha)   = {params.ωlm:.8f}\n")
        f.write(f"beta            = {params.β}\n")
        f.write(f"lambda          = {params.λ}\n")
        f.write(f"eta_b           = {params.ηb}\n")
        f.write(f"thermal_steps   = {params.thermal_steps}\n")
        f.write(f"dL              = {params.dL}\n")
        f.write("\n")
    
        f.write("laser coupling:\n")
        f.write(f"  gl_n_active   = {np.count_nonzero(params.gl)}\n")
        f.write(f"  gl_max (Ha)   = {params.gl.max():.6e}\n")
        f.write(f"  gl_max (eV)   = {params.gl.max() * 27.2114:.6e}\n")
        f.write(f"  gl_n_activem   = {np.count_nonzero(params.glm)}\n")
        
        f.write("\n=== DEBUG BEFORE pk UPDATE ===\n")
        f.write(f"xk shape     = {np.shape(xk)}\n")
        f.write(f"pk shape     = {np.shape(pk)}\n")
        f.write(f"gl shape     = {np.shape(params.gl)}\n")
        f.write(f"dpk shape    = {np.shape(dpk(xk, μj, params, idx, t=0*dt))}\n")
        f.write(f"nk           = {params.nk}\n")
        f.write(f"idx           = {idx}\n")
        
        f.write("\n")
    
        f.write("First 10 gl values:\n")
        for i, g in enumerate(params.gl[:10]):
            f.write(f"  k={i:3d}  gl={g:.6e} Ha\n")

    if not args.extend:
        pk += dpk(xk, μj, params, idx, t=0*dt) * dt2  # noqa: F405
        pk = pk * np.cos(params.ωc * dt2) - params.ωc * xk * np.sin(params.ωc * dt2)

    f = None
    outfile = "qt.out"
    header = "# step    xk              pk              mu              fxt             fjt             Tk\n"
    
    if output_cfg.write_output_client:
        # If file already exists and is non-empty, just append without header
        if os.path.exists(outfile) and os.path.getsize(outfile) > 0:
            f = open(outfile, "a")
        else:
            # First time: create and write header
            f = open(outfile, "w")
            f.write(header)

    x0 = -(2 / params.ωc) * μj * params.ηb
    derivative_displacement = 0.01 if calculate_dipole_derivatives else False
    dµ = dipole_derivative(natoms, rj, μj, atm, box, dr=derivative_displacement, method=derivative_method,)

    output_format = "{0: >5d} {1: >#016.8f} {2: >#016.8f} {3: >#016.8f} {4: >#016.8f} {5: >#016.8f} {6: >#016.8f}"
    fjt = dpj(xk, fj[:natoms], dµ, μj, params, idx, t=0*dt)  # noqa: F405
    fxt = dpk(xk, μj, params, idx, t=0*dt)  # noqa: F405
    Tk = np.sum(pj**2 / (2 * masses))
    initial_step = i_start
    if output_cfg.write_output_client:
        print(output_format.format(initial_step, xk[0], pk[0], np.sum(μj), fxt, fjt[0], Tk), file=f)
        

    def andersen_thermostat(Px, Py, Pz, mass, β, timestep, N_atoms):
        N = len(Px)
        mass = np.asarray(mass)
        Px_new, Py_new, Pz_new = Px.copy(), Py.copy(), Pz.copy()
        reassign = np.zeros(N, dtype=bool)
        selected = np.random.choice(N, size=N_atoms, replace=False)
        reassign[selected] = True
        std_dev = np.sqrt(mass[reassign] / β)
        Px_new[reassign] = np.random.normal(0, std_dev)
        Py_new[reassign] = np.random.normal(0, std_dev)
        Pz_new[reassign] = np.random.normal(0, std_dev)
        return Px_new, Py_new, Pz_new

    def calculation(
        rj,
        pj,
        xk,
        pk,
        fj,
        μj,
        dµ,
        f,
        params,
        output_cfg,
        derivative_interval,
        calculate_dipole_derivatives,
        derivative_method,
        derivative_displacement,
        thermostat_cfg,
        i,
    ):
        pj[:natoms] += dpj(xk, fj[:natoms], dµ, μj, params, idx, t=(i*dt)) * dt2  # noqa: F405
        pj[natoms:3 * natoms] += fj[natoms:3 * natoms] * dt2
        rj += pj * dt / masses
        pk += dpk(xk, μj, params, idx, t=(i*dt)) * dt2  # noqa: F405

        fj, charges = forces_and_charges(rj, natoms, atm, box)
        Rcom = np.sum(rj[:natoms] * mass) / np.sum(mass)
        μj = np.sum(charges * (rj[:natoms] - Rcom))

        if calculate_dipole_derivatives and i % derivative_interval == 0:
            dµ = dipole_derivative(natoms, rj, μj, atm, box, dr=derivative_displacement, method=derivative_method,)
        elif not calculate_dipole_derivatives:
            dµ = charges

        fjt = dpj(xk, fj[:natoms], dµ, μj, params, idx, t=(i*dt+ dt2))  # noqa: F405
        fxt = dpk(xk, μj, params, idx, t=(i*dt+ dt2))  # noqa: F405

        pj[:natoms] += fjt * dt2
        pj[natoms:3 * natoms] += fj[natoms:3 * natoms] * dt2
        pk += fxt * dt2

        if thermostat_cfg and i == thermostat_cfg.steps:
            reassigned = min(thermostat_cfg.reassign_particles, natoms)
            pj[:natoms], pj[natoms:2 * natoms], pj[2 * natoms:3 * natoms] = andersen_thermostat(
                pj[:natoms],
                pj[natoms:2 * natoms],
                pj[2 * natoms:3 * natoms],
                mass,
                (params.β * thermostat_cfg.BetaScale),
                dt,
                reassigned,
            )

        if output_cfg.write_output_client and i % 2 == 0:
            if f:
                f.close()
            f = open("qt.out", "a")

        if output_cfg.write_midpoint_snapshots and i % 2 == 0:
            with open("midpoint.dat", "w") as f2:
                print(i + 1, xk, pk, rj, pj, file=f2)

        Tk = np.sum(pj**2 / (2 * masses))
        if output_cfg.write_output_client:
            print(output_format.format((i + 1), xk[0], pk[0], np.sum(μj), fxt, fjt[0], Tk), file=f)

        coordinates = np.column_stack((rj[:natoms], rj[natoms:2 * natoms], rj[2 * natoms:3 * natoms]))
        atoms.set_positions(coordinates / bhr)
        coordinates = atoms.get_positions(wrap=False) * bhr
        rj = np.concatenate((coordinates[:, 0], coordinates[:, 1], coordinates[:, 2]))

        if output_cfg.write_xyz_trajectory and i % derivative_interval == 0:
            rxj = rj[:natoms]
            ryj = rj[natoms:2 * natoms]
            rzj = rj[2 * natoms:3 * natoms]
            coordinates = np.column_stack((rxj, ryj, rzj))
            atoms.set_positions(coordinates / bhr)
            atoms.set_positions(atoms.get_positions(wrap=False))
            write_charge_frame(
                "WaterMD_Cavity.xyz",
                atoms,
                charges,
                step=i + 1,
                time_fs=(i + 1) * dt / ATOMIC_TIME_PER_FS,
            )
            if log_steps:
                print("Step xyz ", i + 1)

        return rj, pj, xk, pk, fj, μj, dµ, f

    q = xk[0]
    p = pk[0]
    sleeptime = 1.5

    # Pause with the initial state.
    dat = {
        "q": q,
        "p": p,
        "idx": idx,
        "killed": False,
        "step": i_start,
    }
    if progress:
        progress.start()
    reply = yield dict(dat)

    for i in range(i_start, i_start + steps):
        globalStep = reply["step"]

        while reply["step"] < i:
            time.sleep(sleeptime)
            if log_steps:
                print(f" Waiting..... (Server {globalStep} | Client {i})")
            reply = yield dict(dat)
            globalStep = reply["step"]

        q = reply["q"]
        p = reply["p"]
        xk[0] = q
        pk[0] = p

        if log_steps:
            print(q, f"Step {i + 1} of {i_start + steps}")

        rj, pj, xk, pk, fj, μj, dµ, f = calculation(
            rj,
            pj,
            xk,
            pk,
            fj,
            μj,
            dµ,
            f,
            params,
            output_cfg,
            derivative_interval,
            calculate_dipole_derivatives,
            derivative_method,
            derivative_displacement,
            thermostat_cfg,
            i,
        )

        # Pause with the state after this MD step.
        dat["step"] = i + 1
        dat["q"] = xk[0]
        dat["p"] = pk[0]
        reply = yield dict(dat)
        if progress:
            progress.record(i + 1, final=i + 1 == steps)

    dat["killed"] = True
    dat["step"] = i_start + steps
    dat["q"] = xk[0]
    dat["p"] = pk[0]

    if output_cfg.write_output_client and f:
        f.close()

    yield dict(dat)
    
def run_group(box_args, exchange):
    """Advance one step per box, then exchange one batch."""
    if not box_args:
        raise ValueError("A worker needs at least one box")

    previous_dir = pathlib.Path.cwd()
    simulations = [simulate_box(args) for args in box_args]

    try:
        # Initialize each box and collect its first message.
        messages = []
        for args, simulation in zip(box_args, simulations):
            os.chdir(args.workdir)
            messages.append(next(simulation))

        while True:
            # Every box must be at the same synchronization point.
            steps = {message["step"] for message in messages}
            finished = {message["killed"] for message in messages}

            if len(steps) != 1 or len(finished) != 1:
                raise ValueError("All boxes must reach the same step together")

            # Collect all boxes into one message.
            payload = {
                "indices": [int(message["idx"]) for message in messages],
                "q": [float(message["q"]) for message in messages],
                "p": [float(message["p"]) for message in messages],
                "step": messages[0]["step"],
                "killed": messages[0]["killed"],
            }

            reply = exchange(payload)

            if not reply.get("ok"):
                raise RuntimeError(
                    reply.get("error", "Batch exchange failed"))
            if reply["step"] != payload["step"]:
                raise RuntimeError("Server returned a different step")

            if payload["killed"]:
                return

            if (len(reply["q"]) != len(simulations)
                or len(reply["p"]) != len(simulations)):
                raise RuntimeError("Server returned the wrong number of box values")

            # Give each box its reply and advance it one step.
            next_messages = []

            for position, (args, simulation) in enumerate(zip(box_args, simulations)):
                local_reply = {
                    "ok": True,
                    "step": reply["step"],
                    "q": reply["q"][position],
                    "p": reply["p"][position],
                }

                os.chdir(args.workdir)
                next_messages.append(simulation.send(local_reply))
            messages = next_messages

    finally:
        try:
            for args, simulation in zip(box_args, simulations):
                os.chdir(args.workdir)
                simulation.close()
        finally:
            os.chdir(previous_dir)


def main():
    args = parse_args()
    box_args = None

    # Check the arguments before waiting for the server.
    if args.local and (args.indices is not None or args.extend or not args.config
                       or args.idx != "0" or args.gpu_socket):
        raise ValueError("--local requires box 0, --config, and a fresh run without a worker socket")
    if args.indices is not None:
        if not args.workdirs or len(args.indices) != len(args.workdirs):
            raise ValueError("Provide one work directory per box index")

        if (len(set(args.indices)) != len(args.indices) or any(i < 0 for i in args.indices)):
            raise ValueError("Box indices must be distinct and nonnegative")

        if args.base is None or args.config is None:
            raise ValueError("Grouped workers require --base and --config")

    elif args.workdirs is not None:
        raise ValueError("--workdirs requires --indices")

    workdir = pathlib.Path(args.workdir or pathlib.Path.cwd()).resolve()
    base_dir = pathlib.Path(args.base).resolve() if args.base else workdir.parent

    if args.config is not None:
        args.config = str(pathlib.Path(args.config).resolve())

    # Prepare separate settings for each box.
    if args.indices is not None:
        box_args = []

        for idx, directory in zip(args.indices, args.workdirs):
            local_args = argparse.Namespace(**vars(args))
            local_args.idx = str(idx)
            local_args.workdir = str(pathlib.Path(directory).resolve())
            box_args.append(local_args)

    host, port = wait_for_server(base_dir, retry=not args.local)
    if not args.local:
        time.sleep(30)

    # Grouped execution.
    if box_args is not None:
        run_group(
            box_args,
            lambda payload: json.loads(comm(payload, host, port)),)
        return

    # Existing single-box execution.
    progress = ProgressRecorder(workdir) if args.local else None
    simulation = simulate_box(args, progress)

    try:
        message = next(simulation)

        while True:
            reply = json.loads(comm(message, host, port))
            if not reply.get("ok"):
                raise RuntimeError(reply.get("error", "Server exchange failed"))
            if progress and reply["step"] != message["step"]:
                raise RuntimeError("Server did not complete the requested step")
            message = simulation.send(reply)

    except StopIteration:
        pass
    finally:
        simulation.close()
        if progress:
            progress.flush()


if __name__ == "__main__":
    main()
