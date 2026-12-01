# =============================================================================
#  Project:     cavOTF.py
#  File:        server_DFTB.py
#  Author:      Sachith Wickramasinghe <sachithpw@tamu.edu>
#  Modified by: Amir H. Amini <amiramini@tamu.edu>
#  Last update: 02/03/2026
#
#  Description:
#      Shared server script for cavOTF.py dynamics.
# =============================================================================

from __future__ import annotations

import argparse
import json
import os
import socket
import socketserver
import sys
import threading
import time
from operator import attrgetter
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from numpy.random import normal as gran
from scipy.fft import fft, ifft

from cavotf.resources import default_template_dir

sys.path.append(str(default_template_dir()))

from funcLM import param 

try:
    from cavotf.config import OutputConfig, load_config
    from cavotf.dynamics import apply_physics_overrides, make_param
except Exception: 
    load_config = None
    apply_physics_overrides = None
    make_param = None
    OutputConfig = None

lock = threading.Lock()
OUTPUT_CONFIG = None


def _default_output_config():
    if OutputConfig:
        return OutputConfig()
    return SimpleNamespace(
        write_logfile=True,
        write_results=True,
        record_k_space=True,
        print_k_space=False,
    )


def jtok(qj, pj, ω, ωk):
    an = np.sqrt(ω / 2) * (qj + 1j * pj / ω)
    ak = fft(an, norm="ortho")
    akd = np.conj(ak)
    qk = (ak + akd) / np.sqrt(2 * ωk)
    pk = -1j * (ak - akd) * np.sqrt(ωk / 2)
    return qk.real, pk.real


def ktoj(qk, pk, ω, ωk):
    ak = np.sqrt(ωk / 2) * (qk + 1j * pk / ωk)
    aj = ifft(ak, norm="ortho")
    ajd = np.conj(aj)
    qj = (aj + ajd) / np.sqrt(2 * ω)
    pj = -1j * (aj - ajd) * np.sqrt(ω / 2)
    return qj.real, pj.real


def vvlKC(q, p, param_obj, i, output_config):  # only for 1 cavity
    dt, ω0, ωk, λ = attrgetter("dt", "ω0", "ωk", "λ")(param_obj)
    kappa = getattr(param_obj, "kappa", 0.0)
    ndof = len(q)
    β = param_obj.β
    dt2 = dt / 2
    
    σ = (2.0 * kappa/(β * param_obj.m)) ** 0.5
    ξ = gran(0, 1, ndof)
    θ = gran(0, 1, ndof)
    c = 0.28867513459

    qk, pk = jtok(q[:], p[:], ω0, ωk)

    if output_config.record_k_space:
        with open("qkpk.dat", "a") as f:
            # f.write("\t".join(map(str, qk)) + "\t" + "\t".join(map(str, pk)) + "\n")
            f.write(str(i) + "\t" + "\t".join(map(str, qk)) + "\t" + "\t".join(map(str, pk)) + "\n")
        if output_config.print_k_space:
            print(f"Step {i}: qk={qk}, pk={pk}")
    if i % 10 == 0:
        with open("time.dat", "a") as f2:
            f2.write(f"Step {i} ,time= {time.time():.6f}\n")
            
    qk1 = qk * np.cos(ωk * dt2) + pk * np.sin(ωk * dt2) / ωk
    pk1 = pk * np.cos(ωk * dt2) - ωk * qk * np.sin(ωk * dt2)
    qk, pk = qk1 * 1.0, pk1 * 1.0
    q, p = ktoj(qk, pk, ω0, ωk)

    A = (0.5 * dt**2) * (0.0 - kappa * p) + (σ * dt ** (3.0 / 2.0)) * (0.5 * ξ + c * θ)
    q += A
    p += (0.0 - dt * kappa * p + σ * (dt**0.5) * ξ - A * kappa)

    qk, pk = jtok(q, p, ω0, ωk)
    
    
    qk1 = qk * np.cos(ωk * dt2) + pk * np.sin(ωk * dt2) / ωk
    pk1 = pk * np.cos(ωk * dt2) - ωk * qk * np.sin(ωk * dt2)
    qk, pk = qk1 * 1.0, pk1 * 1.0
    
    q[:], p[:] = ktoj(qk, pk, ω0, ωk)
            
    # half step halmonic time propagation         
    # qk1 = qk * np.cos(ωk * dt2) + pk * np.sin(ωk * dt2) / ωk
    # pk1 = pk * np.cos(ωk * dt2) - ωk * qk * np.sin(ωk * dt2)
    
    
    # opposite = (-np.arange(pk1.size)) % pk1.size
    # p_fourier = (pk1 + pk1[opposite] - 1j * ωk * (qk1 - qk1[opposite])) / 2
    
    # noise = fft(ξ, norm="ortho")
    # noise_scale = np.sqrt(-np.expm1(-2 * kappa * dt) / param_obj.β)
    # delta_p = np.expm1(-(kappa * dt)) * p_fourier + noise_scale * noise
    
    # qk_bath = qk1 - delta_p.imag / ωk
    # pk_bath = pk1 + delta_p.real
    
    # qk1 = qk_bath * np.cos(ωk * dt2) + pk_bath * np.sin(ωk * dt2) / ωk
    # pk1 = pk_bath * np.cos(ωk * dt2) - ωk * qk_bath * np.sin(ωk * dt2)
    # qk, pk = qk1 * 1.0, pk1 * 1.0
    
    # q[:], p[:] = ktoj(qk, pk, ω0, ωk)

    # qk1 = qk * np.cos(ωk * dt2) + pk * np.sin(ωk * dt2) / ωk
    # pk1 = pk * np.cos(ωk * dt2) - ωk * qk * np.sin(ωk * dt2)
    # qk, pk = qk1 * 1.0, pk1 * 1.0

    # q[:], p[:] = ktoj(qk, pk, ω0, ωk)

    return q, p


# ------------ SERVER CODE -------------------
def server(q, p, param_obj, i, output_config):
    q, p = vvlKC(q, p, param_obj, i, output_config)
    return q, p


def logfile(msg):
    if OUTPUT_CONFIG and OUTPUT_CONFIG.write_logfile:
        with open("logfile.txt", "a") as f:
            f.write(f"{msg}\n")


def recv_json(sock, chunk=65536):
    buf = bytearray()

    while True:
        part = sock.recv(chunk)
        if not part:
            raise ConnectionError("client closed before full message")

        buf += part

        if b"\n" in buf:
            line, _ = buf.split(b"\n", 1)
            return json.loads(line.decode("utf-8"))
            

class MyServer(socketserver.ThreadingTCPServer):
    allow_reuse_address = True
    request_queue_size = 2048
    daemon_threads = True
    
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.condition = threading.Condition(lock)
        self.batch_result = None

    

def resultsfile(msg):
    if OUTPUT_CONFIG and OUTPUT_CONFIG.write_results:
        with open("results.txt", "a") as f:
            f.write(f"{msg}\n")


def recv_all(sock, chunk=65536):
    buf = bytearray()
    while True:
        part = sock.recv(chunk)
        if not part:  # client did shutdown(SHUT_WR)
            break
        buf += part
    return bytes(buf)

class Handler(socketserver.BaseRequestHandler):
    def batch_reply(self, data):
        srv = self.server

        # Read the box IDs and their q/p values.
        raw_indices = np.asarray(data["indices"])
        if raw_indices.ndim != 1 or raw_indices.dtype.kind not in "iu":
            raise ValueError("Batch box indices must be integers")

        indices = raw_indices.astype(np.intp)
        q = np.asarray(data["q"], dtype=float)
        p = np.asarray(data["p"], dtype=float)

        # Check IDs, array sizes, and numerical values.
        if (len(indices) == 0
            or len(set(indices)) != len(indices)
            or np.any(indices < 0)
            or np.any(indices >= srv.N)
            or q.shape != indices.shape
            or p.shape != indices.shape
            or not np.all(np.isfinite(q))
            or not np.all(np.isfinite(p))):
            raise ValueError("Invalid batch indices or cavity coordinates")

        step = data["step"]
        if not isinstance(step, int) or isinstance(step, bool):
            raise ValueError("Batch step must be an integer")

        stop = False

        with srv.condition:
            if data.get("killed"):
                # These boxes have finished their simulation.
                if step != srv.step:
                    raise ValueError("Completion must refer to the completed server step")

                for idx in indices:
                    srv.killed[idx] = True

                stop = all(srv.killed)

            elif step == srv.step + 1:
                # Reject repeated submissions containing different values.
                submitted = ~np.asarray(srv.update, dtype=bool)[indices]

                if (np.any(srv.qs[indices[submitted]] != q[submitted]) or np.any(srv.ps[indices[submitted]] != p[submitted])):
                    raise ValueError("Conflicting repeat submission for a box")

                # Store each box's values using its global box ID.
                for idx, qi, pi in zip(indices, q, p):
                    if srv.update[idx]:
                        srv.qs[idx] = qi
                        srv.ps[idx] = pi
                        srv.stepdata[idx] = step
                        srv.update[idx] = False

                # Update the cavity once all boxes reach this step.
                if np.all(srv.stepdata == step):
                    srv.qs[:], srv.ps[:] = server(srv.qs[:], srv.ps[:], param_obj, srv.step, srv.output_config,)
                    srv.step = step

                    # Save completed results before new submissions arrive.
                    srv.batch_result = (step,srv.qs.copy(),srv.ps.copy(),)

                    srv.update = [True for _ in range(srv.N)]

                    resultsfile(f"{step} {' '.join(srv.qs.astype(str))}")
                    logfile(f"Step {step} | {time.time() - srv.t0:.2f} s")
                    srv.t0 = time.time()

                    srv.condition.notify_all()

                # Release the lock while waiting for the other workers.
                srv.condition.wait_for(lambda: srv.step >= step)

            elif step != srv.step:
                raise ValueError(f"Expected batch step {srv.step + 1}, received {step}")

            if srv.batch_result is None or srv.batch_result[0] != step:
                raise ValueError("No completed batch result for this step")

            _, result_q, result_p = srv.batch_result

            # Return results in the same order as the submitted box IDs.
            reply = {
                "ok": True,
                "N": srv.N,
                "step": step,
                "indices": indices.tolist(),
                "q": result_q[indices].tolist(),
                "p": result_p[indices].tolist(),
            }

            return reply, stop
            
    def handle(self):
        try:
            # raw = recv_all(self.request)          
            # data = json.loads(raw.decode("utf-8"))
            data = recv_json(self.request)
        except Exception as e:
            try:
                self.request.sendall(json.dumps({"ok": False, "error": repr(e)}).encode("utf-8"))
            except Exception:
                pass
            return

        try:
            # Handle a message containing several boxes.
            if "indices" in data:
                reply, stop = self.batch_reply(data)
                self.request.sendall(json.dumps(reply).encode("utf-8"))
                if stop:
                    self.server.shutdown()

                return

            # Continue with the existing single-box handling.
            srv = self.server
            stop = False

            with lock:
                idx = int(data["idx"])
                step = int(data["step"])
                srv.stepdata[idx] = step
                
                if data.get("killed"):
                    srv.killed[idx] = True
                    stop = all(srv.killed)

                if srv.loglevel >= 2:
                    pass
                    # print(srv.stepdata, "pings from:", idx, "| Server step:", srv.step)

                if srv.stepdata[idx] > srv.step and srv.update[idx]:
                    srv.qs[idx] = data["q"]
                    srv.ps[idx] = data["p"]
                    srv.update[idx] = False

                if all(srv.stepdata == srv.stepdata[idx]) and srv.stepdata[idx] > srv.step:
                    srv.qs[:], srv.ps[:] = server(srv.qs[:], srv.ps[:], param_obj, srv.step, srv.output_config)
                    resultsfile(f"{srv.step + 1} {' '.join(srv.qs.astype(str))}")

                    srv.step += 1
                    if srv.loglevel >= 1:
                        logfile(f"Step {srv.step} | {time.time() - srv.t0:.2f} s")
                        srv.t0 = time.time()
                        logfile("---------------------")
                    srv.update = [True for _ in range(srv.N)]

                reply = {
                    "ok": True,
                    "N": srv.N,
                    "ids": list(srv.ids),
                    "step": srv.step,
                    "q": srv.qs[idx],
                    "p": srv.ps[idx],
                }

            # send outside lock (optional, reduces time holding lock)
            self.request.sendall(json.dumps(reply).encode("utf-8"))
            if stop:
                srv.shutdown()

        except Exception as e:
            try:
                self.request.sendall(json.dumps({"ok": False, "error": repr(e)}).encode("utf-8"))
            except Exception:
                pass
            return


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("N", type=int, help="Total number of physical boxes")
    parser.add_argument("--config", type=str, default=None, help="Path to cavotf input.txt")
    parser.add_argument("--local", action="store_true", help="Bind to loopback on an OS-assigned port")
    args = parser.parse_args()
    if args.local and (args.N != 1 or not args.config or load_config is None):
        parser.error("--local requires one box and a readable --config")

    param_obj = param()
    OUTPUT_CONFIG = _default_output_config()
    config_path = Path(args.config) if args.config else None
    if config_path and load_config and apply_physics_overrides:
        try:
            cfg = load_config(config_path)
            if args.local and cfg.physics.nk != 1:
                raise ValueError("The local cavity server requires [physics] nk = 1")
            if make_param is not None:
                param_obj = make_param(param, cfg.physics)
            else:
                param_obj = param()
            OUTPUT_CONFIG = cfg.outputs
            apply_physics_overrides(param_obj, cfg.physics)
            param_obj.kappa = cfg.physics.kappa
        except Exception as exc:  # noqa: BLE001
            if args.local:
                raise
            print(f"Warning: failed to apply config overrides: {exc}")
    else:
        param_obj.nk = args.N

    if args.local:
        hostname = "127.0.0.1"
        srv = MyServer((hostname, 0), Handler)
        port = srv.server_address[1]
        print(f" Server listening on {hostname}:{port}")
    else:
        hostname = socket.gethostname()
        port = 16012 + np.random.randint(100)
        print(f" Server starting on {hostname}:{port}")
        srv = MyServer(("", port), Handler)

    srv.N = int(args.N)
    srv.ids = range(srv.N)
    srv.output_config = OUTPUT_CONFIG
    srv.update = [True for _ in range(srv.N)]
    srv.qs = np.zeros(param_obj.nk)
    srv.ps = np.zeros(param_obj.nk)
    # srv.step = -1
    
    if os.path.exists("run-0/midpoint.dat"):
        with open("run-0/midpoint.dat") as f:
            saved_step = int(f.readline().split()[0])
        srv.step = saved_step - 1
    else:
        srv.step = -1
    
    srv.stepdata = np.zeros(srv.N) - 1
    srv.loglevel = 2
    srv.killed = [False for _ in range(srv.N)]
    srv.t0 = time.time()
    
    endpoint = Path("server_hostname.txt.tmp")
    endpoint.write_text(f"{hostname}\n{port}\n")
    endpoint.replace("server_hostname.txt")


    srv.serve_forever()
    srv.server_close()
    sys.exit(0)
