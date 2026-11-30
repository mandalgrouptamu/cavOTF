# =============================================================================
#  Project:     cavOTF.py
#  File:        gpu_calculator.py
#  Author:      Sachith Wickramasinghe <sachithpw@tamu.edu>
#  Last update: 11/13/2026
#
#  Description:
#  Listens on a local socket to receive calculation requests from simulation workers.
#  Returns forces and charges, or dipole derivatives. Run one process for each GPU.
#  This allows multiple workers to share the same loaded model.
# =============================================================================

import argparse
import json
from multiprocessing.connection import Listener
from pathlib import Path
import numpy as np
from cavotf.config import load_config
from dftb import configure_calculator, getForcesCharges, getdµ


def calculate(request):
    """
    run calculations requested by a workers
    """
    operation = request["operation"]
    rj = np.asarray(request["rj"], dtype=float)
    natoms = request["natoms"]
    atm = request["atm"]
    box = request["box"]

    if operation == "forces_charges":
        forces, charges = getForcesCharges(rj, natoms, atm, box)
        return {"forces": forces.tolist(), "charges": charges.tolist()}

    if operation == "dipole_derivative":
        gradient = getdµ(natoms, rj, request["mu"], atm, box, dr=request["dr"], method=request["method"],)
        return {"gradient": gradient.tolist()}
        
    raise ValueError(f"Unknown calculation operation: {operation}")
    
    
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--gpu-socket", required=True)
    args = parser.parse_args()

    # use the calculator and device settings from input.txt
    cfg = load_config(args.config)
    configure_calculator(
        cfg.calculator.engine,
        dftb_options=cfg.dftb.parameters,
        orbmol_options={**vars(cfg.orbmol), "device": "cuda"},
        aimnet2_options=vars(cfg.aimnet2), )

    # keep the calculator process running between requests
    with Listener(args.gpu_socket, family="AF_UNIX", backlog=128) as listener:
        print(f"Calculator listening on {args.gpu_socket}", flush=True)

        while True:
            with listener.accept() as connection:
                try:
                    data = connection.recv_bytes()
                    try:
                        reply = calculate(json.loads(data))
                    except Exception as error:
                        reply = {"error": str(error)}

                    connection.send_bytes(json.dumps(reply).encode("utf-8"))
                except (EOFError, OSError):
                    # worker disconnected wait for the next request
                    continue


if __name__ == "__main__":
    main()

