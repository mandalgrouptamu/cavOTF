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

