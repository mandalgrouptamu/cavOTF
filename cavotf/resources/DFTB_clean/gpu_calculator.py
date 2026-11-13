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

