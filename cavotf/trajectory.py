"""Trajectory output using charges already evaluated by the MD calculator."""

import numpy as np
from ase.io import write


def write_charge_frame(path, atoms, charges, *, step, time_fs):
    """Append an unwrapped extended-XYZ frame; charges are in elementary charges."""
    charges = np.asarray(charges, dtype=float)
    if charges.shape != (len(atoms),) or not np.isfinite(charges).all():
        raise ValueError("Trajectory charges must be one finite value per atom")

    frame = atoms.copy()
    frame.set_array("charges", charges)
    frame.info.update(step=int(step), time_fs=float(time_fs), charge_units="e")
    write(
        path,
        frame,
        format="extxyz",
        columns=["symbols", "positions", "charges"],
        write_results=False,
        append=True,
    )
