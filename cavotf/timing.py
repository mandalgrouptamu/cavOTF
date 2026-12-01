"""Simulation duration conversion; input times are in femtoseconds."""

import math
from decimal import Decimal

ATOMIC_TIME_PER_FS = 41.3413733365614
DEFAULT_TIMESTEP_FS = 0.3


def steps_for_duration(totaltime: float, dt_fs: float = DEFAULT_TIMESTEP_FS) -> int:
    if not math.isfinite(totaltime) or totaltime <= 0:
        raise ValueError("[physics] totaltime must be finite and positive (fs)")
    if not math.isfinite(dt_fs) or dt_fs <= 0:
        raise ValueError("The simulation timestep must be finite and positive (fs)")
    # Decimal avoids losing a step for exact multiples such as 0.9 / 0.3.
    steps = int(Decimal(str(totaltime)) / Decimal(str(dt_fs)))
    if steps < 1:
        raise ValueError("[physics] totaltime must cover at least one timestep")
    return steps
