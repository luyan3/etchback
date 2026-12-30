"""Optional local test of how nominal interface positions select a neighbor."""
import sys
from pathlib import Path

import numpy as np
import tidy3d as td

from check_mask import make_sim, TOL

mask = np.loadtxt(Path(sys.argv[1] if len(sys.argv) > 1 else "data") / "mask.csv", delimiter=",")
for refine in (1, 2):
    sim = make_sim(mask, refine, "nearest")

    def eps(key):
        v = sim.epsilon_on_grid(sim.grid, coord_key=key, freq=td.C_0/1.55)
        return v.transpose("y", "x", "z").values[:, :, 0].real

    center = eps("centers")
    for key, axis in (("Ex", 0), ("Ey", 1)):
        # No wraparound: discard the outermost face.
        lower = np.take(center, range(center.shape[axis] - 1), axis=axis)
        upper = np.take(center, range(1, center.shape[axis]), axis=axis)
        face = np.take(eps(key), range(1, center.shape[axis]), axis=axis)
        edge = abs(lower - upper) > TOL
        a = np.count_nonzero(edge & (abs(face - lower) < TOL))
        b = np.count_nonzero(edge & (abs(face - upper) < TOL))
        assert a + b == edge.sum()
        print(f"{32 // refine} nm {key} internal contrast faces={a+b}, lower={a}, upper={b}")
