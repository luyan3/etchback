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
        return v.transpose("y", "x", "z").isel(z=0).real

    center = eps("centers").values
    for key, axis in (("Ex", 0), ("Ey", 1)):
        # No wraparound: discard the outermost face.
        lower = np.take(center, range(center.shape[axis] - 1), axis=axis)
        upper = np.take(center, range(1, center.shape[axis]), axis=axis)
        component = eps(key)
        face = np.take(component.values, range(1, center.shape[axis]), axis=axis)
        edge = abs(lower - upper) > TOL
        a = np.count_nonzero(edge & (abs(face - lower) < TOL))
        b = np.count_nonzero(edge & (abs(face - upper) < TOL))
        assert a + b == edge.sum()
        print(f"{32 // refine} nm {key} internal contrast faces={a+b}, lower={a}, upper={b}")

        if refine == 1 and key == "Ex":
            # Compare the actual query coordinates with the original input samples.
            # On this grid each internal Ex face is nominally a y midpoint.
            y = sim.medium.permittivity.y.values
            mid = (y[:-1] + y[1:]) / 2
            dy = component.y.values[1:len(y)] - mid
            offsets = np.broadcast_to(dy[:, None], edge.shape)[edge]
            chose_upper = abs(face[edge] - upper[edge]) < TOL
            above = offsets > 0
            print(
                f"  Ex y offsets from midpoint: min={offsets.min():.3e} µm, "
                f"max={offsets.max():.3e} µm, above={above.sum()}, "
                f"at={np.count_nonzero(offsets == 0)}, below={np.count_nonzero(offsets < 0)}"
            )
            print(f"  Faces where 'above' differs from 'chose upper': {(above != chose_upper).sum()}")
