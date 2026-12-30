"""Compare two choices of exterior weights for Meep's nonperiodic conic filter."""

from pathlib import Path

import autograd.numpy as npa
import numpy as np
from autograd import grad

PITCH = 0.032  # micrometres
RADIUS = 0.120
PAD = int(np.ceil(RADIUS / PITCH))
Y = np.abs(np.arange(63) - 31)
SEED = (np.abs(Y - np.rint(18 * np.arange(32)[:, None] / 31)) <= 4).astype(float)

# The exterior is independent of the free weights, even when they initially match.
LEADS = np.zeros(tuple(n + 2 * PAD for n in SEED.shape))
LEADS[:PAD, PAD:-PAD] = Y <= 4
LEADS[-PAD:, PAD:-PAD] = np.abs(Y - 18) <= 4


def project(mpa, weights, fixed):
    x = npa.pad(weights, PAD, mode="constant") + LEADS if fixed else weights
    # Meep counts both endpoints. Use the span between sample centres.
    lx, ly = ((n - 1) * PITCH for n in x.shape)
    blurred = mpa.conic_filter(x, RADIUS, lx, ly, 1 / PITCH)
    if fixed:
        blurred = blurred[PAD:-PAD, PAD:-PAD]
    return mpa.tanh_projection(blurred, beta=12, eta=0.5)


def seed_gradient(mpa, fixed):
    def objective(x):
        return npa.sum(project(mpa, x, fixed))

    gradient = grad(objective)(SEED)
    # The probed weight starts at one. Stay inside [0, 1] with a backward stencil.
    step = 1e-4
    delta = np.zeros_like(SEED)
    delta[0, 27] = step
    fd = (
        3 * objective(SEED) - 4 * objective(SEED - delta) + objective(SEED - 2 * delta)
    ) / (2 * step)
    np.testing.assert_allclose(gradient[0, 27], fd, atol=1e-7, rtol=0)
    label = "fixed leads" if fixed else "edge copies"
    print(f"{label}: Autograd {gradient[0, 27]:.8f}, finite difference {fd:.8f}")
    return gradient


def check(mpa):
    def both(x):
        return project(mpa, x, False), project(mpa, x, True)

    a, b = both(SEED)
    np.testing.assert_allclose(a, b, atol=1e-12, rtol=0)
    print(f"Seed: max projected difference {np.max(np.abs(a - b)):.2e}")
    ga, gb = seed_gradient(mpa, False), seed_gradient(mpa, True)
    inner = np.s_[1:-1, 1:-1]
    np.testing.assert_allclose(ga[inner], gb[inner], atol=1e-12, rtol=0)
    np.testing.assert_allclose([ga[0, 27], gb[0, 27]], [1.11703028, 0.51458398], atol=1e-8, rtol=0)

    path = Path(__file__).resolve().parents[2] / "data" / "mask.csv"
    mask = np.loadtxt(path, delimiter=",").T  # CSV rows are y, Meep's first axis is x.
    a, b = both(mask)
    changed = np.abs(a - b) > 1e-12
    flips = (a >= 0.5) != (b >= 0.5)
    np.testing.assert_array_equal(np.where(changed.any(axis=1))[0], [0, 1, 2, 29, 30, 31])
    np.testing.assert_array_equal([changed.sum(), flips.sum()], [191, 12])
    print(f"Re-filtered mask: {changed.sum()} projected samples differ, {flips.sum()} flip at 0.5")


if __name__ == "__main__":
    import meep.adjoint as mpa

    check(mpa)
