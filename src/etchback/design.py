"""Differentiable material mapping and continuation of the density projection."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.ndimage import convolve
from scipy.optimize import minimize

from .solver import Solution, Splitter


def seed_mask():
    """Binary Y with a linear lateral ramp of each output centreline."""
    y, x = np.indices((63, 32))
    return (np.abs(np.abs(y - 31) - np.rint(18 * x / 31)) <= 4).astype(float)


class MaterialMap:
    """Mirror, convolve with a cone and apply a smooth Heaviside projection."""

    def __init__(self, solver, radius_um=0.120):
        if solver.refine != 1:
            raise ValueError(
                "optimize on the coarse mesh and subdivide the binary mask to validate"
            )
        if not np.isfinite(radius_um) or not 0 < radius_um < 0.5:
            raise ValueError("filter radius must be between 0 and 0.5 µm")
        self.shape = ((solver.shape[0] + 1) // 2, solver.shape[1])
        radius = radius_um / solver.h
        x = np.arange(-int(radius), int(radius) + 1)
        weights = np.maximum(0, radius - np.hypot(x, x[:, None]))
        self.kernel = weights / weights.sum()
        # Fixed leads also contribute to the blur across both port interfaces.
        self.background = convolve(solver.fixed, self.kernel, mode="constant")[solver.window]

    def filtered(self, variables):
        v = np.asarray(variables).reshape(self.shape)
        if not np.all((0 <= v) & (v <= 1)):
            raise ValueError("design variables must lie in [0, 1]")
        full = np.vstack([v, v[-2::-1]])
        return np.clip(convolve(full, self.kernel, mode="constant") + self.background, 0, 1)

    def project(self, variables, beta, threshold=0.5):
        """Return physical density and a pullback from pixel to variable gradients."""
        if not (np.isfinite(beta) and beta > 0 and 0 < threshold < 1):
            raise ValueError("beta must be positive and threshold in (0, 1)")
        blurred = self.filtered(variables)
        low = np.tanh(beta * threshold)
        scale = low + np.tanh(beta * (1 - threshold))
        mid = np.tanh(beta * (blurred - threshold))
        density = (low + mid) / scale
        jac = beta * (1 - mid**2) / scale

        def pullback(gradient):
            full = convolve(gradient * jac, self.kernel, mode="constant")
            half = full[: self.shape[0]].copy()
            # Every row except the centre occurs twice in the mirrored layout.
            half[:-1] += full[: self.shape[0] - 1 : -1]
            return half.ravel()

        return density, pullback


@dataclass
class Frame:
    stage: str
    beta: float | None
    density: np.ndarray
    solution: Solution


SCHEDULE = ((1, 14), (3, 12), (6, 12), (12, 12), (24, 12), (48, 12))


def optimize(solver: Splitter, *, schedule=SCHEDULE, penalty=0.01, callback=None):
    """Run projected L-BFGS-B and retain accepted steps, including stage changes."""
    material = MaterialMap(solver)
    start = seed_mask()
    variables = start[: material.shape[0]].ravel()
    frames = []

    def record(frame):
        frames.append(frame)
        if callback:
            callback(len(frames) - 1, frame)

    def stage(initial, beta, iterations):
        current = None
        point = None

        def objective(v):
            nonlocal current, point
            first = current is None
            point = v.copy()
            density, pullback = material.project(v, beta)
            solution = solver.solve(density)
            current = Frame("projected", beta, density, solution)
            if first:
                record(current)
            gray = 4 * np.mean(density * (1 - density))
            gray_grad = 4 * (1 - 2 * density) / density.size
            loss = penalty * gray - solution.transmission
            return loss, pullback(penalty * gray_grad - solution.gradient)

        def accepted(v):
            # Line searches can evaluate rejected trial points before a callback.
            if not np.array_equal(v, point):
                objective(v)
            record(current)

        result = minimize(
            objective,
            initial,
            method="L-BFGS-B",
            jac=True,
            bounds=[(0, 1)] * initial.size,
            callback=accepted,
            options={"maxiter": iterations, "gtol": 1e-9, "ftol": 1e-12},
        )
        if result.status not in (0, 1):
            raise RuntimeError(f"L-BFGS-B failed at beta={beta}: {result.message}")
        return result.x

    record(Frame("seed", None, start, solver.solve(start)))
    for beta, iterations in schedule:
        variables = stage(variables, beta, iterations)
    filtered = material.filtered(variables)
    mask = (filtered >= 0.5).astype(float)
    record(Frame("binary", None, mask, solver.solve(mask)))
    return frames, filtered
