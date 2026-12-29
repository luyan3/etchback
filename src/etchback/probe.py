"""Exact finite edits of the binary mask with one factorization."""

from __future__ import annotations

import numpy as np

from .solver import CONTRAST


def mirrored_edits(solver, mask, *, indices=None):
    """Return T after each independent, mirrored pixel flip in the upper half.

    Exploit reflection symmetry to reduce each two-pixel Woodbury correction to
    a single denominator. On the centre row there is only one flipped pixel.
    Only the diagonal and its reflected entries are needed from the inverse.
    """
    mask = np.asarray(mask, dtype=float)
    if not np.array_equal(mask, mask[::-1]) or not np.isin(mask, (0, 1)).all():
        raise ValueError("probe requires a mirror-symmetric binary mask")
    lu = solver.factor(mask)
    p = solver._probe(solver.out_mode, solver.probe_r, 1)
    field = lu.solve(solver._source(solver.in_mode, 1))
    amplitude = p @ field
    ratio = solver.out_mode.flux / solver.in_mode.flux
    response = lu.solve(p, trans="T")  # p @ inv(A), expressed as a column
    numbered = np.arange(field.size).reshape(solver.fixed.shape)[solver.window]
    half = (len(mask) + 1) // 2
    top, bottom = numbered[:half].ravel(), numbered[::-1][:half].ravel()
    change = ((1 - 2 * mask) * solver.mass[solver.window] * CONTRAST)[:half].ravel()
    if indices is not None:
        top, bottom, change = top[indices], bottom[indices], change[indices]
    new_t = np.empty(len(top))
    # Limit working memory. Never construct a dense full-domain inverse.
    for start in range(0, len(top), 12):
        part = slice(start, start + 12)
        j, k = top[part], bottom[part]
        col = np.arange(len(j))
        rhs = np.zeros((field.size, len(j)), dtype=complex, order="F")
        rhs[j, col] = 1
        g = lu.solve(rhs)
        self_interaction = g[j, col] + np.where(j == k, 0, g[k, col])
        to_port = response[j] + np.where(j == k, 0, response[k])
        correction = change[part] * field[j] / (1 + change[part] * self_interaction)
        new_t[part] = ratio * np.abs(amplitude - to_port * correction) ** 2
    return new_t


def linear_edits(mask, gradient):
    """First-order prediction using the local physical density derivative."""
    mask = np.asarray(mask, dtype=float)
    half = (len(mask) + 1) // 2
    derivative = gradient[:half] + gradient[::-1][:half]
    if len(mask) % 2:
        derivative[-1] *= 0.5
    return (derivative * (1 - 2 * mask[:half])).ravel()
