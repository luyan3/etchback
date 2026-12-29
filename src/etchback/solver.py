"""Scalar 2D frequency-domain solver, using exp(-i omega t) and micrometres."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import diags
from scipy.sparse.linalg import splu

N_CORE, N_CLAD = 2.80, 1.44
CONTRAST = N_CORE**2 - N_CLAD**2


def _stretch(cells, pml, faces=False):
    """Complex coordinate stretch at centres or faces of a cell-centred mesh."""
    x = np.arange(cells + int(faces)) + (0 if faces else 0.5)
    depth = np.maximum(0, 1 - np.minimum(x, cells - x) / pml)
    return 1 + 3.8j * depth**3


def _laplacian(nx, ny, pml):
    sx, sy = _stretch(nx, pml), _stretch(ny, pml)
    # Multiply the Helmholtz equation by h² sx sy before discretizing.
    # Use homogeneous Dirichlet ghost points beyond the absorbing layer.
    cx = sy[:, None] / _stretch(nx, pml, True)[None, :]
    cy = sx[None, :] / _stretch(ny, pml, True)[:, None]
    diagonal = -(cx[:, :-1] + cx[:, 1:] + cy[:-1] + cy[1:])
    horizontal = np.pad(cx[:, 1:-1], ((0, 0), (0, 1))).ravel()[:-1]
    vertical = cy[1:-1].ravel()
    lap = diags(
        [vertical, horizontal, diagonal.ravel(), horizontal, vertical],
        [-nx, -1, 0, 1, nx],
        format="csc",
    )
    return lap, sy[:, None] * sx[None, :]


@dataclass(frozen=True)
class Mode:
    phi: np.ndarray
    q: float

    @property
    def flux(self):
        return np.sin(self.q)


def _mode(rail, kh):
    """Dominant discrete slab mode on a closed transverse section."""
    diagonal = kh**2 * (N_CLAD**2 + CONTRAST * rail) - 2
    last = len(rail) - 1
    values, modes = eigh_tridiagonal(diagonal, np.ones(last), select="i", select_range=(last, last))
    if not (kh**2 * N_CLAD**2 < values[0] < 4):
        raise ValueError("no propagating guided mode on this grid")
    # The symmetric splitter's highest mode is even. Fix phase and roundoff.
    phi = modes[:, 0] + modes[::-1, 0]
    phi *= np.sign(phi.sum()) / np.linalg.norm(phi)
    return Mode(phi, float(2 * np.arcsin(np.sqrt(values[0]) / 2)))


@dataclass
class Solution:
    """Complex field and signed pixel derivative of T inside the design region."""

    field: np.ndarray
    transmission: float
    reflection: float
    incident: float
    gradient: np.ndarray | None


class Splitter:
    """Fixed input and output waveguides surrounding a bounded design window.

    Increase refine to subdivide *every* cell at fixed physical dimensions.
    For straight-reference calibration set straight=True and use straight_guide().
    """

    def __init__(self, wavelength_um=1.55, *, refine=1, absorber=18, straight=False):
        if type(refine) is not int or refine < 1:
            raise ValueError("refine must be a positive integer")
        if type(absorber) is not int or absorber < 4:
            raise ValueError("absorber must contain at least four coarse cells")
        if not np.isfinite(wavelength_um) or wavelength_um <= 0:
            raise ValueError("wavelength_um must be finite and positive")
        self.wavelength_um = float(wavelength_um)
        self.h = 0.032 / refine
        self.refine = refine
        self.pml = p = absorber * refine
        self.shape = (63 * refine, 32 * refine)
        height, width = self.shape
        self.x0, self.y0 = p + 48 * refine, p + 20 * refine
        self.x1, self.y1 = self.x0 + width, self.y0 + height
        self.nx, self.ny = width + 2 * self.x0, height + 2 * self.y0
        self.window = np.s_[self.y0 : self.y1, self.x0 : self.x1]
        y = np.abs(np.arange(self.ny) + 0.5 - self.ny / 2) / refine
        self.left = (y < 4.5).astype(float)
        self.right = self.left if straight else (np.abs(y - 18) < 4.5).astype(float)
        self.fixed = np.zeros((self.ny, self.nx))
        self.fixed[:, : self.x0] = self.left[:, None]
        self.fixed[:, self.x1 :] = self.right[:, None]
        self.source_x = p + 5 * refine
        self.probe_l = p + 18 * refine
        self.probe_r = self.nx - 1 - self.probe_l
        kh = 2 * np.pi * self.h / wavelength_um
        self.in_mode = _mode(self.left, kh)
        self.out_mode = _mode(self.right, kh)
        self.lap, stretch = _laplacian(self.nx, self.ny, p)
        self.mass = kh**2 * stretch
        self.base = self.lap.diagonal().reshape(self.fixed.shape) + self.mass * (
            N_CLAD**2 + CONTRAST * self.fixed
        )

    def straight_guide(self):
        return np.repeat(self.left[self.y0 : self.y1, None], self.shape[1], axis=1)

    def _source(self, mode, sign):
        """Two-sheet commutator source at the total-field boundary."""
        x = self.source_x if sign == 1 else self.nx - 1 - self.source_x
        b = np.zeros_like(self.mass)
        b[:, x - sign] = _stretch(self.ny, self.pml) * mode.phi
        b[:, x] = -np.exp(-1j * mode.q) * b[:, x - sign]
        return b.ravel()

    def _probe(self, mode, x, sign):
        """Row p giving the complex travelling amplitude a = p @ E."""
        p = np.zeros_like(self.mass)
        p[:, x] = mode.phi / 2
        p[:, x + sign] = mode.phi / (4j * mode.flux)
        p[:, x - sign] = -p[:, x + sign]
        return p.ravel()

    def factor(self, density):
        """Factor the operator with the specified physical density in the window."""
        density = np.asarray(density, dtype=float)
        if density.shape != self.shape or not np.all((0 <= density) & (density <= 1)):
            raise ValueError(f"density must have shape {self.shape} and values in [0, 1]")
        diagonal = self.base.copy()
        derivative = self.mass[self.window] * CONTRAST
        diagonal[self.window] += density * derivative
        a = self.lap.copy()
        a.setdiag(diagonal.ravel())
        return splu(a, permc_spec="MMD_AT_PLUS_A")

    def solve(self, density, *, adjoint=True, reverse=False):
        """Solve the complex linear system, optionally reusing LU for Aᴴ."""
        lu = self.factor(density)
        incoming, outgoing = self.in_mode, self.out_mode
        x_in, x_out, sign = self.probe_l, self.probe_r, 1
        if reverse:
            incoming, outgoing = outgoing, incoming
            x_in, x_out, sign = x_out, x_in, -1
        field = lu.solve(self._source(incoming, sign))
        p = self._probe(outgoing, x_out, sign)
        amplitude = p @ field
        ratio = outgoing.flux / incoming.flux
        reflected = self._probe(incoming, x_in, -sign) @ field
        incident = self._probe(incoming, x_in, sign) @ field
        field = field.reshape(self.fixed.shape)
        grad = None
        if adjoint:
            derivative = self.mass[self.window] * CONTRAST
            # T = ratio |p E|². Aᴴ z = ratio * pᴴ (p E), dT = -2 Re(zᴴ dA E).
            z = lu.solve(ratio * amplitude * p.conj(), trans="H").reshape(field.shape)
            grad = -2 * np.real(np.conj(z[self.window]) * derivative * field[self.window])
        return Solution(
            field,
            float(ratio * abs(amplitude) ** 2),
            float(abs(reflected) ** 2),
            float(abs(incident) ** 2),
            grad,
        )
