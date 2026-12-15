# SPDX-License-Identifier: AGPL-3.0-only
"""Finite operators used in the METU 400 poster, in left-to-right tensor order."""

import numpy as np

RADII = np.arange(1, 40) / 10
MASS = 5.0


def scale(r, mass=MASS):
    """The project's scalar prescription, with G = 1."""
    r = np.asarray(r, dtype=float)
    if np.any(~np.isfinite(r)) or np.any(r <= 0):
        raise ValueError("Radius must be finite and positive.")
    return 0.5 * (1 + mass / (2 * r)) ** 0.25


def oscillator():
    """Truncate the ladder operators *before* squaring, as in the notebook."""
    a = np.diag(np.sqrt(np.arange(1, 16)), 1)
    q = (a + a.T) / np.sqrt(2)
    p = (a - a.T) / (1j * np.sqrt(2))
    h = (p @ p + q @ q) / 2
    return h, np.kron(h, np.eye(16)) + np.kron(np.eye(16), h)


def kinetic():
    """The notebook's HmtrxP. Each P² occupies two adjacent qubits."""
    j = np.arange(4)
    q = np.sqrt(np.pi / 8) * np.diag(j - 2)
    fourier = np.exp(2j * np.pi * np.outer(j, j) / 4) / 2
    p = fourier.conj().T @ q @ fourier
    p2 = p @ p
    return (np.kron(p2, np.eye(4))
            + np.kron(np.kron(np.eye(2), p2), np.eye(2))
            + np.kron(np.eye(4), p2)) / 2


def sweep(base, radii=RADII):
    """Contrast the poster model with the archived VQE operator's exact minimum."""
    factors = scale(radii)
    # Rebuild at every r. The only cumulative product is the historical diagnostic.
    reference = np.linalg.eigvalsh(factors[:, None, None] * base)[:, 0]
    legacy = np.linalg.eigvalsh(2 * base)[0] * np.cumprod(factors)
    return reference, legacy
