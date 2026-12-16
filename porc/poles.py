# PORC: Python Open Room Correction
# Copyright (c) 2012-2026 Mason A. Green
# SPDX-License-Identifier: BSD-3-Clause
"""Fixed pole placement for the parallel filter."""

import numpy as np


def default_frequencies():
    """Pole frequencies in Hz: dense in the bass, where rooms misbehave most."""
    bass = np.geomspace(20.0, 200.0, 14)
    rest = np.geomspace(250.0, 20000.0, 13)
    return np.concatenate([bass, rest])


def poles_from_frequencies(freqs, fs, q=None):
    """One pole per frequency, in the upper half of the z-plane.

    Each pole sits at its frequency's angle. Its radius sets the bandwidth:
    by default the bandwidth spans halfway to each neighbour, so adjacent
    resonances cross near their -3 dB points (Bank, AES 128th Convention,
    2010). Given a quality factor q, the bandwidth is freq / q instead.
    """
    theta = 2.0 * np.pi * np.sort(np.asarray(freqs, dtype=float)) / fs
    if theta.size < 2 and q is None:
        raise ValueError("need at least two frequencies to derive bandwidths")
    if q is None:
        bandwidth = np.gradient(theta)
    else:
        bandwidth = theta / np.broadcast_to(np.asarray(q, dtype=float), theta.shape)
    radius = np.exp(-bandwidth / 2.0)
    return radius * np.exp(1j * theta)
