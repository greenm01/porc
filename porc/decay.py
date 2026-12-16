# PORC: Python Open Room Correction
# Copyright (c) 2012-2026 Mason A. Green
# SPDX-License-Identifier: BSD-3-Clause
"""Decay times from impulse responses."""

import numpy as np
import scipy.signal as sig


def decay_curve(x, fs, band):
    """Schroeder decay of x within band (low, high) Hz, in dB re its start.

    The band filter runs backwards in time, so its own ringing falls before
    the sound it filters and doesn't lengthen the decay (Jacobsen & Rindel,
    "Time reversed decay measurements," J. Sound Vib. 117, 1987).
    """
    sos = sig.butter(4, band, "bandpass", fs=fs, output="sos")
    y = sig.sosfilt(sos, np.asarray(x, dtype=float)[::-1])[::-1]
    energy = np.cumsum(y[::-1] ** 2)[::-1]
    return 10.0 * np.log10(np.maximum(energy / energy[0], 1e-30))


def decay_time(x, fs, band, start=-5.0, stop=-25.0):
    """Seconds for a 60 dB decay, from a line fitted between start and stop dB.

    The default range gives T20. Cut x off before its noise floor first:
    steady noise integrates to a slow false decay. Returns NaN when the
    range holds too few samples to fit.
    """
    curve = decay_curve(x, fs, band)
    below_start = np.flatnonzero(curve <= start)
    below_stop = np.flatnonzero(curve <= stop)
    if below_start.size == 0 or below_stop.size == 0:
        return np.nan
    a, b = below_start[0], below_stop[0]
    if b - a < 8:
        return np.nan
    slope = np.polyfit(np.arange(a, b) / fs, curve[a:b], 1)[0]
    return -60.0 / slope if slope < 0 else np.nan
