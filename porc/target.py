# PORC: Python Open Room Correction
# Copyright (c) 2012-2026 Mason A. Green
# SPDX-License-Identifier: BSD-3-Clause
"""Target responses the equalized system should match."""

import numpy as np
import scipy.signal as sig

from .phase import minimum_phase

CURVE_TAPS = 501


def highpass_target(n, fs, corner=30.0):
    """Flat response with a 4th-order Butterworth high-pass, n samples long.

    The high-pass keeps the equalizer from boosting below the speaker's range.
    """
    sos = sig.butter(4, corner, "highpass", fs=fs, output="sos")
    impulse = np.zeros(n)
    impulse[0] = 1.0
    return sig.sosfilt(sos, impulse)


def load_curve(path):
    """Frequency (Hz) and level (dB) columns from a target-curve text file."""
    curve = np.loadtxt(path, ndmin=2)
    if curve.shape[1] < 2:
        raise ValueError(f"{path}: expected two columns, frequency and dB")
    order = np.argsort(curve[:, 0])
    return curve[order, 0], curve[order, 1]


def curve_target(freqs, levels_db, n, fs):
    """Minimum-phase response, n samples long, that follows a target curve.

    The curve is fitted to 0..fs/2: points past Nyquist are dropped, and the
    end levels are held out to 0 Hz and to Nyquist if the curve stops short.
    """
    nyquist = fs / 2.0
    grid = np.unique(np.concatenate([[0.0], freqs[freqs < nyquist], [nyquist]]))
    levels = np.interp(grid, freqs, levels_db)
    fir = sig.firwin2(CURVE_TAPS, grid, 10.0 ** (levels / 20.0), fs=fs)
    return minimum_phase(np.pad(fir, (0, max(0, n - fir.size)))[:n])
