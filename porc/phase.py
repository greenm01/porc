# PORC: Python Open Room Correction
# Copyright (c) 2012-2026 Mason A. Green
# SPDX-License-Identifier: BSD-3-Clause
"""Phase tools: minimum-phase conversion and mixed-phase compensation."""

import numpy as np
from scipy.stats import kurtosis


def minimum_phase(x):
    """The minimum-phase signal with the same magnitude spectrum as x.

    Uses the real cepstrum: fold its anticausal half onto the causal half,
    then exponentiate back (Oppenheim & Schafer, homomorphic deconvolution).
    """
    x = np.asarray(x, dtype=float)
    n = x.size
    magnitude = np.abs(np.fft.fft(x))
    floor = np.finfo(float).tiny + 1e-12 * magnitude.max()
    cepstrum = np.fft.ifft(np.log(np.maximum(magnitude, floor))).real
    fold = np.zeros(n)
    fold[0] = 1.0
    fold[1 : (n + 1) // 2] = 2.0
    if n % 2 == 0:
        fold[n // 2] = 1.0
    return np.fft.ifft(np.exp(np.fft.fft(fold * cepstrum))).real


def mixing_time(response, fs, frame=0.024):
    """Seconds until the response turns diffuse, or 0 if it never does.

    The first 24 ms frame (the ear's integration time; Defrance & Polack,
    "Measuring the mixing time in auditoria," Acoustics 2008) whose
    kurtosis is no longer positive marks the end of early reflections.
    """
    step = frame * fs
    frames = int(np.ceil(response.size / step))
    for k in range(frames):
        if kurtosis(response[int(k * step) : int((k + 1) * step)]) <= 0:
            return k * frame
    return 0.0


def mixed_phase_filter(prototype, taps):
    """Excess-phase correction from the first taps of the equalized response.

    After A. Carini et al., "Mixed Time-Frequency approach for Multipoint
    Room Response Equalization," AES 45th Conference, 2012.
    """
    phase = np.unwrap(np.angle(prototype[:taps][::-1]))
    gain = np.power(10.0, np.cos(phase) / 20.0)
    return np.fft.ifft(gain).real
