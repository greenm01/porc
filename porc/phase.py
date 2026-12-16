# PORC: Python Open Room Correction
# Copyright (c) 2012-2026 Mason A. Green
# SPDX-License-Identifier: BSD-3-Clause
"""Phase tools: minimum-phase conversion and mixed-phase compensation."""

import numpy as np
from scipy.stats import kurtosis


def minimum_phase_from_magnitude(magnitude):
    """The minimum-phase signal whose FFT magnitude is magnitude.

    magnitude is the full two-sided spectrum, one value per FFT bin. Uses
    the real cepstrum: fold its anticausal half onto the causal half, then
    exponentiate back (Oppenheim & Schafer, homomorphic deconvolution).
    """
    magnitude = np.asarray(magnitude, dtype=float)
    n = magnitude.size
    floor = np.finfo(float).tiny + 1e-12 * magnitude.max()
    cepstrum = np.fft.ifft(np.log(np.maximum(magnitude, floor))).real
    fold = np.zeros(n)
    fold[0] = 1.0
    fold[1 : (n + 1) // 2] = 2.0
    if n % 2 == 0:
        fold[n // 2] = 1.0
    return np.fft.ifft(np.exp(np.fft.fft(fold * cepstrum))).real


def minimum_phase(x):
    """The minimum-phase signal with the same magnitude spectrum as x."""
    return minimum_phase_from_magnitude(np.abs(np.fft.fft(np.asarray(x, dtype=float))))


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


def excess_phase(h, nfft):
    """The all-pass part of h: h divided by its minimum-phase version.

    h is zero-padded to nfft first, which keeps the cepstrum from aliasing.
    """
    h = np.pad(np.asarray(h, dtype=float), (0, nfft - len(h)))
    return np.fft.irfft(np.fft.rfft(h) / np.fft.rfft(minimum_phase(h)), nfft)


def excess_group_delay(x, fs, nfft=None):
    """Frequencies and group delay (s) of x's excess phase.

    A minimum-phase x gives zero; a pure delay of d seconds gives d. Remove
    any bulk delay from x first if only the rest is of interest.
    """
    nfft = nfft or 1 << int(np.ceil(np.log2(4 * len(x))))
    phase = np.unwrap(np.angle(np.fft.rfft(excess_phase(x, nfft))))
    freqs = np.arange(phase.size) * fs / nfft
    delay = -np.gradient(phase) / (2 * np.pi * fs / nfft)
    return freqs, delay


def mixed_phase_filter(prototype, taps):
    """Inverse of the excess phase in the first taps of prototype.

    The early response, up to the mixing time, keeps the phase the
    minimum-phase equalizer can't fix. An all-pass filter's inverse is the
    same filter reversed in time, so reversing the all-pass part undoes
    that phase at the cost of a taps-sample delay. After A. Primavera,
    S. Cecchi, F. Piazza and A. Carini, "Mixed Time-Frequency Approach for
    Multipoint Room Response Equalization," AES 45th Conference, 2012.
    """
    nfft = 1 << int(np.ceil(np.log2(8 * taps)))
    return excess_phase(prototype[:taps], nfft)[:taps][::-1]
