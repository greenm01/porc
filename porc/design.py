# PORC: Python Open Room Correction
# Copyright (c) 2012-2026 Mason A. Green
# SPDX-License-Identifier: BSD-3-Clause
"""From a measured impulse response to a correction filter."""

from dataclasses import dataclass

import numpy as np

from .audio import normalize
from .parallel import ParallelFilter
from .phase import (
    minimum_phase,
    minimum_phase_from_magnitude,
    mixed_phase_filter,
    mixing_time,
)
from .poles import default_frequencies, poles_from_frequencies
from .target import curve_target, highpass_target


@dataclass
class Correction:
    equalizer: np.ndarray  # the filter to load into the DSP, ntaps long
    equalized: np.ndarray  # the measurement played through the equalizer
    pole_freqs: np.ndarray
    mixing_time: float | None = None  # seconds; set only with mixed phase
    delay: float = 0.0  # seconds of latency the phase correction adds


def design(measured, fs, ntaps, curve=None, highpass=30.0, mixed=False):
    """Fit a parallel filter that turns measured into the target response.

    The fit runs on the measurement's minimum-phase version, so the
    equalizer corrects magnitude without trying to undo the room's delays.
    curve is (freqs, levels_db) for a target curve; without one the target
    is flat with a high-pass at highpass Hz.
    """
    n = measured.size
    minimum = minimum_phase(measured)
    if curve is None:
        target = highpass_target(n, fs, highpass)
    else:
        target = curve_target(*curve, n, fs)

    pole_freqs = default_frequencies()
    pole_freqs = pole_freqs[pole_freqs < fs / 2]
    eq = ParallelFilter.fit(minimum, target, poles_from_frequencies(pole_freqs, fs))

    fade = np.hanning(2 * ntaps)[ntaps:]
    equalizer = fade * normalize(eq.impulse_response(max(n, ntaps)))[:ntaps]
    equalized = eq(measured)
    result = Correction(equalizer, equalized, pole_freqs)

    if mixed:
        prototype = normalize(equalized)
        result.mixing_time = mixing_time(prototype, fs)
        # Past half the filter, the delay crowds out the equalizer.
        taps = min(int(result.mixing_time * fs), ntaps // 2)
        if taps > 0:
            correction = mixed_phase_filter(prototype, taps)
            combined = np.convolve(equalizer, correction)[:ntaps]
            tail = ntaps // 4
            combined[-tail:] *= np.hanning(2 * tail)[tail:]
            result.equalizer = combined
            result.delay = taps / fs
    return result


def equalizer_for(freqs, gain_db, fs, pole_freqs, n=32768):
    """Parallel filter whose magnitude follows a gain curve.

    freqs (Hz, ascending) and gain_db give the wanted gain; it is held flat
    beyond the curve's ends. The curve is made minimum phase over n samples
    and the filter is fitted to that. Use this to design an equalizer from a
    gain you have shaped yourself, such as one limited to the bass or with
    its boosts capped.
    """
    bins = np.abs(np.fft.fftfreq(n, 1.0 / fs))
    magnitude = 10.0 ** (np.interp(bins, freqs, gain_db) / 20.0)
    wanted = minimum_phase_from_magnitude(magnitude)
    impulse = np.zeros(n)
    impulse[0] = 1.0
    pole_freqs = np.asarray(pole_freqs, dtype=float)
    return ParallelFilter.fit(impulse, wanted, poles_from_frequencies(pole_freqs, fs))
