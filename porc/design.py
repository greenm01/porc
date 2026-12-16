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
from .response import band_levels_db, log_centres
from .target import curve_target, highpass_target


@dataclass
class Correction:
    equalizer: np.ndarray  # the filter to load into the DSP, ntaps long
    equalized: np.ndarray  # the measurement played through the equalizer
    pole_freqs: np.ndarray
    mixing_time: float | None = None  # seconds; set only with mixed phase
    delay: float = 0.0  # seconds of latency the phase correction adds
    measured: np.ndarray | None = None  # the response corrected; the average of several


def design(measured, fs, ntaps, curve=None, highpass=30.0, mixed=False,
           limit=250.0, max_boost=3.0):
    """Fit a parallel filter that brings measured toward the target response.

    measured is one impulse response, or several taken around the listening
    position; several are averaged in power. The fit runs on the minimum-phase
    version, so the equalizer corrects level without trying to undo the room's
    delays. curve is (freqs, levels_db) for a target curve; without one the
    target is flat with a high-pass at highpass Hz.

    limit (Hz) is where correction stops, and max_boost (dB) caps how far the
    equalizer may raise any frequency. The defaults follow study/README.md:
    above the bass a correction helps only where the microphone stood, and
    boosts add peaks and ringing at other seats. Pass None for either to lift
    it; with both None the filter is fitted to the whole measurement.
    """
    if isinstance(measured, np.ndarray) and measured.ndim == 1:
        measured = [measured]
    measured = [np.asarray(m, dtype=float) for m in measured]
    if mixed and len(measured) > 1:
        raise ValueError("mixed-phase compensation takes one measurement")
    n = max(m.size for m in measured)
    if len(measured) == 1:
        reference = measured[0]
        minimum = minimum_phase(reference)
    else:
        power = np.mean([np.abs(np.fft.fft(m, n)) ** 2 for m in measured], axis=0)
        reference = minimum = minimum_phase_from_magnitude(np.sqrt(power))
    if curve is None:
        target = highpass_target(n, fs, highpass)
    else:
        target = curve_target(*curve, n, fs)
    if max_boost is not None and not np.isfinite(max_boost):
        max_boost = None

    pole_freqs = default_frequencies()
    pole_freqs = pole_freqs[pole_freqs < fs / 2]
    if limit is None and max_boost is None:
        eq = ParallelFilter.fit(minimum, target, poles_from_frequencies(pole_freqs, fs))
    else:
        if limit is not None:
            pole_freqs = pole_freqs[pole_freqs < 2.0 * limit]
        freqs, gain = correction_gain(minimum, target, fs, limit, max_boost)
        eq = equalizer_for(freqs, gain, fs, pole_freqs, n=max(n, 32768))

    fade = np.hanning(2 * ntaps)[ntaps:]
    equalizer = fade * normalize(eq.impulse_response(max(n, ntaps)))[:ntaps]
    equalized = eq(reference)
    result = Correction(equalizer, equalized, pole_freqs, measured=reference)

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


def correction_gain(measured, target, fs, limit=None, max_boost=None):
    """Frequencies (Hz) and the gain (dB) that takes measured to target.

    Levels are read in 1/12-octave bands. The gain is set to average 0 dB
    over a reference band, so the corrected range meets the rest at the same
    level: the two octaves above limit, or 200 Hz to 2 kHz without one. It
    is then capped at max_boost and faded to 0 dB over the third of an octave
    around limit.
    """
    freqs = log_centres(10.0, fs / 2.0, 24)
    gain = band_levels_db(target, fs, freqs, 12) - band_levels_db(measured, fs, freqs, 12)
    low, high = (200.0, 2000.0) if limit is None else (limit, 4.0 * limit)
    band = (freqs >= low) & (freqs <= min(high, fs / 2.0))
    if band.any():
        gain -= gain[band].mean()
    if max_boost is not None:
        gain = np.minimum(gain, max_boost)
    if limit is not None:
        gain *= np.clip(np.log2(limit * 2.0 ** (1 / 6) / freqs) * 3.0, 0.0, 1.0)
    return freqs, gain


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
