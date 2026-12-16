# PORC: Python Open Room Correction
# Copyright (c) 2012-2026 Mason A. Green
# SPDX-License-Identifier: BSD-3-Clause
"""Log-frequency magnitude responses and the summary plot."""

import numpy as np

MIN_FFT = 2**18


def magnitude_db(x, fs, fraction=48, points_per_octave=48, low=10.0):
    """Power-averaged magnitude of impulse response x in fractional octaves.

    Returns log-spaced centre frequencies and levels in dB. Each level is
    the mean power over 1/fraction of an octave around its centre: 48 is
    close to raw, 3 gives the usual third-octave smoothing. A falling
    half-Hann window tames the tail of x before the FFT.
    """
    x = np.asarray(x, dtype=float)
    nfft = max(MIN_FFT, 1 << int(np.ceil(np.log2(x.size))))
    fade = np.hanning(2 * x.size)[x.size :]
    power = np.abs(np.fft.rfft(x * fade, nfft)) ** 2
    bins = np.arange(power.size) * fs / nfft

    octaves = np.log2(fs / 2.0 / low)
    centres = low * 2.0 ** (np.arange(int(octaves * points_per_octave)) / points_per_octave)
    half = 2.0 ** (0.5 / fraction)
    lo = np.searchsorted(bins, centres / half)
    hi = np.maximum(np.searchsorted(bins, centres * half), lo + 1)
    hi = np.minimum(hi, power.size)
    lo = np.minimum(lo, hi - 1)
    running = np.concatenate([[0.0], np.cumsum(power)])
    mean = (running[hi] - running[lo]) / (hi - lo)
    return centres, 10.0 * np.log10(np.maximum(mean, 1e-30))


def plot(fs, measured, equalizer, equalized, pole_freqs, path=None):
    """Measured, equalizer and equalized responses, stacked.

    Shows the figure, or saves it to path if given.
    """
    import matplotlib

    if path:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    panels = [
        ("Measured response", measured),
        ("Equalizer (ticks: pole frequencies)", equalizer),
        ("Equalized response", equalized),
    ]
    fig, axes = plt.subplots(3, 1, sharex=True, figsize=(9, 9))
    for ax, (title, signal) in zip(axes, panels):
        freqs, raw = magnitude_db(signal, fs)
        _, smooth = magnitude_db(signal, fs, fraction=3)
        band = (freqs >= 100) & (freqs <= 10000)
        level = np.median(smooth[band])
        ax.semilogx(freqs, raw - level, color="0.7", lw=0.8, label="raw")
        ax.semilogx(freqs, smooth - level, color="C0", lw=1.5, label="1/3 octave")
        ax.set_title(title, loc="left")
        ax.set_ylabel("dB")
        ax.set_ylim(-30, 30)
        ax.grid(True, which="both", alpha=0.3)
    axes[1].vlines(pole_freqs, -30, -24, color="k", lw=1)
    axes[0].legend(loc="lower left")
    axes[-1].set_xlim(20, 20000)
    axes[-1].set_xlabel("Frequency (Hz)")
    fig.tight_layout()
    if path:
        fig.savefig(path, dpi=120)
    else:
        plt.show()
