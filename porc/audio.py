# PORC: Python Open Room Correction
# Copyright (c) 2012-2026 Mason A. Green
# SPDX-License-Identifier: BSD-3-Clause
"""Reading impulse responses and writing filters."""

import wave

import numpy as np
from scipy.io import wavfile

FORMATS = ("bin", "wav", "wav24", "wav32")


def normalize(x):
    return x / np.abs(x).max()


def read_impulse_response(path):
    """Sample rate and peak-normalized samples of a mono WAV file."""
    fs, data = wavfile.read(path)
    if data.ndim > 1:
        raise ValueError(
            f"{path} has {data.shape[1]} channels; measure each speaker "
            "separately and pass one mono file at a time"
        )
    return fs, normalize(data.astype(float))


def trim_silence(x, threshold):
    """x from one sample before it first exceeds threshold, and samples cut."""
    loud = np.flatnonzero(np.abs(x) > threshold)
    if loud.size == 0:
        return x, 0
    start = max(loud[0] - 1, 0)
    return x[start:], start


def _write_pcm(path, fs, x, width):
    scale = 2 ** (8 * width - 1) - 1
    samples = np.round(normalize(x) * scale).astype("<i4")
    frames = samples.view(np.uint8).reshape(-1, 4)[:, :width].tobytes()
    with wave.open(path, "wb") as out:
        out.setnchannels(1)
        out.setsampwidth(width)
        out.setframerate(fs)
        out.writeframes(frames)


def write_filter(path, fs, x, fmt):
    """Write filter x, peak-normalized, as raw float32 or 24/32-bit WAV."""
    if fmt == "bin":
        normalize(x).astype("<f4").tofile(path)
    elif fmt in ("wav", "wav24"):
        _write_pcm(path, fs, x, 3)
    elif fmt == "wav32":
        _write_pcm(path, fs, x, 4)
    else:
        raise ValueError(f"unknown output format {fmt!r}; use one of {FORMATS}")
