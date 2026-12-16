import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import scipy.signal as sig
from scipy.io import wavfile

from porc.audio import read_impulse_response, trim_silence, write_filter
from porc.decay import decay_time
from porc.design import design, equalizer_for
from porc.parallel import ParallelFilter, denominators
from porc.phase import (
    excess_group_delay,
    excess_phase,
    minimum_phase,
    minimum_phase_from_magnitude,
)
from porc.poles import default_frequencies, poles_from_frequencies
from porc.response import band_levels_db, magnitude_db
from porc.target import curve_target, load_curve

DATA = Path(__file__).resolve().parent.parent / "data"
FS = 48000


def test_poles_sit_at_their_frequencies_inside_the_unit_circle():
    freqs = default_frequencies()
    poles = poles_from_frequencies(freqs, FS)
    assert np.allclose(np.angle(poles), 2 * np.pi * freqs / FS)
    assert np.all(np.abs(poles) < 1)


def test_bandwidth_reaches_halfway_to_each_neighbour():
    freqs = np.array([100.0, 200.0, 400.0])
    theta = 2 * np.pi * freqs / FS
    bandwidth = -2 * np.log(np.abs(poles_from_frequencies(freqs, FS)))
    assert np.allclose(bandwidth, [theta[1] - theta[0], (theta[2] - theta[0]) / 2, theta[2] - theta[1]])


def test_quality_factor_sets_bandwidth():
    poles = poles_from_frequencies([1000.0], FS, q=10.0)
    assert np.isclose(-2 * np.log(np.abs(poles[0])), 2 * np.pi * 100.0 / FS)


def test_fit_recovers_a_known_parallel_filter():
    rng = np.random.default_rng(1)
    poles = poles_from_frequencies([60.0, 300.0, 2000.0, 9000.0], FS)
    truth = ParallelFilter(denominators(poles), rng.normal(size=(4, 2)), rng.normal(size=3))
    x = rng.normal(size=8000)
    fitted = ParallelFilter.fit(x, truth(x), poles, fir_taps=3)
    assert np.allclose(fitted.b, truth.b, atol=1e-8)
    assert np.allclose(fitted.fir, truth.fir, atol=1e-8)


def test_fit_pads_a_short_input():
    poles = poles_from_frequencies([100.0, 1000.0], FS)
    y = np.zeros(64)
    y[0] = 1.0
    fitted = ParallelFilter.fit([1.0, 0.0], y, poles)
    assert np.allclose(fitted.impulse_response(64), y, atol=1e-8)


def test_minimum_phase_keeps_magnitude_and_flips_zeros_inside():
    assert np.allclose(minimum_phase(np.r_[0.5, 1.0, np.zeros(62)])[:3], [1.0, 0.5, 0.0], atol=1e-9)
    x = np.random.default_rng(2).normal(size=1001)
    assert np.allclose(np.abs(np.fft.fft(minimum_phase(x))), np.abs(np.fft.fft(x)), rtol=1e-6)


def test_excess_phase_is_all_pass_and_rebuilds_the_signal():
    x = np.r_[0.3, 1.0, -0.4, 0.2, np.zeros(60)]
    ap = excess_phase(x, 1024)
    assert np.allclose(np.abs(np.fft.rfft(ap)), 1.0, atol=1e-6)
    rebuilt = np.fft.irfft(np.fft.rfft(ap) * np.fft.rfft(minimum_phase(np.pad(x, (0, 960)))), 1024)
    assert np.allclose(rebuilt[:64], x, atol=1e-6)


def test_minimum_phase_from_magnitude_matches_minimum_phase():
    x = np.random.default_rng(3).normal(size=512)
    assert np.allclose(minimum_phase_from_magnitude(np.abs(np.fft.fft(x))), minimum_phase(x))


def test_excess_group_delay_is_zero_for_minimum_phase_and_the_delay_for_a_delay():
    decay = 0.9 ** np.arange(256)
    freqs, delay = excess_group_delay(decay, FS)
    band = (freqs > 100) & (freqs < 20000)
    assert np.allclose(delay[band], 0.0, atol=1e-6)
    freqs, delayed = excess_group_delay(np.r_[np.zeros(48), decay], FS)
    band = (freqs > 100) & (freqs < 20000)
    assert np.allclose(delayed[band], 48 / FS, atol=1e-6)


def test_decay_time_measures_a_known_decay():
    t = np.arange(FS) / FS
    noise = np.random.default_rng(4).normal(size=FS)
    x = noise * 10.0 ** (-3.0 * t / 0.5)  # 60 dB in 0.5 s
    assert decay_time(x, FS, (200.0, 800.0)) == pytest.approx(0.5, rel=0.1)


def test_equalizer_for_follows_a_bass_only_gain_curve():
    freqs = np.array([20.0, 60.0, 61.0, 90.0, 91.0, 300.0, 20000.0])
    gain = np.array([0.0, 0.0, -8.0, -8.0, 0.0, 0.0, 0.0])
    poles = 20.0 * 2.0 ** (np.arange(0, 30) / 6.0)
    eq = equalizer_for(freqs, gain, FS, poles)
    centres = np.array([30.0, 74.0, 200.0, 1000.0, 8000.0])
    got = band_levels_db(eq.impulse_response(32768), FS, centres, fraction=12)
    assert np.allclose(got, [0.0, -8.0, 0.0, 0.0, 0.0], atol=1.0)


def test_curve_target_follows_a_curve_that_stops_short_of_nyquist():
    freqs, levels = np.array([20.0, 1000.0, 10000.0]), np.array([6.0, 0.0, -6.0])
    f, db = magnitude_db(curve_target(freqs, levels, 32768, FS), FS, fraction=3)
    for hz, want in [(1000, 0.0), (10000, -6.0), (20000, -6.0)]:
        assert abs(np.interp(hz, f, db) - want) < 0.5


def test_trim_silence_keeps_one_sample_of_lead_in():
    trimmed, cut = trim_silence(np.r_[0.0, 0.0, 0.0, 0.5, 1.0], 0.1)
    assert cut == 2 and list(trimmed) == [0.0, 0.5, 1.0]


@pytest.mark.parametrize("fmt,dtype", [("wav", np.int32), ("wav32", np.int32)])
def test_wav_output_round_trips(tmp_path, fmt, dtype):
    x = np.sin(np.linspace(0, 20, 500))
    path = tmp_path / "f.wav"
    write_filter(str(path), FS, x, fmt)
    fs, back = wavfile.read(path)
    assert fs == FS and back.dtype == dtype
    assert np.allclose(back / np.abs(back).max(), x / np.abs(x).max(), atol=1e-6)


def test_bin_output_is_raw_float32(tmp_path):
    path = tmp_path / "f.bin"
    write_filter(str(path), FS, np.r_[0.0, -2.0, 1.0], "bin")
    assert list(np.fromfile(path, "<f4")) == [0.0, -1.0, 0.5]


def test_stereo_input_is_rejected(tmp_path):
    path = tmp_path / "st.wav"
    wavfile.write(path, FS, np.zeros((10, 2), np.int16) + 1)
    with pytest.raises(ValueError, match="2 channels"):
        read_impulse_response(str(path))


def spread_db(x, fs):
    f, db = magnitude_db(x, fs, fraction=3)
    return np.std(db[(f >= 50) & (f <= 15000)])


def test_full_range_correction_flattens_the_sample_measurement():
    fs, x = read_impulse_response(str(DATA / "l48.wav"))
    result = design(x, fs, 6144, limit=None, max_boost=None)
    assert result.equalizer.size == 6144
    assert spread_db(result.equalized, fs) < 0.5 * spread_db(x, fs)


def equalizer_gain(result, fs, low, high):
    """Equalizer gain (dB, 1/12 octave) from low to high, re its level at 2-8 kHz."""
    f, db = magnitude_db(result.equalizer, fs, fraction=12)
    return (db - np.median(db[(f > 2000) & (f < 8000)]))[(f >= low) & (f <= high)]


@pytest.mark.parametrize("name", ["l48.wav", "r48.wav"])
def test_default_correction_stays_in_the_bass_and_limits_boosts(name):
    fs, x = read_impulse_response(str(DATA / name))
    result = design(x, fs, 6144)
    assert np.abs(equalizer_gain(result, fs, 500, 16000)).max() < 0.25
    bass = equalizer_gain(result, fs, 25, 250)
    assert bass.max() < 3.5
    assert bass.min() < -6  # it does cut the room's bass peaks
    f, before = magnitude_db(x, fs, fraction=3)
    _, after = magnitude_db(result.equalized, fs, fraction=3)
    band = (f >= 40) & (f <= 200)
    assert np.std(after[band]) < 0.6 * np.std(before[band])


def test_boost_cap_of_zero_only_cuts():
    fs, x = read_impulse_response(str(DATA / "l48.wav"))
    assert equalizer_gain(design(x, fs, 6144, max_boost=0.0), fs, 25, 16000).max() < 0.5


def test_several_measurements_are_averaged_in_power():
    fs, left = read_impulse_response(str(DATA / "l48.wav"))
    _, right = read_impulse_response(str(DATA / "r48.wav"))
    both = design([left, right], fs, 6144)
    f, db = magnitude_db(both.measured, fs, fraction=3)
    mean = 10 * np.log10((10 ** (magnitude_db(left, fs, fraction=3)[1] / 10)
                          + 10 ** (magnitude_db(right, fs, fraction=3)[1] / 10)) / 2)
    band = (f >= 30) & (f <= 15000)
    assert np.abs(db - mean)[band].max() < 0.5
    assert not np.allclose(both.equalizer, design(left, fs, 6144).equalizer)
    with pytest.raises(ValueError, match="one measurement"):
        design([left, right], fs, 6144, mixed=True)


def energy_near_peak(y, fs, ms=2.5):
    peak, w = np.argmax(np.abs(y)), int(ms * 1e-3 * fs)
    return np.sum(y[max(peak - w, 0) : peak + w] ** 2) / np.sum(y**2)


@pytest.mark.parametrize("name", ["l48.wav", "r48.wav"])
def test_mixed_phase_tightens_the_impulse(name):
    fs, x = read_impulse_response(str(DATA / name))
    plain, mixed = design(x, fs, 6144), design(x, fs, 6144, mixed=True)
    assert mixed.delay > 0
    before = energy_near_peak(sig.fftconvolve(x, plain.equalizer), fs)
    after = energy_near_peak(sig.fftconvolve(x, mixed.equalizer), fs)
    assert after > before + 0.15


def test_equalizer_longer_than_the_measurement(tmp_path):
    fs, x = read_impulse_response(str(DATA / "l48.wav"))
    assert design(x[:4096], fs, 8192).equalizer.size == 8192


def test_command_line_writes_filter_and_plot(tmp_path):
    out, png = tmp_path / "leq.bin", tmp_path / "plot.png"
    subprocess.run(
        [sys.executable, "-m", "porc", "-t", str(DATA / "tact30f.txt"), "--mixed",
         "--plot-file", str(png), str(DATA / "l48.wav"), str(out)],
        check=True, capture_output=True,
    )
    assert np.fromfile(out, "<f4").size == 6144
    assert png.stat().st_size > 0


def test_command_line_takes_several_measurements(tmp_path):
    out = tmp_path / "eq.bin"
    done = subprocess.run(
        [sys.executable, "-m", "porc", "--noplot", "--limit", "300", "--max-boost", "inf",
         str(DATA / "l48.wav"), str(DATA / "r48.wav"), str(out)],
        check=True, capture_output=True, text=True,
    )
    assert "average of 2 measurements" in done.stdout
    assert "below 300 Hz, with no cap on boosts" in done.stdout
    assert np.fromfile(out, "<f4").size == 6144
