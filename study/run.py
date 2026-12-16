# PORC study: test claims about room correction on measured rooms.
# SPDX-License-Identifier: BSD-3-Clause
"""Run every analysis, write fig/*.png and results.md.

    python study/run.py

See README.md for what each analysis tests and what it found.
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy.signal as sig

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.dirname(HERE)]

import data
from porc.decay import decay_time
from porc.design import equalizer_for
from porc.phase import excess_phase, minimum_phase_from_magnitude
from porc.response import band_levels_db

FS = data.FS
SEATS = 24  # design seats per source, drawn at random from the interior
OUT = []


def say(line=""):
    print(line)
    OUT.append(line)


def table(header, rows):
    say("| " + " | ".join(header) + " |")
    say("|" + "---|" * len(header))
    for row in rows:
        say("| " + " | ".join(str(c) for c in row) + " |")
    say()


def rms(x):
    return float(np.sqrt(np.mean(np.square(x))))


class Levels:
    """Power spectra of many responses on a 1/48-octave grid.

    Corrections are gain curves on that grid, so applying one to every seat
    is an addition in dB. The target is the mean power over the seats in
    `area`, smoothed to one octave: what is left is each seat's own deviation.
    """

    def __init__(self, irs, low, high, area=None, nfft=1 << 18):
        x = irs.copy()
        taper = x.shape[1] // 10
        x[:, -taper:] *= np.hanning(2 * taper)[taper:]
        keep = int(high * 1.3 / (FS / nfft))
        self.power_bins = np.abs(np.fft.rfft(x, nfft)[:, :keep]) ** 2
        self.bin_freqs = np.arange(keep) * FS / nfft
        self.freqs = low * 2.0 ** (np.arange(int(np.log2(high / low) * 48)) / 48)
        self.power = self.bands(self.power_bins, 48)
        area = slice(None) if area is None else area
        self.target = self.db(self.smooth(self.power[area].mean(0), 1))
        self.fine = self.db(self.smooth(self.power, 12))

    def bands(self, power_bins, fraction):
        half = 2.0 ** (0.5 / fraction)
        running = np.concatenate(
            [np.zeros((power_bins.shape[0], 1)), np.cumsum(power_bins, -1)], -1
        )
        lo = np.searchsorted(self.bin_freqs, self.freqs / half)
        hi = np.maximum(np.searchsorted(self.bin_freqs, self.freqs * half), lo + 1)
        return (running[:, hi] - running[:, lo]) / (hi - lo)

    @staticmethod
    def db(power):
        return 10.0 * np.log10(power)

    @staticmethod
    def smooth(power, fraction):
        width = max(1, round(48 / fraction))
        kernel = np.ones(width) / width
        return np.apply_along_axis(lambda v: np.convolve(v, kernel, "same"), -1, power)

    def gain(self, power, fraction, cutoff=None, max_boost=None):
        """Gain (dB) taking a seat's power spectrum to the target."""
        gain = self.target - self.db(self.smooth(power, fraction))
        if max_boost is not None:
            gain = np.minimum(gain, max_boost)
        if cutoff is not None:  # fade out over a third of an octave
            gain = gain * np.clip(np.log2(cutoff * 2 ** (1 / 6) / self.freqs) * 3, 0, 1)
        return gain

    def deviation(self, rows, gain=0.0):
        """Deviation from target (dB, 1/12 octave) of seats `rows` after a gain."""
        power = self.power[rows] * 10.0 ** (np.asarray(gain) / 10.0)
        return self.db(self.smooth(power, 12)) - self.target

    def band(self, low, high):
        return (self.freqs >= low) & (self.freqs < high)


def third_octaves(low, high):
    centres = 1000.0 * 2.0 ** (np.arange(-18, 14) / 3)
    return centres[(centres >= low) & (centres <= high)]


def reach(levels, pos, seats, usable, fraction, centres, edges):
    """Improvement in RMS deviation (dB) by band and distance from the seat."""
    shape = (len(centres), len(edges) - 1)
    before, after, count = np.zeros(shape), np.zeros(shape), np.zeros(shape)
    masks = [levels.band(c / 2 ** (1 / 6), c * 2 ** (1 / 6)) for c in centres]
    for seat in seats:
        d = np.hypot(*(pos - pos[seat]).T)
        gain = levels.gain(levels.power[seat], fraction)
        for j in range(len(edges) - 1):
            ring = (d >= edges[j]) & (d < edges[j + 1]) & usable
            if not ring.any():
                continue
            raw, fixed = levels.deviation(ring), levels.deviation(ring, gain)
            for i, m in enumerate(masks):
                before[i, j] += rms(raw[:, m])
                after[i, j] += rms(fixed[:, m])
                count[i, j] += 1
    count = np.maximum(count, 1)
    return (before - after) / count, before / count


def holding_distance(gained, edges):
    """Distance at which the improvement first falls to zero, per band."""
    mids = (edges[:-1] + edges[1:]) / 2
    out = []
    for row in gained:
        bad = np.flatnonzero(row <= 0)
        if bad.size == 0:
            out.append(np.inf)
        elif bad[0] == 0:
            out.append(0.0)
        else:
            k = bad[0]
            out.append(float(np.interp(0.0, [row[k], row[k - 1]], [mids[k], mids[k - 1]])))
    return np.array(out)


def heatmap(ax, gained, centres, edges, title):
    mesh = ax.pcolormesh(
        np.arange(len(centres) + 1), np.arange(len(edges)), gained.T,
        cmap="RdBu", vmin=-4, vmax=4, shading="flat",
    )
    ax.set_xticks(np.arange(len(centres)) + 0.5)
    ax.set_xticklabels([f"{c:.0f}" if c < 1000 else f"{c / 1000:.1f}k" for c in centres],
                       rotation=90, fontsize=7)
    ax.set_yticks(np.arange(len(edges)))
    ax.set_yticklabels([f"{e:.2f}" for e in edges], fontsize=7)
    ax.set_xlabel("third-octave band (Hz)")
    ax.set_ylabel("distance from the corrected seat (m)")
    ax.set_title(title, loc="left", fontsize=10)
    quarter = 343.0 / centres / 4
    ax.plot(np.arange(len(centres)) + 0.5, np.interp(quarter, edges, np.arange(len(edges))),
            "k--", lw=1, label="quarter wavelength")
    ax.set_ylim(0, len(edges) - 1)
    ax.legend(loc="upper right", fontsize=7)
    return mesh


# --------------------------------------------------------------------------
# Bass: the ISOBEL listening room, 25-800 Hz, two woofer positions
# --------------------------------------------------------------------------

def bass():
    say("## Bass: ISOBEL listening room (4.14 x 7.80 x 2.78 m), 10-inch woofer\n")
    centres = third_octaves(25, 800)
    edges = np.array([0.05, 0.2, 0.35, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5])
    octaves = [(25, 50), (50, 100), (100, 200), (200, 400), (400, 800)]
    reach_maps, variation, nmp, decays = [], [], [], []
    sweep = {}
    multi = []
    for source in (1, 2):
        irs, pos, interior = data.isobel(source)
        lv = Levels(irs[:, :48000], 20, 1000, interior)
        seats = np.random.default_rng(source).choice(np.flatnonzero(interior), SEATS, replace=False)

        variation.append([lv.fine[interior][:, lv.band(a, b)].std(0).mean() for a, b in octaves])
        reach_maps.append(reach(lv, pos, seats, interior, 12, centres, edges))

        # Cutoff sweep: correct below fc only; error over seats 0.3-1.0 m away.
        band = lv.band(25, 800)

        def area_error(make_gain, near=0.3, far=1.0, part=None):
            errors = []
            for seat in seats:
                d = np.hypot(*(pos - pos[seat]).T)
                ring = (d >= near) & (d <= far) & interior
                dev = lv.deviation(ring, make_gain(seat))[:, band]
                if part == "peaks":
                    dev = np.maximum(dev, 0)
                errors.append(rms(dev))
            return float(np.mean(errors))

        cutoffs = (50, 80, 120, 200, 300, 500, 800)
        for name, cap in (("uncapped", None), ("boost <= 3 dB", 3.0), ("cuts only", 0.0)):
            for part in (None, "peaks"):
                key = (name, part)
                row = [area_error(lambda s: 0.0, part=part)] + [
                    area_error(lambda s, fc=fc: lv.gain(lv.power[s], 12, fc, cap), part=part)
                    for fc in cutoffs
                ]
                sweep.setdefault(key, []).append(row)

        # Single seat against the mean of the seats within 0.5 m, 200 Hz cutoff.
        def multipoint(seat):
            d = np.hypot(*(pos - pos[seat]).T)
            return lv.gain(lv.power[(d <= 0.5) & interior].mean(0), 12, 200)

        multi.append([
            area_error(lambda s: 0.0, 0.05, 1.0),
            area_error(lambda s: lv.gain(lv.power[s], 12, 200), 0.05, 1.0),
            area_error(multipoint, 0.05, 1.0),
            area_error(lambda s: lv.gain(lv.power[interior].mean(0), 12, 200), 0.05, 1.0),
        ])

        nmp.append(nonminimum_phase(irs, interior, octaves, source))
        decays.append(decay_study(irs, pos, interior, seats))
        if source == 1:
            parallel_check(lv, seats[0])

    say("### Seat-to-seat variation\n")
    say("The standard deviation of level across the interior seats, in decibels, "
        "measured in 1/12-octave bands.\n")
    table(["Band (Hz)"] + [f"{a}-{b}" for a, b in octaves],
          [[f"Woofer {s}"] + [f"{v:.1f}" for v in row] for s, row in zip((1, 2), variation)])

    gained = np.mean([g for g, _ in reach_maps], 0)
    before = np.mean([b for _, b in reach_maps], 0)
    hold = holding_distance(gained, edges)
    say("### How far a one-seat correction holds\n")
    say("Each row is a third-octave band. The columns give the deviation at the "
        "nearest seats before correction, the change in deviation at three "
        "distances (negative is better), and the distance at which the correction "
        "stops helping. The correction has 1/12-octave detail, and each figure is "
        f"the mean of {2 * SEATS} seats.\n")
    pick = [0, 2, 4]  # 0.05-0.2, 0.35-0.5, 0.75-1.0 m
    table(["Band (Hz)", "Uncorrected (dB)"] + [f"{edges[j]:.2f}-{edges[j + 1]:.2f} m" for j in pick]
          + ["Holds to (m)", "Quarter wavelength (m)"],
          [[f"{c:.0f}", f"{before[i, 0]:.1f}"] + [f"{-gained[i, j]:+.1f}" for j in pick]
           + [">2.3" if np.isinf(hold[i]) else f"{hold[i]:.2f}", f"{343 / c / 4:.2f}"]
           for i, c in enumerate(centres)])
    fig, ax = plt.subplots(figsize=(8, 4.5))
    mesh = heatmap(ax, gained, centres, edges,
                   "Bass: improvement from a one-seat correction (blue helps, red harms)")
    fig.colorbar(mesh, label="reduction in RMS deviation (dB)")
    fig.tight_layout()
    fig.savefig(f"{HERE}/fig/reach_bass.png", dpi=110)
    plt.close(fig)

    say("### Where to stop correcting\n")
    say("The RMS deviation in decibels, from 25 to 800 Hz, at seats 0.3 to 1.0 m "
        "from the corrected seat. Each column is a frequency at which the "
        "correction stops. The \"peaks\" rows count only levels above the target.\n")
    rows = []
    for (name, part), runs in sweep.items():
        mean = np.mean(runs, 0)
        rows.append([f"{name}, {'peaks' if part else 'all'}"] + [f"{v:.2f}" for v in mean])
    table(["Correction", "None"] + [f"{fc} Hz" for fc in cutoffs], rows)
    fig, ax = plt.subplots(figsize=(7, 4))
    for (name, part), runs in sweep.items():
        if part is None:
            ax.semilogx(cutoffs, np.mean(runs, 0)[1:], "o-", label=name)
    ax.axhline(np.mean(sweep[("uncapped", None)], 0)[0], color="k", ls=":", label="no correction")
    ax.set_xlabel("correct below (Hz)")
    ax.set_ylabel("RMS deviation at nearby seats (dB)")
    ax.set_xticks(cutoffs, labels=cutoffs)
    ax.minorticks_off()
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(f"{HERE}/fig/cutoff.png", dpi=110)
    plt.close(fig)

    say("### One seat against several\n")
    say("The RMS deviation in decibels, from 25 to 800 Hz, at seats within 1 m of "
        "the corrected seat. Each correction stops at 200 Hz.\n")
    m = np.mean(multi, 0)
    table(["No correction", "One seat", "Mean of seats within 0.5 m", "Mean of the whole room"],
          [[f"{v:.2f}" for v in m]])

    say("### Is the bass minimum phase?\n")
    say("The number of zeros outside the unit circle in each band, counted as "
        "whole turns of excess phase, at 60 interior seats per woofer. A "
        "minimum-phase response has none.\n")
    table(["Band (Hz)"] + [f"{a}-{b}" for a, b in octaves],
          [[f"Woofer {s}: mean count"] + [f"{v:.1f}" for v in c.mean(0)] for s, c in zip((1, 2), nmp)]
          + [[f"Woofer {s}: seats with none"] + [f"{v:.0%}" for v in (c < 0.5).mean(0)]
             for s, c in zip((1, 2), nmp)])

    say("### Does correcting the level shorten the decay?\n")
    say("The median T20 in seconds for each third-octave band, and the change in "
        "the energy that arrives later than 200 ms, relative to the band's total, "
        "in decibels. Negative means less ringing. Each correction is designed at "
        "the seat and stops at 200 Hz.\n")
    bands = DECAY_BANDS
    names = list(decays[0])
    rows = []
    for name in names:
        for where in ("seat", "nearby"):
            t20 = np.nanmedian(np.concatenate([d[name][where][0] for d in decays]), 0)
            rows.append([f"{name}, {where}: T20"] + [f"{v:.2f}" for v in t20])
            if name != "uncorrected":
                late = np.median(np.concatenate([d[name][where][1] for d in decays]), 0)
                rows.append([f"{name}, {where}: late energy"] + [f"{v:+.1f}" for v in late])
    table(["Band (Hz)"] + [f"{b:.0f}" for b in bands], rows)


def nonminimum_phase(irs, interior, octaves, seed):
    seats = np.random.default_rng(100 + seed).choice(np.flatnonzero(interior), 60, replace=False)
    nfft = 1 << 18
    freqs = np.fft.rfftfreq(nfft, 1 / FS)
    counts = []
    for seat in seats:
        h = irs[seat]
        onset = max(0, np.argmax(np.abs(h) > 0.1 * np.abs(h).max()) - 16)
        x = h[onset : onset + 32768].copy()
        x[-4096:] *= np.hanning(8192)[4096:]
        phase = np.unwrap(np.angle(np.fft.rfft(excess_phase(x, nfft))))
        delay = -np.gradient(phase) / (2 * np.pi * FS / nfft)
        bulk = np.percentile(delay[(freqs > 20) & (freqs < 1000)], 10)
        counts.append([np.sum((delay - bulk)[(freqs >= a) & (freqs < b)]) * FS / nfft
                       for a, b in octaves])
    return np.array(counts)


DECAY_BANDS = third_octaves(40, 160)


def decay_study(irs, pos, interior, seats):
    """T20 and late energy before and after bass corrections of four kinds."""
    n = 1 << 17
    bins = np.abs(np.fft.fftfreq(n, 1 / FS))
    half = n // 2

    def smooth(power, fraction):
        if fraction is None:
            return power
        out = power.copy()
        width = 2.0 ** (0.5 / fraction)
        running = np.concatenate([[0.0], np.cumsum(power[:half])])
        k = np.flatnonzero((bins[:half] > 10) & (bins[:half] < 500))
        lo = np.searchsorted(bins[:half], bins[k] / width)
        hi = np.maximum(np.searchsorted(bins[:half], bins[k] * width), lo + 1)
        out[k] = (running[hi] - running[lo]) / (hi - lo)
        out[-k] = out[k]
        return out

    target = smooth((np.abs(np.fft.fft(irs[interior], n)) ** 2).mean(0), 1)
    fade = np.clip(np.log2(200 * 2 ** (1 / 6) / np.maximum(bins, 1)) * 3, 0, 1) * (bins > 18)

    def equalizer(h, fraction, cuts_only):
        power = smooth(np.abs(np.fft.fft(h, n)) ** 2, fraction)
        gain = 10 * np.log10(target / np.maximum(power, 1e-30))
        gain = np.clip(gain, -20, 0 if cuts_only else 20) * fade
        return minimum_phase_from_magnitude(10 ** (gain / 20))

    def apply(h, eq):
        return np.fft.irfft(np.fft.rfft(h, n) * np.fft.rfft(eq, n), n)[:60000]

    def measure(h):
        onset = np.argmax(np.abs(h) > 0.1 * np.abs(h).max())
        out = []
        for c in DECAY_BANDS:
            band = (c / 2 ** (1 / 6), c * 2 ** (1 / 6))
            sos = sig.butter(4, band, "bandpass", fs=FS, output="sos")
            y = sig.sosfilt(sos, h[::-1])[::-1]
            out.append((decay_time(h, FS, band), np.sum(y**2),
                        np.sum(y[onset + int(0.2 * FS) :] ** 2)))
        return np.array(out)

    kinds = {"1/12 octave": (12, False), "1/12 octave, cuts only": (12, True),
             "exact inverse": (None, False), "exact inverse, cuts only": (None, True)}
    raw = {name: {"seat": [], "nearby": []} for name in ["uncorrected", *kinds]}
    for seat in seats:
        d = np.hypot(*(pos - pos[seat]).T)
        near = np.flatnonzero((d > 0.3) & (d < 0.6) & interior)[:3]
        raw["uncorrected"]["seat"].append(measure(irs[seat][:60000]))
        raw["uncorrected"]["nearby"] += [measure(irs[k][:60000]) for k in near]
        for name, (fraction, cuts_only) in kinds.items():
            eq = equalizer(irs[seat], fraction, cuts_only)
            raw[name]["seat"].append(measure(apply(irs[seat], eq)))
            raw[name]["nearby"] += [measure(apply(irs[k], eq)) for k in near]
    out = {}
    for name, places in raw.items():
        out[name] = {}
        for where, values in places.items():
            a, base = np.array(values), np.array(raw["uncorrected"][where])
            late = 10 * np.log10(a[:, :, 2] / base[:, :, 2]) - 10 * np.log10(a[:, :, 1] / base[:, :, 1])
            out[name][where] = (a[:, :, 0], late)
    return out


def parallel_check(lv, seat):
    """Can porc's parallel filter realise a bass-only gain curve?"""
    gain = lv.gain(lv.power[seat], 12, 200, 3.0)
    poles = 20.0 * 2.0 ** (np.arange(0, 4 * 12) / 12)  # 12 per octave, 20-300 Hz
    eq = equalizer_for(lv.freqs, gain, FS, poles[poles < 300], n=65536)
    centres = lv.freqs[::4]
    got = band_levels_db(eq.impulse_response(65536), FS, centres, fraction=12)
    error = rms(got - np.interp(centres, lv.freqs, gain))
    say("### porc's filter\n")
    say(f"A {len(poles[poles < 300])}-section parallel filter was fitted to one seat's "
        "bass-only gain curve (1/12-octave detail, below 200 Hz, boosts capped at "
        f"3 dB). It follows the curve to within {error:.2f} dB RMS from 20 Hz to 1 kHz.\n")


# --------------------------------------------------------------------------
# Mid and treble: MeshRIR, 100 Hz-16 kHz, a 5 cm grid over 1 x 1 m
# --------------------------------------------------------------------------

def wide():
    say("## Mid and treble: MeshRIR (7.0 x 6.4 x 2.7 m), bookshelf speaker at 2.5 m\n")
    irs, pos = data.meshrir_plane()
    lv = Levels(irs, 100, 20000, nfft=1 << 17)
    everywhere = np.ones(len(pos), bool)
    middle = np.flatnonzero(np.abs(pos).max(1) < 0.26)
    seats = np.random.default_rng(7).choice(middle, 25, replace=False)
    centres = third_octaves(125, 16000)
    edges = np.array([0.03, 0.07, 0.12, 0.17, 0.25, 0.35, 0.5, 0.75])

    say("### How far a one-seat correction holds\n")
    say("The change in RMS deviation in decibels (negative is better) at three "
        "distances, for a detailed (1/48-octave) correction and a broad "
        "(third-octave) one.\n")
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
    rows = {}
    for ax, fraction, label in zip(axes, (48, 3), ("detailed, 1/48 octave", "broad, 1/3 octave")):
        gained, before = reach(lv, pos, seats, everywhere, fraction, centres, edges)
        mesh = heatmap(ax, gained, centres, edges, f"{label} correction")
        rows[label] = (gained, before)
    fig.colorbar(mesh, ax=axes, label="reduction in RMS deviation (dB)")
    fig.savefig(f"{HERE}/fig/reach_wide.png", dpi=110, bbox_inches="tight")
    plt.close(fig)
    pick = [0, 3, 6]
    octaves = [(125, 250), (250, 500), (500, 1000), (1000, 2000), (2000, 4000), (4000, 8000), (8000, 16000)]
    body = []
    for a, b in octaves:
        k = (centres >= a) & (centres < b)
        row = [f"{a}-{b}", f"{rows['detailed, 1/48 octave'][1][k, 0].mean():.1f}"]
        for label in rows:
            row += [f"{-rows[label][0][k][:, j].mean():+.1f}" for j in pick]
        body.append(row)
    names = [f"{edges[j]:.2f}-{edges[j + 1]:.2f} m" for j in pick]
    table(["Band (Hz)", "Uncorrected (dB)"] + [f"Detailed, {n}" for n in names]
          + [f"Broad, {n}" for n in names], body)

    direct_sound(irs, pos, seats)


def direct_sound(irs, pos, seats):
    """What flattening the steady-state curve does to the direct sound."""
    nfft = 1 << 15
    freqs = np.fft.rfftfreq(nfft, 1 / FS)
    gate = int(0.0025 * FS)
    peaks = np.argmax(np.abs(irs), 1)

    def gated(h, p):
        x = h[p - 24 : p + gate].copy()
        x[:16] *= np.hanning(32)[:16]
        x[-48:] *= np.hanning(96)[48:]
        return x

    direct = np.abs(np.fft.rfft(np.stack([gated(h, p) for h, p in zip(irs, peaks)]), nfft)) ** 2
    steady = irs.copy()
    steady[:, -2048:] *= np.hanning(4096)[2048:]
    steady = np.abs(np.fft.rfft(steady, nfft)) ** 2
    centres = 2000.0 * 2.0 ** (np.arange(0, 3 * 24 + 1) / 24)  # 2-16 kHz

    def levels(power, fraction):
        half = 2.0 ** (0.5 / fraction)
        running = np.concatenate([np.zeros((power.shape[0], 1)), np.cumsum(power, -1)], -1)
        lo = np.searchsorted(freqs, centres / half)
        hi = np.maximum(np.searchsorted(freqs, centres * half), lo + 1)
        return 10 * np.log10((running[:, hi] - running[:, lo]) / (hi - lo))

    def unevenness(x):
        return np.sqrt(np.mean((x - x.mean(-1, keepdims=True)) ** 2, -1))

    d3, s3 = levels(direct, 3), levels(steady, 3)
    x = np.log2(centres)
    say("### What a room-curve correction does to the direct sound\n")
    say("The direct sound is the first 2.5 ms of each response, before the first "
        "reflection arrives. That limits this test to 2 to 16 kHz. Unevenness is "
        "the RMS deviation from the band's mean level, at third-octave resolution, "
        f"averaged over {len(seats)} corrected seats. \"Elsewhere\" means points more "
        "than 30 cm away.\n")
    body = [["None", f"{unevenness(s3)[seats].mean():.2f}", f"{unevenness(d3)[seats].mean():.2f}",
             f"{unevenness(d3).mean():.2f}", f"{np.mean([np.polyfit(x, d3[s], 1)[0] for s in seats]):+.2f}"]]
    for fraction in (1, 3, 12):
        at_seat, direct_seat, direct_far, tilt = [], [], [], []
        for s in seats:
            gain = -levels(steady[s : s + 1], fraction)[0]
            far = np.hypot(*(pos - pos[s]).T) > 0.3
            at_seat.append(unevenness(s3[s] + gain))
            direct_seat.append(unevenness(d3[s] + gain))
            direct_far.append(unevenness(d3[far] + gain).mean())
            tilt.append(np.polyfit(x, d3[s] + gain, 1)[0])
        body.append([f"Flatten the room curve at 1/{fraction} octave", f"{np.mean(at_seat):.2f}",
                     f"{np.mean(direct_seat):.2f}", f"{np.mean(direct_far):.2f}", f"{np.mean(tilt):+.2f}"])
    table(["Correction", "Room curve at the seat (dB)", "Direct sound at the seat (dB)",
           "Direct sound elsewhere (dB)", "Direct-sound tilt (dB/octave)"], body)
    gap = (s3 - d3)[seats]
    slope = np.mean([np.polyfit(x, g, 1)[0] for g in gap])
    ripple = np.mean([np.std(g - np.polyval(np.polyfit(x, g, 1), x)) for g in gap])
    say(f"The room curve differs from the direct sound by a tilt of {slope:+.2f} dB/octave "
        f"and {ripple:.2f} dB RMS of ripple about that tilt.\n")


if __name__ == "__main__":
    say("# Results\n")
    say("Written by `study/run.py`. README.md explains what the numbers mean.\n")
    bass()
    wide()
    with open(f"{HERE}/results.md", "w") as out:
        out.write("\n".join(OUT) + "\n")
