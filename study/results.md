# Results

Written by `study/run.py`. README.md explains what the numbers mean.

## Bass: ISOBEL listening room (4.14 x 7.80 x 2.78 m), 10-inch woofer

### porc's filter

A 47-section parallel filter was fitted to one seat's bass-only gain curve (1/12-octave detail, below 200 Hz, boosts capped at 3 dB). It follows the curve to within 0.30 dB RMS from 20 Hz to 1 kHz.

### Seat-to-seat variation

The standard deviation of level across the interior seats, in decibels, measured in 1/12-octave bands.

| Band (Hz) | 25-50 | 50-100 | 100-200 | 200-400 | 400-800 |
|---|---|---|---|---|---|
| Woofer 1 | 5.4 | 5.6 | 4.4 | 3.1 | 2.1 |
| Woofer 2 | 6.8 | 5.3 | 4.6 | 3.1 | 2.2 |

### How far a one-seat correction holds

Each row is a third-octave band. The columns give the deviation at the nearest seats before correction, the change in deviation at three distances (negative is better), and the distance at which the correction stops helping. The correction has 1/12-octave detail, and each figure is the mean of 48 seats.

| Band (Hz) | Uncorrected (dB) | 0.05-0.20 m | 0.35-0.50 m | 0.75-1.00 m | Holds to (m) | Quarter wavelength (m) |
|---|---|---|---|---|---|---|
| 31 | 12.4 | -11.6 | -9.7 | -6.8 | >2.3 | 2.74 |
| 39 | 8.9 | -7.2 | -5.0 | -2.8 | 2.24 | 2.18 |
| 50 | 6.7 | -5.0 | -3.6 | -1.9 | >2.3 | 1.73 |
| 62 | 5.7 | -4.4 | -2.5 | -0.2 | 0.95 | 1.37 |
| 79 | 7.0 | -5.0 | -3.2 | -0.5 | 1.03 | 1.09 |
| 99 | 5.6 | -3.1 | -0.6 | +0.9 | 0.57 | 0.86 |
| 125 | 6.2 | -4.4 | -2.6 | -1.0 | >2.3 | 0.69 |
| 157 | 4.9 | -3.1 | -1.1 | +0.2 | 0.78 | 0.54 |
| 198 | 4.2 | -2.1 | -0.3 | +0.0 | 0.60 | 0.43 |
| 250 | 3.8 | -1.6 | +0.4 | +0.0 | 0.37 | 0.34 |
| 315 | 3.0 | -0.9 | +0.7 | +0.7 | 0.25 | 0.27 |
| 397 | 2.7 | -0.6 | +0.9 | +0.7 | 0.19 | 0.22 |
| 500 | 2.3 | -0.4 | +0.4 | +0.5 | 0.19 | 0.17 |
| 630 | 2.1 | -0.1 | +0.4 | +0.4 | 0.15 | 0.14 |
| 794 | 2.5 | -0.3 | -0.2 | -0.2 | >2.3 | 0.11 |

### Where to stop correcting

The RMS deviation in decibels, from 25 to 800 Hz, at seats 0.3 to 1.0 m from the corrected seat. Each column is a frequency at which the correction stops. The "peaks" rows count only levels above the target.

| Correction | None | 50 Hz | 80 Hz | 120 Hz | 200 Hz | 300 Hz | 500 Hz | 800 Hz |
|---|---|---|---|---|---|---|---|---|
| uncapped, all | 6.53 | 5.10 | 4.76 | 4.74 | 4.68 | 4.73 | 4.80 | 4.82 |
| uncapped, peaks | 1.71 | 2.16 | 2.47 | 2.86 | 3.08 | 3.23 | 3.31 | 3.36 |
| boost <= 3 dB, all | 6.53 | 5.97 | 5.76 | 5.66 | 5.56 | 5.55 | 5.58 | 5.59 |
| boost <= 3 dB, peaks | 1.71 | 1.57 | 1.53 | 1.57 | 1.58 | 1.65 | 1.72 | 1.77 |
| cuts only, all | 6.53 | 6.53 | 6.54 | 6.56 | 6.57 | 6.59 | 6.62 | 6.63 |
| cuts only, peaks | 1.71 | 1.52 | 1.40 | 1.33 | 1.23 | 1.19 | 1.13 | 1.10 |

### One seat against several

The RMS deviation in decibels, from 25 to 800 Hz, at seats within 1 m of the corrected seat. Each correction stops at 200 Hz.

| No correction | One seat | Mean of seats within 0.5 m | Mean of the whole room |
|---|---|---|---|
| 6.55 | 4.47 | 3.95 | 5.37 |

### Is the bass minimum phase?

The number of zeros outside the unit circle in each band, counted as whole turns of excess phase, at 60 interior seats per woofer. A minimum-phase response has none.

| Band (Hz) | 25-50 | 50-100 | 100-200 | 200-400 | 400-800 |
|---|---|---|---|---|---|
| Woofer 1: mean count | 0.3 | 1.3 | 1.7 | 5.4 | 14.9 |
| Woofer 2: mean count | 0.5 | 1.1 | 1.6 | 5.7 | 16.6 |
| Woofer 1: seats with none | 67% | 15% | 10% | 0% | 0% |
| Woofer 2: seats with none | 45% | 23% | 12% | 0% | 0% |

### Does correcting the level shorten the decay?

The median T20 in seconds for each third-octave band, and the change in the energy that arrives later than 200 ms, relative to the band's total, in decibels. Negative means less ringing. Each correction is designed at the seat and stops at 200 Hz.

| Band (Hz) | 50 | 62 | 79 | 99 | 125 | 157 |
|---|---|---|---|---|---|---|
| uncorrected, seat: T20 | 1.08 | 0.99 | 0.75 | 0.69 | 0.53 | 0.56 |
| uncorrected, nearby: T20 | 1.14 | 1.00 | 0.78 | 0.74 | 0.53 | 0.57 |
| 1/12 octave, seat: T20 | 2.11 | 1.16 | 0.88 | 0.77 | 0.65 | 0.63 |
| 1/12 octave, seat: late energy | +8.0 | +4.5 | +1.5 | +2.1 | +4.5 | +1.9 |
| 1/12 octave, nearby: T20 | 1.61 | 1.13 | 0.88 | 0.75 | 0.62 | 0.56 |
| 1/12 octave, nearby: late energy | +4.2 | +1.9 | +0.5 | +1.3 | +2.0 | +0.3 |
| 1/12 octave, cuts only, seat: T20 | 1.35 | 1.09 | 0.81 | 0.74 | 0.62 | 0.61 |
| 1/12 octave, cuts only, seat: late energy | +0.0 | +0.2 | -0.0 | +0.1 | +0.1 | +0.3 |
| 1/12 octave, cuts only, nearby: T20 | 1.34 | 1.09 | 0.83 | 0.72 | 0.57 | 0.56 |
| 1/12 octave, cuts only, nearby: late energy | +0.0 | +0.0 | -0.1 | -0.0 | +0.0 | +0.1 |
| exact inverse, seat: T20 | 1.56 | 1.08 | 1.16 | 0.63 | 0.75 | 0.70 |
| exact inverse, seat: late energy | +1.5 | -4.8 | +2.0 | -2.2 | +0.3 | +2.7 |
| exact inverse, nearby: T20 | 2.31 | 1.42 | 1.24 | 1.22 | 1.23 | 1.12 |
| exact inverse, nearby: late energy | +5.4 | +0.1 | +3.8 | +5.3 | +11.3 | +11.0 |
| exact inverse, cuts only, seat: T20 | 1.30 | 1.16 | 0.82 | 0.75 | 0.61 | 0.61 |
| exact inverse, cuts only, seat: late energy | -0.0 | -3.1 | -1.1 | +0.0 | +0.3 | +0.4 |
| exact inverse, cuts only, nearby: T20 | 1.32 | 1.14 | 0.79 | 0.72 | 0.57 | 0.61 |
| exact inverse, cuts only, nearby: late energy | +0.0 | -2.6 | -1.0 | -0.1 | +0.2 | +1.4 |

## Mid and treble: MeshRIR (7.0 x 6.4 x 2.7 m), bookshelf speaker at 2.5 m

### How far a one-seat correction holds

The change in RMS deviation in decibels (negative is better) at three distances, for a detailed (1/48-octave) correction and a broad (third-octave) one.

| Band (Hz) | Uncorrected (dB) | Detailed, 0.03-0.07 m | Detailed, 0.17-0.25 m | Detailed, 0.50-0.75 m | Broad, 0.03-0.07 m | Broad, 0.17-0.25 m | Broad, 0.50-0.75 m |
|---|---|---|---|---|---|---|---|
| 125-250 | 5.1 | -4.3 | -2.8 | -0.5 | -2.1 | -1.9 | -1.5 |
| 250-500 | 2.4 | -1.8 | -0.1 | +1.3 | -0.2 | -0.2 | +0.3 |
| 500-1000 | 2.2 | -1.4 | +0.3 | +1.1 | -0.3 | -0.2 | +0.1 |
| 1000-2000 | 2.3 | -1.2 | +0.0 | +0.7 | -0.6 | -0.5 | -0.3 |
| 2000-4000 | 1.4 | -0.4 | +0.6 | +0.8 | -0.2 | -0.1 | +0.1 |
| 4000-8000 | 1.3 | -0.6 | -0.3 | -0.0 | -0.5 | -0.5 | -0.1 |
| 8000-16000 | 1.7 | -0.8 | -0.7 | -0.2 | -0.6 | -0.5 | -0.2 |

### What a room-curve correction does to the direct sound

The direct sound is the first 2.5 ms of each response, before the first reflection arrives. That limits this test to 2 to 16 kHz. Unevenness is the RMS deviation from the band's mean level, at third-octave resolution, averaged over 25 corrected seats. "Elsewhere" means points more than 30 cm away.

| Correction | Room curve at the seat (dB) | Direct sound at the seat (dB) | Direct sound elsewhere (dB) | Direct-sound tilt (dB/octave) |
|---|---|---|---|---|
| None | 3.03 | 2.98 | 2.95 | -1.57 |
| Flatten the room curve at 1/1 octave | 1.05 | 1.36 | 1.24 | -0.25 |
| Flatten the room curve at 1/3 octave | 0.00 | 1.05 | 0.97 | -0.10 |
| Flatten the room curve at 1/12 octave | 0.97 | 1.42 | 1.40 | -0.12 |

The room curve differs from the direct sound by a tilt of +0.10 dB/octave and 1.04 dB RMS of ripple about that tilt.

