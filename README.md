Python Open Room Correction (PORC)
==================================

PORC designs a loudspeaker-room correction filter from measured impulse
responses. It fits an equalizer made of fixed-pole parallel second-order
filters, a method developed by Dr. Balazs Bank, that brings the speaker in your
room toward a target curve. Feed the result to a convolver or a DSP box such as
miniDSP's OpenDRC.

By default, PORC corrects the bass and leaves the rest alone. Measurements of
real rooms show that this is where room correction works; see "What PORC
corrects" below. It can still correct the full range if you ask it to.

The method is described in:

    Balazs Bank, "Perceptually Motivated Audio Equalization Using Fixed-Pole
    Parallel Second-Order Filters," IEEE Signal Processing Letters 15, 2008.

    Balazs Bank, "Direct Design of Parallel Second-order Filters for
    Instrument Body Modeling," International Computer Music Conference,
    Copenhagen, 2007.

Dr. Bank's own MATLAB code is at http://home.mit.bme.hu/~bank/parfilt/. Versions
of PORC before 0.2 were ports of that code. PORC 0.2 is a new implementation
written from the papers.

Install
=======

PORC needs Python 3.10 or later. From a clone of this repository:

    pip install .

This installs the `porc` command along with NumPy, SciPy, and Matplotlib.

Measurement
===========

Measure the impulse response of each speaker at the listening position with a
calibrated measurement microphone, such as the Dayton Audio EMM-6, and software
such as Room EQ Wizard (REW), Holm Impulse, or ARTA. Export each speaker's
response as a mono WAV file.

Better still, measure each speaker at several points within half a metre of
where your head will be, and give PORC all of them. It corrects their average,
which suits the whole listening area better than any one point does.

Usage
=====

    porc [options] input.wav [input.wav ...] output

For example, to correct the left speaker from one measurement, or from three:

    porc -n 6144 -o bin data/l48.wav leq48.bin
    porc -n 6144 -o bin left1.wav left2.wav left3.wav leq48.bin

PORC plots the measured, equalizer, and equalized responses when it finishes.
Use `--noplot` to skip the plot, or `--plot-file plot.png` to save it. Run
`porc -h` for every option.

What PORC corrects
==================

PORC corrects below 250 Hz and boosts no frequency by more than 3 dB.

Floyd Toole has long argued that equalizing a room from microphone
measurements helps in the bass and does harm above it:

    F. E. Toole, "Sound Reproduction: The Acoustics and Psychoacoustics of
    Loudspeakers and Rooms," 3rd ed., Routledge, 2017.

    F. E. Toole, "The Measurement and Calibration of Sound Reproducing
    Systems," Journal of the Audio Engineering Society 63, no. 7/8, 2015.

A study of two measured rooms, in `study/README.md`, tested the physical side
of his argument, and PORC's defaults follow from it. The study found that:

- A correction measured at one seat holds for about a quarter wavelength. In
  the bass that covers a sofa. Above about 250 Hz it covers less than 35 cm,
  and beyond that distance the correction makes the response worse.
- Stopping anywhere from 80 to 300 Hz does as well as carrying on to 800 Hz.
- Boosts that fill the dips at one seat add peaks, and boom, at the seats
  around it. Cuts don't.
- The average of a few nearby measurements makes a better correction than any
  one of them.

Three options change the defaults:

- `--limit HZ` moves the frequency at which correction stops. Raise it in a
  small room, where the bass region runs higher.
- `--max-boost DB` sets the cap. Use `0` to cut peaks only, or `inf` to remove
  the cap.
- `--full-range` corrects everything up to half the sample rate.

Above the limit the filter passes the signal unchanged, to within 0.1 dB, so
the left and right speakers stay in balance.

To get the full-range correction that PORC made before version 0.3:

    porc --full-range --max-boost inf -t data/tact30f.txt data/l48.wav leq48.bin

Deep, narrow bass peaks need a long filter. If the plot shows a peak that
survives correction, raise `-n`.

Target response
===============

Without `-t`, the target is flat, with a 30 Hz high-pass so the equalizer
doesn't boost below the speaker's range. Change the corner with `--highpass`.

With a limit in force, PORC sets the target's level to match the speaker's own
level in the two octaves above the limit, so the corrected bass meets the
uncorrected range without a step.

A target file lists one frequency (Hz) and level (dB) per line. The `data`
directory holds several, including B&K house curves under `data/target`. A
curve needn't match the measurement's sample rate: PORC fits it to 0 Hz through
Nyquist, holding the end levels where the curve stops short.

You can also target a flat curve and add bass boost or other preferences with
separate parametric EQ. For a starting point, see the B&K house curve in
"Relevant loudspeaker tests in studios in Hi-Fi dealers' demo rooms in the
home etc.," Figure 5.

Mixed-phase compensation
========================

The equalizer is minimum phase: it fixes the level at each frequency but not
the timing smear of early reflections. That is the safer choice. `--mixed` also
corrects the early response's excess phase, the part a minimum-phase filter
can't touch, by playing it back reversed in time. On the sample measurements, this raises the
share of the impulse's energy within 2.5 ms of its peak from about 40% to 65%.

It has three costs. First, it takes a single measurement and corrects the phase
of the whole range, whatever `--limit` says. Second, the filter adds a delay of
up to half its length, about 64 ms for 6144 taps at 48 kHz. That doesn't matter
for music, but a video player must compensate for it. Third, phase correction
is exact only where the microphone stood. Away from that spot, it can cause
audible pre-echo, so listen before you keep it.

The method follows:

    A. Primavera, S. Cecchi, F. Piazza, and A. Carini, "Mixed Time-Frequency
    Approach for Multipoint Room Response Equalization," AES 45th
    International Conference, 2012.

    Defrance & Polack, "Measuring the mixing time in auditoria," Acoustics
    Paris 2008.

Remove the leading silence before the main impulse first, either with `--trim`
or in Audacity or REW:

    porc --mixed --trim -n 6144 -o wav data/l48.wav leq48.wav

Convolution
===========

On a PC, use a convolver such as foobar2000's convolver on Windows, or
jconvolver with JACK on Linux. Merge left and right filters into one stereo
file with sox:

    sox -M leq48.wav req48.wav equalizer.wav

For OpenDRC, use `-o bin`, which writes raw 32-bit float samples.

Development
===========

    pip install -e '.[test]'
    pytest

License
=======

BSD 3-Clause; see LICENSE.

Contact
=======

Complaints, suggestions, and bug fixes: mason dot green at gmail
