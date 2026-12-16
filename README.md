Python Open Room Correction (PORC)
==================================

PORC designs a loudspeaker-room correction filter from a measured impulse
response. It models the response with fixed-pole parallel second-order filters,
a method developed by Dr. Balazs Bank, and fits an equalizer that brings the
speaker in your room to a target curve. Feed the result to a convolver or a
DSP box such as miniDSP's OpenDRC.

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

Usage
=====

    porc [-t FILE] [-n NTAPS] [-o FORMAT] [--mixed] [--trim] input.wav output

For example:

    porc -t data/tact30f.txt -n 6144 -o bin data/l48.wav leq48.bin

PORC plots the measured, equalizer, and equalized responses when it finishes.
Use `--noplot` to skip the plot, or `--plot-file plot.png` to save it. Run
`porc -h` for every option.

Target response
===============

Without `-t`, the target is flat, with a 30 Hz high-pass so the equalizer
doesn't boost below the speaker's range. Change the corner with `--highpass`.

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
the timing smear of early reflections. `--mixed` also corrects the early
response's excess phase, the part a minimum-phase filter can't touch, by
playing it back reversed in time. On the sample measurements, this raises the
share of the impulse's energy within 2.5 ms of its peak from about 40% to 65%.

It has two costs. First, the filter adds a delay of up to half its length,
about 64 ms for 6144 taps at 48 kHz. That doesn't matter for music, but a video
player must compensate for it. Second, phase correction is exact only where the
microphone stood. Away from that spot, it can cause audible pre-echo, so listen
before you keep it.

The method follows:

    A. Primavera, S. Cecchi, F. Piazza, and A. Carini, "Mixed Time-Frequency
    Approach for Multipoint Room Response Equalization," AES 45th
    International Conference, 2012.

    Defrance & Polack, "Measuring the mixing time in auditoria," Acoustics
    Paris 2008.

Remove the leading silence before the main impulse first, either with `--trim`
or in Audacity or REW:

    porc --mixed --trim -t data/tact30f.txt -n 6144 -o wav data/l48.wav leq48.wav

Convolution
===========

On a PC, use a convolver such as foobar2000's convolver on Windows, or
jconvolver with JACK on Linux. Merge left and right filters into one stereo
file with sox:

    sox -M leq48.wav req48.wav equalizer.wav

For OpenDRC, use `-o bin`, which writes raw 32-bit float samples.

Does it work?
=============

Below about 200 Hz, yes. Above that, mostly not. `study/README.md` tests the
case against room correction on measurements of two rooms.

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
