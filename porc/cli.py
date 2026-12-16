# PORC: Python Open Room Correction
# Copyright (c) 2012-2026 Mason A. Green
# SPDX-License-Identifier: BSD-3-Clause
"""Command line."""

import argparse
import sys

from . import __version__
from .audio import FORMATS, read_impulse_response, trim_silence, write_filter
from .design import design
from .target import load_curve

ABOUT = f"""\
Python Open Room Correction (PORC) {__version__}
Designs a loudspeaker-room correction filter from a measured impulse response,
using Balazs Bank's fixed-pole parallel filters."""

EXAMPLE = """\
example:
  porc -t data/tact30f.txt -n 6144 -o bin data/l48.wav leq48.bin

Merge or convert outputs with sox, for example:
  sox leq48.wav -t f32 leq48.bin
  sox -M leq48.wav req48.wav stereo.wav"""


def parse_args(argv):
    parser = argparse.ArgumentParser(
        prog="porc",
        description=ABOUT,
        epilog=EXAMPLE,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("impresp", help="measured impulse response, mono WAV")
    parser.add_argument("filter", help="output filter file")
    parser.add_argument("-t", dest="target", metavar="FILE",
                        help="target curve: frequency (Hz) and level (dB) per line; default flat")
    parser.add_argument("--highpass", type=float, default=30.0, metavar="HZ",
                        help="high-pass corner of the flat target (default 30)")
    parser.add_argument("-n", dest="ntaps", type=int, default=6144,
                        help="filter length in taps (default 6144, what miniDSP's OpenDRC takes)")
    parser.add_argument("-o", dest="opformat", default="bin", choices=FORMATS,
                        help="output format: raw float32, or 24/32-bit WAV (default bin)")
    parser.add_argument("--mixed", action="store_true",
                        help="add mixed-phase compensation; see the README")
    parser.add_argument("--trim", action="store_true", help="trim leading silence")
    parser.add_argument("-s", dest="nsthresh", type=float, default=0.005,
                        help="silence threshold for --trim, relative to peak (default 0.005)")
    parser.add_argument("--noplot", action="store_true", help="don't plot the responses")
    parser.add_argument("--plot-file", metavar="PNG", help="save the plot here, not on screen")
    parser.add_argument("--version", action="version", version=f"porc {__version__}")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    try:
        fs, measured = read_impulse_response(args.impresp)
        curve = load_curve(args.target) if args.target else None
    except (OSError, ValueError) as err:
        sys.exit(f"porc: {err}")

    print(f"Loaded {args.impresp}: {measured.size} samples at {fs} Hz")
    if args.trim:
        measured, cut = trim_silence(measured, args.nsthresh)
        print(f"Trimmed {cut / fs:.4f} s of leading silence")

    result = design(measured, fs, args.ntaps, curve, args.highpass, args.mixed)
    if args.mixed:
        if result.mixing_time:
            print(f"Mixing time {result.mixing_time:.3f} s; "
                  f"phase correction adds {result.delay * 1000:.0f} ms of delay")
        else:
            print("No mixing time found; skipped mixed-phase compensation")

    write_filter(args.filter, fs, result.equalizer, args.opformat)
    print(f"Wrote {args.ntaps}-tap filter to {args.filter} ({args.opformat})")

    if not args.noplot or args.plot_file:
        from .response import plot

        plot(fs, measured, result.equalizer, result.equalized, result.pole_freqs,
             args.plot_file)


if __name__ == "__main__":
    main()
