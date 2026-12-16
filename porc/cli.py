# PORC: Python Open Room Correction
# Copyright (c) 2012-2026 Mason A. Green
# SPDX-License-Identifier: BSD-3-Clause
"""Command line."""

import argparse
import math
import sys

from . import __version__
from .audio import FORMATS, read_impulse_response, trim_silence, write_filter
from .design import design
from .target import load_curve

ABOUT = f"""\
Python Open Room Correction (PORC) {__version__}
Designs a loudspeaker-room correction filter from measured impulse responses,
using Balazs Bank's fixed-pole parallel filters. By default it corrects the
bass only and limits boosts; study/README.md gives the evidence."""

EXAMPLE = """\
examples:
  porc -n 6144 -o bin data/l48.wav leq48.bin
  porc seat1.wav seat2.wav seat3.wav leq48.bin
  porc --full-range --max-boost inf -t data/tact30f.txt data/l48.wav leq48.bin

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
    parser.add_argument("impresp", nargs="+",
                        help="measured impulse response, mono WAV; give several, taken "
                             "around the listening position, to correct their average")
    parser.add_argument("filter", help="output filter file")
    parser.add_argument("-t", dest="target", metavar="FILE",
                        help="target curve: frequency (Hz) and level (dB) per line; default flat")
    parser.add_argument("--highpass", type=float, default=30.0, metavar="HZ",
                        help="high-pass corner of the flat target (default 30)")
    parser.add_argument("--limit", type=float, default=250.0, metavar="HZ",
                        help="correct below this frequency only (default 250)")
    parser.add_argument("--full-range", action="store_true",
                        help="correct the whole range; overrides --limit")
    parser.add_argument("--max-boost", type=float, default=3.0, metavar="DB",
                        help="largest boost the equalizer may apply; 0 for cuts only, "
                             "inf for no cap (default 3)")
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
    if args.mixed and len(args.impresp) > 1:
        sys.exit("porc: --mixed takes one measurement")
    if args.max_boost < 0:
        sys.exit("porc: --max-boost can't be negative")
    limit = None if args.full_range else args.limit
    max_boost = None if math.isinf(args.max_boost) else args.max_boost
    measured, fs = [], None
    try:
        for path in args.impresp:
            rate, response = read_impulse_response(path)
            if fs not in (None, rate):
                raise ValueError(f"{path} is at {rate} Hz, but {args.impresp[0]} is at {fs} Hz")
            fs = rate
            print(f"Loaded {path}: {response.size} samples at {fs} Hz")
            if args.trim:
                response, cut = trim_silence(response, args.nsthresh)
                print(f"Trimmed {cut / fs:.4f} s of leading silence")
            measured.append(response)
        if limit is not None and not 0 < limit < fs / 2:
            raise ValueError(f"--limit must lie between 0 and {fs // 2} Hz")
        curve = load_curve(args.target) if args.target else None
    except (OSError, ValueError) as err:
        sys.exit(f"porc: {err}")

    if len(measured) > 1:
        print(f"Correcting the average of {len(measured)} measurements")
    scope = "the full range" if limit is None else f"below {limit:g} Hz"
    cap = "no cap on boosts" if max_boost is None else f"boosts capped at {max_boost:g} dB"
    print(f"Correcting {scope}, with {cap}")

    result = design(measured, fs, args.ntaps, curve, args.highpass, args.mixed,
                    limit, max_boost)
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

        plot(fs, result.measured, result.equalizer, result.equalized, result.pole_freqs,
             args.plot_file)


if __name__ == "__main__":
    main()
