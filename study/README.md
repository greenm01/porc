# Does room correction hold up? A study on measured rooms

Floyd Toole argues, in *Sound Reproduction*, that equalizing a room from
microphone measurements helps in the bass and does harm above it. This study
tests the physical half of that case on two public sets of measured impulse
responses. It says nothing about what listeners prefer; that takes blind
listening tests.

`results.md` holds every number; `run.py` reproduces them.

## Findings

| Claim | Verdict here |
|---|---|
| A correction holds only near the microphone, and that region shrinks as frequency rises | Supported |
| There is a frequency above which correcting from one seat stops paying | Supported: about 200 Hz in this room |
| Cut peaks; don't fill dips | Supported, though cuts alone achieve little |
| Bass is minimum phase, so flattening the level also cures the ringing | Not supported above 50 Hz |
| Several microphone positions beat one | Supported, modestly |
| Flattening the room curve above the bass damages the direct sound | Not shown; this data can't test it properly |

### A correction holds for about a quarter wavelength

![Bass reach](fig/reach_bass.png)

In the listening room, a correction measured at one seat still helps a metre
away below 80 Hz, half a metre away from 100 to 200 Hz, and less than 35 cm
away above 250 Hz. From 250 to 630 Hz it makes seats beyond 35 cm worse, by
0.4 to 0.9 dB. The boundary follows the quarter wavelength.

![Mid and treble reach](fig/reach_wide.png)

Above the bass, the answer depends on how fine the correction is. A detailed
(1/48-octave) correction helps within 7 cm, does nothing by 20 cm, and harms
beyond 35 cm from 250 Hz to 4 kHz. A broad (third-octave) one helps a little everywhere on the grid
and never costs more than 0.3 dB: it corrects the loudspeaker, which is the
same at every seat.

### Stop at about 200 Hz

![Cutoff](fig/cutoff.png)

Correcting one seat up to 200 Hz cuts the deviation at seats 0.3 to 1.0 m
away from 6.5 to 4.7 dB. Anywhere from 80 to 300 Hz does nearly as well.
Carrying on to 800 Hz gives back 0.1 dB. The loss is small, but there is no
gain to set against it.

### Boosts are the risk

Filling dips at one seat nearly doubles the peaks at the seats around it
(1.7 to 3.1 dB) and adds 2 to 8 dB of late energy in the bass bands, which is
heard as boom. Cuts alone do neither. They also leave the overall deviation
where it was, because dips, not peaks, make up most of it. Capping boosts at
3 dB keeps half the benefit and none of the added peaks.

### The bass is not minimum phase

Below 50 Hz about half the seats are free of non-minimum-phase zeros. From
50 to 200 Hz most seats have one or two, and above 200 Hz every seat has
several. Flattening the level did not shorten the decay in any band. An exact
inverse at the seat cut late energy in some bands and raised it in others,
and half a metre away it raised it by up to 11 dB. Only narrow cuts helped,
and only at the 63 Hz mode, by 3 dB.

### Average a few nearby seats

Correcting from the mean of the seats within half a metre left 3.9 dB of
deviation over the surrounding metre, against 4.5 dB for one seat. Averaging
the whole room was worse than one seat (5.4 dB).

### The direct sound

In the second room the direct sound can be separated from 2 kHz up.
Flattening the room curve at a third of an octave also flattened the direct
sound, from 3.0 to 1.1 dB, at the seat and elsewhere. That room is dry and
the speaker uneven, so its room curve mostly is the speaker. Toole's warning
concerns a good speaker in a reflective room, which neither dataset offers.

### porc itself

porc's parallel filter, with 12 poles per octave from 20 to 300 Hz, follows a
bass-only correction curve to within 0.3 dB. The method is sound; the
question is what to ask of it.

## What this suggests for porc

- Correct below about 200 to 300 Hz by default.
- Cap boosts at a few decibels.
- Above that, correct broadly (a third of an octave or coarser) or not at all.
- Accept several measurements and average them.

## Limits

- Two rooms, each with one source. The bass room is a listening room with its
  absorbers removed, so it rings longer (about 1 s at 50 Hz) than a furnished
  one.
- The bass source is a woofer on the floor, not a full-range speaker at ear
  height.
- The second room's speaker has too little output below 100 Hz to say
  anything about bass, and its grid spans only 1 m.
- Corrections here are ideal gain curves. Real filters do slightly worse.
- Deviation from a smooth target is a physical measure, not a perceptual one.

## Reproducing

```sh
python study/fetch_isobel.py      # about 1 GB into ~/.cache/porc-isobel
# download S1-M3969_npy.zip (1 GB) from https://zenodo.org/records/10852693
# into ~/.cache/porc-meshrir, or point $PORC_MESHRIR at it
python study/run.py
```

## Data

Both datasets are licensed CC BY 4.0. Neither is redistributed here.

- M. S. Kristoffersen, M. B. Møller, P. Martínez-Nuevo and J. Østergaard,
  "Deep Sound Field Reconstruction in Real Rooms: Introducing the ISOBEL
  Sound Field Dataset," 2021. doi:10.5281/zenodo.4501339. Listening room,
  1.3 m height, both source positions.
- S. Koyama, T. Nishida, K. Kimura, T. Abe, N. Ueno and J. Brunnström,
  "MeshRIR: A Dataset of Room Impulse Responses on Meshed Grid Points for
  Evaluating Sound Field Analysis and Synthesis Methods," IEEE WASPAA, 2021.
  doi:10.5281/zenodo.5002817. S1-M3969, the plane at mid height.
