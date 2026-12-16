# Does room correction hold up? A study on measured rooms

In *Sound Reproduction*, Floyd Toole argues that equalizing a room from
microphone measurements helps in the bass and does harm above it. This study
tests the physical half of that argument on two public sets of measured
impulse responses. It says nothing about what listeners prefer, which only
blind listening tests can settle.

## Method

Each dataset records one loudspeaker at hundreds of microphone positions in
one room. The study treats each position as a seat. It designs a correction
at one seat, applies it at the seats around it, and asks whether they end up
better or worse.

"Deviation" is how far a seat's frequency response strays from a smooth
target, in decibels RMS. The target is the room's average response, smoothed
to one octave, so the deviation measures the peaks and dips a correction
tries to remove.

The bass results come from a 4.14 by 7.80 m listening room with a woofer on
the floor and a microphone every 13 to 25 cm across the whole room. The
results above the bass come from a larger, drier room with a bookshelf
speaker and a microphone every 5 cm across a square metre.

`results.md` holds every number, and `run.py` reproduces them.

## Findings

| Claim | Verdict here |
|---|---|
| A correction holds only near the microphone, and that region shrinks as frequency rises. | Supported |
| Above some frequency, correcting from one seat stops paying. | Supported: about 200 Hz in this room |
| Cut peaks; don't fill dips. | Supported, though cuts alone achieve little |
| Bass is minimum phase, so flattening the level also cures the ringing. | Not supported above 50 Hz |
| Several microphone positions beat one. | Supported, modestly |
| Flattening the room curve above the bass damages the direct sound. | Not shown; this data can't test it properly |

### A correction holds for about a quarter wavelength

![Bass reach](fig/reach_bass.png)

In the listening room, a correction measured at one seat still helps a metre
away below 80 Hz and half a metre away from 100 to 200 Hz. Above 250 Hz it
helps for less than 35 cm. From 250 to 630 Hz it makes seats beyond that
distance worse, by 0.4 to 0.9 dB. The boundary follows the quarter
wavelength.

![Mid and treble reach](fig/reach_wide.png)

Above the bass, the answer depends on how fine the correction is. A detailed
correction, one that follows the response to 1/48 of an octave, helps within
7 cm, does nothing by 20 cm, and harms beyond 35 cm from 250 Hz to 4 kHz. A
broad correction, smoothed to a third of an octave, helps a little everywhere
on the grid and never costs more than 0.3 dB. It corrects the loudspeaker,
which sounds the same at every seat.

### Stop at about 200 Hz

![Cutoff](fig/cutoff.png)

Correcting one seat up to 200 Hz cuts the deviation at seats 0.3 to 1.0 m
away from 6.5 to 4.7 dB. A limit anywhere from 80 to 300 Hz does nearly as
well. Carrying on to 800 Hz gives back 0.1 dB. The loss is small, but there
is no gain to set against it.

### Boosts are the risk

Filling the dips at one seat nearly doubles the peaks at the seats around it,
from 1.7 to 3.1 dB. It also adds 2 to 8 dB to the energy that arrives more
than 200 ms late in the bass bands, which a listener hears as boom.

Cuts alone do neither. They also leave the overall deviation where it was,
because dips, not peaks, make up most of it. Capping boosts at 3 dB keeps
half the benefit and adds no peaks.

### The bass is not minimum phase

A minimum-phase response can be inverted exactly by an ordinary equalizer, in
time as well as in level. The claim is that room modes behave this way, so
flattening a mode's peak also stops its ringing.

Below 50 Hz, about half the seats are minimum phase. From 50 to 200 Hz, most
seats depart from it at one or two frequencies, and above 200 Hz every seat
does at several.

Flattening the level did not shorten the decay in any band. An exact inverse
at the seat cut the late energy in some bands and raised it in others. Half a
metre away, it raised the late energy by up to 11 dB. Only narrow cuts
helped, and mainly at the room's 63 Hz mode, by 3 dB.

### Average a few nearby seats

A correction designed from the mean of the seats within half a metre left
3.9 dB of deviation over the surrounding metre. A correction from one seat
left 4.5 dB. Averaging the whole room was worse than either, at 5.4 dB.

### The direct sound

The direct sound is what reaches the listener before any reflection. Toole
holds that it governs what we hear above the bass, and that equalizing the
room curve, which includes the reflections, can spoil it.

In the second room, the direct sound can be separated from 2 kHz up.
Flattening the room curve at a third of an octave also flattened the direct
sound, from 3.0 to 1.1 dB, at the corrected seat and elsewhere. But that room
is dry and its speaker uneven, so its room curve mostly is the speaker.
Toole's warning concerns a good speaker in a reflective room, and neither
dataset offers one.

### porc itself

porc's parallel filter, with 12 poles per octave from 20 to 300 Hz, follows a
bass-only correction curve to within 0.3 dB. The method is sound. The
question is what to ask of it.

## What porc does about it

porc 0.3 follows these findings by default:

- It corrects below 250 Hz. `--limit` moves that frequency, and
  `--full-range` removes it.
- It caps boosts at 3 dB. `--max-boost` changes the cap.
- It accepts several measurements and corrects their average.
- Above the bass its poles sit about half an octave apart, so a full-range
  correction is a broad one there.

## Limits

- The study covers two rooms, each with one source.
- The bass room is a listening room with its absorbers removed. It rings for
  about a second at 50 Hz, longer than a furnished room would.
- The bass source is a woofer on the floor, not a full-range speaker at ear
  height.
- The second room's speaker has too little output below 100 Hz to say
  anything about bass, and its grid spans only a metre.
- The corrections are ideal gain curves. Real filters do slightly worse.
- Deviation from a smooth target is a physical measure, not a perceptual one.

## References

The claims tested here come from:

- F. E. Toole, *Sound Reproduction: The Acoustics and Psychoacoustics of
  Loudspeakers and Rooms*, 3rd ed., Routledge, 2017.
- F. E. Toole, "The Measurement and Calibration of Sound Reproducing
  Systems," *Journal of the Audio Engineering Society* 63, no. 7/8, 2015.

The study leaves the perceptual question to others. The best-known blind
comparison of room correction products is:

- S. E. Olive, J. Jackson, A. Devantier, D. Hunt, and S. Hess, "The
  Subjective and Objective Evaluation of Room Correction Products," AES 127th
  Convention, 2009.

## Reproducing

Fetch the listening-room measurements, about 1 GB, into
`~/.cache/porc-isobel`:

    python study/fetch_isobel.py

Download `S1-M3969_npy.zip`, also about 1 GB, from
https://zenodo.org/records/10852693 into `~/.cache/porc-meshrir`, or point
`$PORC_MESHRIR` at it. Then run the study:

    python study/run.py

## Data

Both datasets are licensed CC BY 4.0. Neither is redistributed here.

- M. S. Kristoffersen, M. B. Møller, P. Martínez-Nuevo, and J. Østergaard,
  "Deep Sound Field Reconstruction in Real Rooms: Introducing the ISOBEL
  Sound Field Dataset," 2021. doi:10.5281/zenodo.4501339. The study uses the
  listening room at a height of 1.3 m, with both source positions.
- S. Koyama, T. Nishida, K. Kimura, T. Abe, N. Ueno, and J. Brunnström,
  "MeshRIR: A Dataset of Room Impulse Responses on Meshed Grid Points for
  Evaluating Sound Field Analysis and Synthesis Methods," IEEE WASPAA, 2021.
  doi:10.5281/zenodo.5002817. The study uses the middle plane of S1-M3969.
