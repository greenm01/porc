# PORC study: loaders for the two measured datasets.
# SPDX-License-Identifier: BSD-3-Clause
"""Room impulse responses on microphone grids.

ISOBEL: a 4.14 x 7.80 x 2.78 m listening room, a 10-inch woofer, and a 32 x 32
grid over the whole floor at 1.3 m height (fetch it with fetch_isobel.py).
MeshRIR S1-M3969: a 7.0 x 6.4 x 2.7 m room, a bookshelf speaker 2.5 m away,
and a 5 cm grid over 1 x 1 m (download S1-M3969_npy.zip from Zenodo).
Both are CC BY 4.0; see README.md for credits.
"""

import io
import os
import zipfile

import numpy as np

FS = 48000
ISOBEL_DIR = os.environ.get("PORC_ISOBEL", os.path.expanduser("~/.cache/porc-isobel"))
MESHRIR_ZIP = os.environ.get(
    "PORC_MESHRIR", os.path.expanduser("~/.cache/porc-meshrir/S1-M3969_npy.zip")
)
ISOBEL_ROOM = (4.14, 7.80)
ISOBEL_SOURCES = {1: (0.17, 7.53), 2: (1.42, 2.08)}


def isobel(source):
    """Responses, seat positions (m) and the interior-seat mask for one woofer.

    Interior seats are at least 0.8 m from the side walls, 1 m from the end
    walls and 1.5 m from the woofer: where someone might sit.
    """
    irs = np.load(f"{ISOBEL_DIR}/listening_h130_source{source}_irs.npy").astype(float)
    idx = np.load(f"{ISOBEL_DIR}/listening_h130_source{source}_idx.npy")
    width, length = ISOBEL_ROOM
    pos = np.c_[(idx[:, 0] - 1) * width / 31, (idx[:, 1] - 1) * length / 31]
    sx, sy = ISOBEL_SOURCES[source]
    interior = (
        (pos[:, 0] > 0.8) & (pos[:, 0] < width - 0.8)
        & (pos[:, 1] > 1.0) & (pos[:, 1] < length - 1.0)
        & (np.hypot(pos[:, 0] - sx, pos[:, 1] - sy) > 1.5)
    )
    return irs, pos, interior


def meshrir_plane():
    """Responses and positions (m) of the 441 points at the grid's mid height.

    Each response is cut to start 4 ms before the earliest direct sound.
    """
    with zipfile.ZipFile(MESHRIR_ZIP) as archive:
        def member(name):
            return np.load(io.BytesIO(archive.read("S1-M3969_npy/" + name)), allow_pickle=False)

        pos = member("pos_mic.npy")
        plane = np.flatnonzero(np.abs(pos[:, 2]) < 1e-6)
        irs = np.stack([member(f"ir_{i}.npy")[0] for i in plane])
    start = np.argmax(np.abs(irs), axis=1).min() - int(0.004 * FS)
    return irs[:, start : start + 24000], pos[plane, :2]
