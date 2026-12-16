# PORC study: fetch the part of the ISOBEL Sound Field Dataset the study uses.
# SPDX-License-Identifier: BSD-3-Clause
"""Download the listening room at 1.3 m height, both woofers (about 1 GB).

The dataset is one 39 GB zip on Zenodo (doi:10.5281/zenodo.4501339). The
files needed sit together inside it, so this reads the zip's index and then
fetches each block of files with a single ranged request.
"""

import io
import os
import re
import struct
import urllib.request
import zipfile
import zlib

import numpy as np
import scipy.io as sio

URL = "https://zenodo.org/api/records/4501339/files/ISOBEL_SF_Dataset.zip/content"
OUT = os.environ.get("PORC_ISOBEL", os.path.expanduser("~/.cache/porc-isobel"))


def fetch(start, end):
    request = urllib.request.Request(
        URL, headers={"Range": f"bytes={start}-{end - 1}", "User-Agent": "python-urllib"}
    )
    return urllib.request.urlopen(request, timeout=600).read()


class RemoteFile(io.RawIOBase):
    """Just enough of a file for zipfile to read the index over HTTP."""

    def __init__(self):
        head = urllib.request.Request(URL, method="HEAD", headers={"User-Agent": "python-urllib"})
        self.size = int(urllib.request.urlopen(head, timeout=60).headers["Content-Length"])
        self.pos = 0

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        self.pos = (0, self.pos, self.size)[whence] + offset
        return self.pos

    def readinto(self, buffer):
        count = min(len(buffer), self.size - self.pos)
        if count <= 0:
            return 0
        data = fetch(self.pos, self.pos + count)
        buffer[: len(data)] = data
        self.pos += len(data)
        return len(data)


def main():
    os.makedirs(OUT, exist_ok=True)
    index = zipfile.ZipFile(io.BufferedReader(RemoteFile(), buffer_size=1 << 20)).infolist()
    for source in (1, 2):
        folder = f"Listening Room/ListeningRoom_SoundField_IRs/source_{source}/h_130/"
        members = [m for m in index if m.filename.startswith(folder) and m.filename.endswith(".mat")]
        start = min(m.header_offset for m in members)
        end = max(m.header_offset + 30 + len(m.filename.encode()) + 256 + m.compress_size for m in members)
        print(f"source {source}: {len(members)} responses, {(end - start) / 1e6:.0f} MB")
        block = fetch(start, end)
        responses, grid = [], []
        for m in members:
            at = m.header_offset - start
            signature, method, name_len, extra_len = struct.unpack_from("<I4xH16xHH", block, at)
            assert signature == 0x04034B50, m.filename
            body = block[at + 30 + name_len + extra_len :][: m.compress_size]
            raw = zlib.decompress(body, -15) if method == 8 else body
            responses.append(sio.loadmat(io.BytesIO(raw))["ImpulseResponse"][:, 0].astype(np.float32))
            grid.append([int(v) for v in re.search(r"idxX_(\d+)_idxY_(\d+)", m.filename).groups()])
        np.save(f"{OUT}/listening_h130_source{source}_irs.npy", np.stack(responses))
        np.save(f"{OUT}/listening_h130_source{source}_idx.npy", np.array(grid))


if __name__ == "__main__":
    main()
