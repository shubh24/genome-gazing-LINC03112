"""Look at the peaks behind seven possible masses after the gel check."""

import base64
import re
import sys
import zlib
import struct
from pathlib import Path
from summarize import put
from prepare import HERE

sys.path.insert(0, str(HERE / "../aneurons"))
import model


def decode(block):
    assert block.count(b"MS:1000523") == block.count(b"MS:1000574") == 2
    arrays = []
    for data in re.findall(rb"<binary>([^<]+)</binary>", block):
        decoded = zlib.decompress(base64.b64decode(data))
        arrays.append(struct.unpack("<" + "d" * (len(decoded) // 8), decoded))
    assert len(arrays) == 2 and len(arrays[0]) == len(arrays[1])
    return sorted(sorted(zip(*arrays), key=lambda t: -t[1])[:50])


def analyze(work):
    model.MASS["C"] = 103.009185 + 71.037114
    seq = "DVDCDHGI"
    ref = model.neutral(seq, 0)
    found = []
    run = "NGN2_87922"
    with (work / (run + ".mzML")).open("rb") as f:
        lines = []
        for line in f:
            if b"<spectrum " in line:
                lines = []
            if b"</spectrum>" not in line:
                lines.append(line)
                continue
            block = b"".join(lines)
            scan = int(re.search(rb"scan=(\d+)", block)[1])
            mz, z = [
                float(re.search(rb"MS:" + code + rb'" value="([^"]+)"', block)[1])
                for code in (b"1000744", b"1000041")
            ]
            mass = (mz - model.PROTON) * z
            for isotope in range(3):
                ppm = (mass - ref - model.ISOTOPE * isotope) * 1e6 / ref
                if abs(ppm) > 20:
                    continue
                v = model.score(seq, 0, int(z), decode(block))
                found.append(
                    [
                        run,
                        scan,
                        int(z),
                        isotope,
                        round(ppm, 3),
                        v.cuts,
                        round(v.fraction, 5),
                        int(model.passes(len(seq), v)),
                    ]
                )
    assert len(found) == 7
    put("tail.csv", found, "run scan charge isotope ppm cuts intensity passed")


if __name__ == "__main__":
    analyze(Path(sys.argv[1]))
