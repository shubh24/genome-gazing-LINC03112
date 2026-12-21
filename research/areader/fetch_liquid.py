"""Retrieve just the one E102 liquid control, or verify an existing file."""

import hashlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "afractions"))
from pair import choose
from fetch import get


def run(work):
    work.mkdir(parents=True, exist_ok=True)
    row = choose(work)[1]
    assert row["checksum"] == "ed6deaf60400a45eb70cae3ef4b8c568564f602e"
    dst = work / "F7.raw"
    expected = row["fileSizeBytes"]
    if not dst.is_file():
        url = next(
            item["value"]
            for item in row["publicFileLocations"]
            if item["name"] == "FTP Protocol"
        )
        url = url.replace("ftp://", "https://")
        frag = work / "liquid.part"
        block = 8_000_000
        with frag.open("ab") as h:
            for i in range(frag.stat().st_size, expected, block):
                end = min(i + block, expected)
                part = work / f"bytes_{i}"
                get(url, part, i, end)
                h.write(part.read_bytes())
                h.flush()
                part.unlink()
        with frag.open("rb") as h:
            if hashlib.file_digest(h, "sha1").hexdigest() != row["checksum"]:
                raise ValueError("Checksum mismatch in liquid.part")
        frag.rename(dst)
    assert dst.stat().st_size == expected
    with dst.open("rb") as h:
        assert hashlib.file_digest(h, "sha1").hexdigest() == row["checksum"]
    print("F7 verified")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
