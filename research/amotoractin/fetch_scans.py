"""Get just the MaxQuant compressed scan list and summary for E106."""

import struct
import sys
import zipfile
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "aneuralfractions"))
from fetch import URL, part, scan_paths


def fetch(p, n=42):
    p.mkdir(parents=True, exist_ok=True)
    start = 3433164430
    part(p / "tail", URL, start, 65536)
    with zipfile.ZipFile(p / "tail") as jar:
        member = jar.getinfo("search_1_6_14_0/summary.txt")
        path = p / "summary.part"
        part(path, URL, start + member.header_offset, member.compress_size + 160)
        data = path.read_bytes()
        offset = 30 + sum(struct.unpack("<HH", data[26:30]))
        raw = zlib.decompress(data[offset : offset + member.compress_size], -15)
        assert len(raw) == member.file_size and zlib.crc32(raw) == member.CRC
        (p / "summary.txt").write_bytes(raw)

    def job(args):
        part(*args)
        print(args[0].name, flush=True)

    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(job, scan_paths(p)[:n]))


if __name__ == "__main__":
    fetch(Path(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 42)
