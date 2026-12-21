"""Retrieve public references and MaxQuant tables in scratch space."""

import concurrent.futures
import struct
import subprocess
import sys
import time
import zipfile
import zlib
from pathlib import Path

URL = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2023/07/PXD041543/search_1_6_14_0.zip"
PROT = "https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=true&query=proteome%3AUP000005640%20AND%20reviewed%3Atrue&includeIsoform=true"
SHORT = "https://rest.uniprot.org/uniprotkb/stream?format=tsv&compressed=true&fields=accession,gene_primary,length,protein_existence,ft_transmem,cc_subcellular_location,sequence&query=%28proteome%3AUP000005640%29%20AND%20%28reviewed%3Atrue%29%20AND%20%28length%3A%5B30%20TO%2090%5D%29"
GN = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_21/gencode.v21.pc_translations.fa.gz"


def get(path, link):
    if path.exists():
        return
    target = path.with_suffix(path.suffix + ".download")
    subprocess.run(
        [
            "curl",
            "-fsSL",
            "--retry",
            "3",
            "--retry-all-errors",
            "--max-time",
            "120",
            link,
            "-o",
            target,
        ],
        check=True,
    )
    target.replace(path)


def part(path, link, start, n):
    for i in range(12):
        have = path.stat().st_size if path.exists() else 0
        if have == n:
            return
        assert have < n
        result = subprocess.run(
            [
                "curl",
                "-fsSL",
                "--max-time",
                "36",
                "--max-filesize",
                str(n - have),
                "-r",
                f"{start + have}-{start + n - 1}",
                link,
            ],
            capture_output=True,
        )
        if len(result.stdout) <= n - have and result.returncode in (0, 18, 28):
            with path.open("ab") as f:
                f.write(result.stdout)
        if result.returncode != 0:
            time.sleep(0.5)
    assert path.stat().st_size == n


def download(root):
    root.mkdir(parents=True, exist_ok=True)
    start = 3433164430
    part(root / "tail", URL, start, 65536)
    with zipfile.ZipFile(root / "tail") as z:
        f = z.getinfo("search_1_6_14_0/peptides.txt")
        for name in ("parameters.txt", "summary.txt"):
            item = z.getinfo(f"search_1_6_14_0/{name}")
            path = root / (name + ".part")
            part(path, URL, start + item.header_offset, item.compress_size + 160)
            d = path.read_bytes()
            offset = 30 + sum(struct.unpack("<HH", d[26:30]))
            raw = zlib.decompress(d[offset : offset + item.compress_size], -15)
            assert len(raw) == item.file_size and zlib.crc32(raw) == item.CRC
            (root / name).write_bytes(raw)
    pos = start + f.header_offset
    assert pos == 3394539816 and f.compress_size == 26242860

    def fetch(i):
        p = root / f"block{i}"
        part(p, URL, pos + i, min(2000000, f.compress_size + 1024 - i))
        print(i, p.stat().st_size, flush=True)
        return p.read_bytes()

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        data = b"".join(pool.map(fetch, range(0, f.compress_size + 1024, 2000000)))
    off = 30 + sum(struct.unpack("<HH", data[26:30]))
    dec = zlib.decompress(data[off : off + f.compress_size], -15)
    assert len(dec) == f.file_size and zlib.crc32(dec) == f.CRC
    (root / "peptides.txt").write_bytes(dec)
    for path, link in [
        ("short.tsv.gz", SHORT),
        ("human.fasta.gz", PROT),
        ("gencode.fa.gz", GN),
    ]:
        get(root / path, link)


def scan_paths(root):
    with zipfile.ZipFile(root / "tail") as z:
        item = z.getinfo("search_1_6_14_0/msmsScans.txt")
    pos = 3433164430 + item.header_offset
    assert pos == 2520660680 and item.compress_size == 654060064
    # Name and extra fields in the local ZIP header.
    size = item.compress_size + 1024
    return [
        (root / f"scan{i}", URL, pos + i, min(8000000, size - i))
        for i in range(0, size, 8000000)
    ]


def download_scans(root):
    def fetch(args):
        part(*args)
        print(args[0].name, args[-1], flush=True)

    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        list(pool.map(fetch, scan_paths(root)))


if __name__ == "__main__":
    root = Path(sys.argv[1])
    download(root)
    if "--scans" in sys.argv:
        download_scans(root)
