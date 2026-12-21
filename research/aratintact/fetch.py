"""Retrieve the rat reference and verified public study files. Python 3.11+."""

import hashlib
import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

BASE = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2017/11/PXD005424/"
INDEX = "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD005424/files?size=200"
DNA = "https://api.genome.ucsc.edu/getData/sequence?genome=rn7;chrom=chr20;start=54422979;end=54423565"
PARSER = "https://github.com/CompOmics/ThermoRawFileParser/releases/download/v.2.0.0-dev/ThermoRawFileParser-v.2.0.0-dev-osx-arm64.zip"
RUNTIME = "https://builds.dotnet.microsoft.com/dotnet/Runtime/8.0.28/dotnet-runtime-8.0.28-osx-arm64.tar.gz"


def digest(path, alg="sha1"):
    with path.open("rb") as f:
        return hashlib.file_digest(f, alg).hexdigest()


def small(root):
    def one(job):
        name, url, alg, expected = job
        p = root / name
        if not p.exists() or (expected and digest(p, alg) != expected):
            subprocess.run(
                [
                    "curl",
                    "-fsSL",
                    "--max-time",
                    "150",
                    "--retry",
                    "5",
                    "--retry-all-errors",
                    url,
                    "-o",
                    p,
                ],
                check=True,
            )
        if expected:
            assert digest(p, alg) == expected, name
        print(name, p.stat().st_size, digest(p, alg), flush=True)

    jobs = [
        ("PXD005424.json", INDEX, "sha256", None),
        ("rn7.json", DNA, "sha256", None),
        (
            "Result_files.zip",
            BASE + "Result_files.zip",
            "sha1",
            "c4145df96613377be907d94e2acf8714387eb514",
        ),
        (
            "reader.zip",
            PARSER,
            "sha256",
            "6167aca5c4d44bbf35f986192bc249aba9760e138d13bba27791c2da591ac087",
        ),
        (
            "dotnet.tar.gz",
            RUNTIME,
            "sha512",
            "d7104e178f06c54d101a413f388ba700317fe8239c1a7f9565b26b96fe8e8134fde9cd113e192204e2ed4fb6312c6641219130f065ad55f129a427c1554c7e02",
        ),
    ]
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(one, jobs))


def raw(root, code):
    file = {"L": "LHi.raw", "P": "PHi-10uL.raw"}[code]
    (record,) = [
        x
        for x in json.loads((root / "PXD005424.json").read_text())
        if x["fileName"] == file
    ]
    out = root / file
    n = record["fileSizeBytes"]
    if out.exists() and out.stat().st_size == n:
        assert digest(out) == record["checksum"]
        return
    step = 8000000

    def part(offset):
        block = root / f"{code}.{offset}"
        target = min(n - offset, step)
        for i in range(15):
            have = block.stat().st_size if block.exists() else 0
            if have == target:
                return block
            assert have < target
            lo = offset + have
            hi = offset + min(target, have + 2000000 if i else target) - 1
            hdr = root / f"{code}.head.{offset}"
            res = subprocess.run(
                [
                    "curl",
                    "-fsSL",
                    "--max-time",
                    "80",
                    "--connect-timeout",
                    "15",
                    "--range",
                    f"{lo}-{hi}",
                    "--max-filesize",
                    str(hi - lo + 1),
                    "-D",
                    hdr,
                    BASE + file,
                ],
                capture_output=True,
            )
            if (
                res.stdout
                and f"content-range: bytes {lo}-{hi}/{n}" in hdr.read_text().lower()
            ):
                assert len(res.stdout) <= hi - lo + 1
                with block.open("ab") as f:
                    f.write(res.stdout)
                if block.stat().st_size == target:
                    print(f"got {code} {offset}", flush=True)
                    return block
            else:
                print(f"retry {lo} {res.returncode} {res.stderr[:80]}", flush=True)
                time.sleep(2)
        raise RuntimeError(offset)

    with ThreadPoolExecutor(5) as pool:
        parts = list(pool.map(part, range(0, n, step)))
    with out.open("wb") as f:
        for block in parts:
            f.write(block.read_bytes())
            block.unlink()
    assert out.stat().st_size == n and digest(out) == record["checksum"]
    print(out.name, n, record["checksum"], "verified")


if __name__ == "__main__":
    root = Path(sys.argv[1])
    root.mkdir(exist_ok=True, parents=True)
    if sys.argv[2] == "small":
        small(root)
    else:
        raw(root, sys.argv[2])
