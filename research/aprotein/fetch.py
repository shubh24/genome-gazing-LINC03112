"""Download the portion with MSV000093728. Save outside Git."""

import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

REV = "333b1d6d5ba66c84053be8c598f42caca053bf6a"
BASE = f"https://huggingface.co/datasets/TopRepo/Human/resolve/{REV}/"
URL = BASE + "toprepo_human_spectrum_anno_v1.2.0.msalign"
META = BASE + "toprepo_human_meta_table_v1.2.0.tsv"
KEY = b"DATASET_ID=MSV000093728"
CHUNK = 64000000


def request(url, dest, first, n):
    if dest.is_file() and dest.stat().st_size == n:
        return
    tmp = dest.with_suffix(".tmp")
    subprocess.run(
        [
            "curl",
            "-fsSL",
            "--retry",
            "3",
            "--max-time",
            "165",
            "--max-filesize",
            str(n),
            "--range",
            f"{first}-{first + n - 1}",
            "-o",
            str(tmp),
            url,
        ],
        check=True,
    )
    if tmp.stat().st_size != n:
        raise ValueError("Length mismatch")
    tmp.replace(dest)


def bounds(root):
    # Locate the study boundaries to within one chunk. Validate totals later.
    def has(i):
        p = root / f"probe{i}.txt"
        request(URL, p, i * CHUNK, 100000)
        return KEY in p.read_bytes()

    assert has(250)

    def locate(outside):
        inside = 250
        assert not has(outside)
        while abs(outside - inside) > 1:
            mid = (inside + outside) // 2
            if has(mid):
                inside = mid
            else:
                outside = mid
        return min(inside, outside)

    with ThreadPoolExecutor(max_workers=2) as pool:
        lo, hi = pool.map(locate, [125, 375])
    print("Chunk bounds", lo, hi, flush=True)
    (root / "limits.json").write_text(json.dumps([lo, hi]))
    return lo, hi


def get(root, lo, hi):
    def chunk(i):
        t = time.time()
        request(URL, root / f"{i}.msalign", i * CHUNK, CHUNK)
        print(i, round(time.time() - t, 1), flush=True)

    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(chunk, range(lo, hi + 1)))


if __name__ == "__main__":
    root = Path(sys.argv[1])
    root.mkdir(exist_ok=True, parents=True)
    request(META, root / "human.tsv", 0, 496058)
    if (root / "limits.json").exists():
        lo, hi = json.loads((root / "limits.json").read_text())
    else:
        lo, hi = bounds(root)
    assert hi - lo < 200
    get(root, lo, hi)
