"""Optional small-request fallback for intermittent PRIDE transfers."""

import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from convert import members
from fetch import BASE, verified


def complete(work, group, name):
    record = members(work, group)[name]
    target = work / name
    if verified(target, record):
        return
    size = record["fileSizeBytes"]
    start = target.stat().st_size
    assert 0 < size - start <= 10000000, "Use fetch.py for large transfers."
    prefix = target.read_bytes()[:start]
    stride = 128 * 1024

    def get(offset):
        if verified(target, record):
            return b""
        stop = min(offset + stride, size) - 1
        data = b""
        for attempt in range(12):
            if verified(target, record):
                return b""
            left = offset + len(data)
            if left > stop:
                break
            r = subprocess.run(
                [
                    "curl",
                    "-fsSL",
                    "--range",
                    f"{left}-{stop}",
                    "--connect-timeout",
                    "8",
                    "--max-time",
                    "14",
                    BASE + name,
                ],
                check=False,
                stdout=subprocess.PIPE,
            )
            assert len(r.stdout) <= stop - left + 1
            data += r.stdout
        assert len(data) == stop - offset + 1
        print(name, offset, len(data), flush=True)
        return data

    with ThreadPoolExecutor(3) as pool:
        chunks = list(pool.map(get, range(start, size, stride)))
    if not verified(target, record):
        temp = target.with_suffix(".rebuild")
        temp.write_bytes(prefix + b"".join(chunks))
        assert verified(temp, record)
        temp.replace(target)
    assert verified(target, record)


if __name__ == "__main__":
    complete(Path(sys.argv[1]), sys.argv[2], sys.argv[3])
