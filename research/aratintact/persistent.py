"""Optional transfer of public rat RAW files over persistent connections."""

import http.client
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from queue import Empty, Queue
from urllib.parse import urlsplit

from fetch import BASE, raw


def resume(p, code, workers, first=0, last=None):
    filename = {"L": "LHi.raw", "P": "PHi-10uL.raw"}[code]
    (rec,) = [
        x
        for x in json.loads((p / "PXD005424.json").read_text())
        if x["fileName"] == filename
    ]
    n = rec["fileSizeBytes"]
    if (p / filename).exists() and (p / filename).stat().st_size == n:
        raw(p, code)
        return
    url = urlsplit(BASE + filename)
    step = 8000000
    keys = list(range(0, n, step))[first:last]

    if not 1 <= workers <= 7:
        raise ValueError("Use one to seven workers")
    jobs = Queue()
    for idx in keys[::-1]:
        jobs.put(idx)

    def send(_):
        c = None
        while True:
            try:
                idx = jobs.get_nowait()
            except Empty:
                break
            block = p / f"{code}.{idx}"
            size = min(step, n - idx)
            attempts = 0
            while True:
                have = block.stat().st_size if block.exists() else 0
                if have == size:
                    break
                assert have < size
                lo = idx + have
                hi = idx + size - 1
                if attempts > 1:
                    hi = min(hi, lo + 999999)
                t = time.monotonic()
                try:
                    if c is None:
                        c = http.client.HTTPSConnection(url.netloc, timeout=19)
                    c.request("GET", url.path, headers={"Range": f"bytes={lo}-{hi}"})
                    reply = c.getresponse()
                    if (
                        reply.status != 206
                        or reply.getheader("content-range", "").lower()
                        != f"bytes {lo}-{hi}/{n}"
                    ):
                        raise ValueError("bad range")
                    with block.open("ab") as f:
                        while x := reply.read(32768):
                            assert have + len(x) <= size
                            f.write(x)
                            have += len(x)
                    if have != hi - idx + 1:
                        raise ValueError("truncated")
                    if have < size:
                        attempts = 0
                        continue
                    print("done", idx, round(time.monotonic() - t, 1), flush=True)
                except (ValueError, OSError, http.client.HTTPException) as e:
                    print(
                        "retry",
                        idx,
                        have,
                        type(e).__name__,
                        round(time.monotonic() - t, 1),
                        flush=True,
                    )
                    if c:
                        c.close()
                    c = None
                    attempts += 1
                    if attempts >= 12:
                        break
                    time.sleep(min(attempts, 5))
        if c:
            c.close()

    with ThreadPoolExecutor(workers) as pool:
        list(pool.map(send, range(workers)))
    if first == 0 and last is None:
        raw(p, code)


if __name__ == "__main__":
    resume(Path(sys.argv[1]), sys.argv[2], *map(int, sys.argv[3:]))
