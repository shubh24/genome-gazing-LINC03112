"""Select E102 form 18, fetch public spectra and preserve the original comparison."""
import bisect
import csv
import hashlib
import http.client
import json
import math
import subprocess
import sys
import threading
import time
import zlib
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote

from ranges import ROOT, SIZE, WIDTH
from proxi import select
from scan import H, canon

BASE = ROOT.parent / "afractions"
HOST = "www.ebi.ac.uk"
POOL = threading.local()


def lines(folder):
    inflater = zlib.decompressobj(-15)
    checksum = hashlib.sha256()
    leftover = b""
    for start in range(0, SIZE, WIDTH):
        part = folder / f"block_{start}"
        begin = time.monotonic()
        while not part.exists() or part.stat().st_size != min(SIZE-start, WIDTH):
            if time.monotonic()-begin > 1200:
                raise RuntimeError(f"Missing block {start}")
            time.sleep(2)
        body = inflater.decompress(part.read_bytes())
        checksum.update(body)
        rows = (leftover + body).split(b"\n")
        leftover = rows.pop()
        yield from rows
        print("Read",start,flush=True)
    assert not leftover and inflater.eof
    assert checksum.hexdigest() in (BASE / "source.csv").read_text()


def decode(payload, usi):
    spectrum, = json.loads(payload)
    assert spectrum['usi'] == usi and spectrum['status'] == "READABLE"
    assert len(spectrum['mzs']) == len(spectrum['intensities']) > 0
    return spectrum


def usi_of(run, scan):
    return f"mzspec:PXD027456:{run}:scan:{scan}"


def cache_file(p, usi):
    return p / "cache" / (hashlib.sha256(usi.encode()).hexdigest() + ".json")


def retrieve(p, usi):
    output = cache_file(p, usi)
    if output.is_file():
        decode(output.read_bytes(), usi)
        return True
    path = "/pride/proxi/archive/v0.1/spectra?usi=" + quote(usi) + "&resultType=full"
    for attempt in range(3):
        try:
            if attempt < 2:
                if getattr(POOL,"connection",None) is None:
                    POOL.connection = http.client.HTTPSConnection(HOST, timeout=45)
                POOL.connection.request("GET",path,headers={"Accept":"application/json"})
                reply=POOL.connection.getresponse()
                body=reply.read(500001)
                assert reply.status==200 and len(body)<=500000
            else:
                args=["curl","-fsSL","--connect-timeout","10","--max-time","70","--max-filesize","500000"]
                body=subprocess.run([*args,"https://"+HOST+path],check=True,capture_output=True).stdout
            decode(body, usi)
            output.write_bytes(body)
            print("Retrieved", attempt+1, flush=True)
            return True
        except (OSError,ValueError,AssertionError,http.client.HTTPException,subprocess.SubprocessError,KeyError,TypeError) as exc:
            if getattr(POOL,"connection",None):
                POOL.connection.close()
                POOL.connection=None
            print("Retry",attempt+1,type(exc).__name__,flush=True)
            time.sleep(attempt+1)
    return False


def make_jobs(p, pool):
    raw={Path(k["fileName"]).stem.encode() for k in json.load(open(p/"files.json")) if k["fileName"].endswith(".raw")}
    forms=list(csv.DictReader(open(BASE/"forms.csv")))
    masses=[float(f["neutral_Da"]) for f in forms]
    assert sorted(masses)==masses and len(forms)==36
    stream=lines(p)
    labels=next(stream).decode().split("\t")
    print("Columns",labels,flush=True)
    rawcol,number,charge,mz,mass,seq,mod=[labels.index(x) for x in ["Raw file","Scan number","Charge","m/z","Mass","Sequence","Modifications"]]
    rt=next((j for j,label in enumerate(labels) if label.lower().startswith("retention time")),None)
    run_names={}
    hits={}
    rows=[]
    pending=[]
    for line in stream:
        fields=line.split(b"\t")
        name=fields[rawcol]
        if name not in run_names:
            if name.endswith(b" (1)"):
                run_names[name]=None
            else:
                token,=[k for k in raw if name.endswith(k)]
                run_names[name]=token.decode()
                hits[token.decode()]=[]
        key=run_names[name]
        if key is None:continue
        z=int(fields[charge])
        m=float(fields[mass])
        if z<=0 or not math.isfinite(m):continue
        i=bisect.bisect_left(masses,m/1.000005)
        while i<len(masses) and masses[i]<=m/.999995:
            assert abs((float(fields[mz])-H)*z-m)<.0001
            form=forms[i]
            ppm=(m/masses[i]-1)*1e6
            observed=fields[seq].strip().decode()
            annotation=fields[mod].strip().decode()
            same=(canon(observed)==canon(form["sequence"]) and
                  ("Oxidation" in annotation)==bool(int(form["oxidized"])) and
                  ("Acetyl" in annotation)==bool(int(form["acetylated"])))
            status="same" if same else ("other" if observed else "unassigned")
            scan=int(fields[number])
            hits[key].append([scan,z,m,i,form["target"],ppm,0,status,observed])
            if i==18:
                usi=usi_of(key,scan)
                pending.append(pool.submit(retrieve,p,usi))
                group={"EITALAPSTMK":"actin","ELLAVPDNYK":"ELLAVPDNYK","":"unassigned"}[observed]
                rows.append({"key":key,"scan":scan,"z":z,"mass":m,"ppm":ppm,"fraction":int(key[-1]),
                             "class":group,"peptide":observed,"rt":float(fields[rt]) if rt is not None else None})
            i+=1
    assert len(hits)==70 and len(run_names)==71
    assert len({(r["key"],r["scan"]) for r in rows})==len(rows)==299
    assert Counter(r["class"] for r in rows)=={"actin":183,"ELLAVPDNYK":54,"unassigned":62}
    (p/"run_hits.json").write_text(json.dumps(hits))
    old={(r[1],r[2]):j for j,r in enumerate(select(p)) if r[0]<=3 and r[5]==18}
    assert len(old)==29
    rows.sort(key=lambda r:(r["key"],r["scan"]))
    for idx,r in enumerate(rows):
        r.update(index=idx,e102=old.get((r["key"],r["scan"]),""))
    assert sum(r["e102"]!="" for r in rows)==29
    manifest=p/"jobs.tmp"
    manifest.write_text(json.dumps(rows))
    manifest.replace(p/"jobs.json")
    print("Manifest ready",len(rows),flush=True)
    return rows,pending


def publish(p,rows):
    for r in rows:
        usi=usi_of(r["key"],r["scan"])
        source=cache_file(p,usi)
        dest=p/"proxi"/f'{r["index"]:03d}.json'
        if source.exists() and not dest.exists():
            decode(source.read_bytes(),usi)
            dest.hardlink_to(source)


def run(p,threads):
    (p/"cache").mkdir(exist_ok=True)
    (p/"proxi").mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=threads) as pool:
        rows,pending=make_jobs(p,pool)
        while any(not f.done() for f in pending):
            publish(p,rows)
            time.sleep(1)
        publish(p,rows)
        print("Retrieved",sum(f.result() for f in pending),"of",len(rows),flush=True)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 6)
