"""Look up public gene locations to select nonprimate windows."""
import os, json, subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
work = Path(os.environ['WORK'])
names = 'bos_taurus equus_caballus felis_catus sus_scrofa ovis_aries capra_hircus oryctolagus_cuniculus mustela_putorius_furo cavia_porcellus myotis_lucifugus canis_lupus_familiaris loxodonta_africana alpaca ailuropoda_melanoleuca'.split()

def ens(s):
    file = work / (s + '.ens.json')
    url = f'https://rest.ensembl.org/lookup/symbol/{s}/DHRSX?content-type=application/json'
    if not file.exists():
        p = subprocess.run(['curl', '-sSL', '--connect-timeout', '5', '--max-time', '12', url], capture_output=True)
        if p.returncode:
            print(s, p.stderr[:110])
            return
        file.write_bytes(p.stdout)
    try:
        r = json.loads(file.read_text())
    except Exception:
        print(s, 'bad format')
        return
    print(s, *[r.get(x) for x in ['assembly_name', 'seq_region_name', 'start', 'end', 'strand', 'error']], flush=True)
if __name__ == '__main__':
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(ens, names))
