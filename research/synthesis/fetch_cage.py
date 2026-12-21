import json, re, subprocess, time, sys
from pathlib import Path

root = Path(sys.argv[1])
root.mkdir(parents=True, exist_ok=True)
api = 'https://api.genome.ucsc.edu/'
def get(name, endpoint):
    p = root / (name + '.json')
    if not p.exists():
        buf = subprocess.check_output(['curl','-sSL','--retry','2','--max-time','40',api+endpoint])
        err = json.loads(buf).get('error','')
        if err and not (name.endswith('Y') and err.startswith('can not find specified chrom=chrY in bigWig')):
            raise ValueError(name, err[:80])
        p.write_bytes(buf)
        time.sleep(.18)
    return json.loads(p.read_text())

def fetch(name,track,ch,start,end):
    return get(name, f'getData/track?genome=hg38;track={track};chrom=chr{ch};start={start};end={end}')

def fetch_all():
    atlas = get('list','list/tracks?genome=hg38')['hg38']
    tracks = atlas['TSS_activity_TPM']
    assert tracks['dataVersion'] == 'FANTOM5 reprocessed7'
    samples = [k for k,v in tracks.items() if isinstance(v,dict)
               and 'differentiation to neuron' in v['longLabel'].lower() and k.endswith('_rev')]
    assert len(samples) == 48
    for ch in 'XY':
        fetch('robustPeaks'+ch,'robustPeaks',ch,2583000,2585100)
        fetch('robustPeaks'+ch+'alt','robustPeaks',ch,2608200,2609900)
        fetch('TotalCounts_Rev'+ch,'TotalCounts_Rev',ch,2583000,2585100)
    for k in samples:
        code = re.search(r'CNhs[0-9]+', k)[0]
        for ch in 'XY':
            fetch(code+ch,k,ch,2583000,2609900)
            key = k.replace('_tpm_rev','_ctss_rev')
            assert key in atlas['TSS_activity_read_counts']
            fetch('reads'+code+ch,key,ch,2583000,2609900)
    print('Checked 48 sample tracks on X and Y.')

if __name__ == '__main__':
    fetch_all()
