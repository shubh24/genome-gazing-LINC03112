"""Local follow-up marker check. Run after sites.py."""
from sites import Path,sys,read,output,read2bit,translated,rc
from collections import defaultdict
import gzip,hashlib

def protein(path):
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('>sp|Q8N5I4|DHRSX_HUMAN '):
                s=''
                for p in f:
                    if p.startswith('>'):break
                    s+=p.strip()
                return s
    raise ValueError('Missing reviewed DHRSX sequence')

def marker_scan(label,ch,aa,direction,lo,hi,dna):
    # Exact residue words can identify possible regions in unspliced genomic DNA.
    counts=defaultdict(set)
    for i in range(len(aa)-6):
        counts[aa[i:i+7]].add(i+1)
    hits=[]
    for strand,x in [('+',dna),('-',rc(dna))]:
        for shift in range(3):
            chain=translated(x[shift:])
            for k in range(len(chain)-6):
                w=chain[k:k+7]
                if w not in counts:continue
                start=lo+3*k+shift if strand=='+' else hi-3*k-shift-20
                for p in sorted(counts[w]):hits.append([label,ch,start,start+20,strand,p,w])
    return hits

def main(work,human,ref):
    aa=protein(ref)
    assert len(aa)>300
    totals=[]
    for db in ('lamp','hag','human'):
        query={r['chrom']:r for r in read('hits.csv') if r['assembly']==db and r['chrom']!='chrY'}
        path=human if db=='human' else work/f'{db}.2bit'
        for ch,seq in read2bit(path,query):
            r=query[ch]
            lo=int(r['low126'])-400000
            hi=int(r['high126'])+400000
            assert 0<lo<hi<=len(seq)
            x=seq[lo-1:hi].decode()
            hits=marker_scan(db,ch,aa,r['strand'],lo,hi,x)
            totals.append([db,ch,lo,hi,x.count('N'),len(hits),len(set(r[-2] for r in hits)),
                           len(set(i for r in hits for i in range(r[-2],r[-2]+7))),len(aa),
                           hashlib.sha256(x.encode()).hexdigest()])
    output('local.csv','assembly chrom low1 high1 unavailable_bases hits distinct_DHRSX_starts DHRSX_residues DHRSX_length window_sha256',totals)
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
