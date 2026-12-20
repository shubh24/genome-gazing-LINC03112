"""Count each read pair once per region. Test both orientations."""
from pathlib import Path
import csv,hashlib,json,sys,collections
root=Path(__file__).resolve().parent
g=(root/'../mouse/window.txt').read_text().strip()
assert len(g)==8000
def rc(seq):return seq.translate(str.maketrans('ACGT','TGCA'))[::-1]
meta={r['run_accession']:r for r in csv.DictReader(open(root/'runs.tsv'),delimiter='\t')}
target=g[3000:3129]
def words(s,k):return {s[j:j+k] for j in range(len(s)-k+1)}
def group(run):
    i=int(run[3:])
    if 23025030<=i<=23025033:return 'Kdm2b_neurosphere'
    if 23025034<=i<=23025039:return 'Kdm2b_hippocampus'
    if 24219241<=i<=24219244:return 'Rnf2_hippocampus'
    if 24219245<=i<=24219248:return 'Kdm2b_cortex'
    raise ValueError(run)
def junction(a,b):return g[3000+a-12:3000+a]+g[3000+b:3000+b+12]
joins=[junction(172,x) for x in (772,776)]+[junction(895,1078)]
first21=[g[3151:3172]+g[b:b+21] for b in (3772,3776)]
assert all(t not in g and rc(t) not in g for t in joins+first21)
for w in first21:
    for arm in (w[:21], w[21:]):
        assert g.count(arm)==1 and rc(arm) not in g and len(set(arm))>=3
regions={'A30':target,'middle':g[3776:3895],'late':g[4100:4229],'upstream':g[2700:2829],'intron':g[3250:3379]}
index=collections.defaultdict(set)
for lab,t in regions.items():
    for w in words(t,30):
        assert any(len(set(w[i:i+21]))>=3 for i in range(10))
        index[w].add(lab);index[rc(w)].add(lab)
def measure(s):
    h=len(s)//2
    mates=(s[:h],s[h:])
    labs=set()
    for t in mates:
        for j in range(h-29):
            labs.update(index.get(t[j:j+30],()))
    both=(*mates,rc(mates[0]),rc(mates[1]))
    for j,w in enumerate(joins):
        if any(w in t for t in both):labs.add('join1' if j<2 else 'join2')
    if any(w in t for t in both for w in first21):labs.add('first21')
    mask=0
    if 'A30' in labs:
        for t in both:
            for j in range(h-29):
                p=target.find(t[j:j+30])
                if p>=0:mask|=((1<<30)-1)<<p
        for k in [40,60,90,129]:
            if any(t[i:i+k] in target for t in both for i in range(len(t)-k+1)):labs.add('A'+str(k))
        if labs & {'join1','join2'}:labs.add('A_join')
        if 'first21' in labs:
            labs.add('A_first21')
            if 'A129' in labs:labs.add('A129_first21')
        if labs & {'middle','late'}:labs.add('A_downstream')
    return labs,mask
def analyze(folder,run):
    stats=json.loads((folder/(run+'.stats.json')).read_text())
    p=folder/(run+'.pairs')
    assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()==stats['pairfile_sha256']
    r=meta[run];n=int(r['read_count'])
    assert stats['pairs']==n and stats['run']==run
    counter=collections.Counter();mask=0;last=0;distinct=set()
    for l in p.open():
        num,_,s=l.split()
        assert last<int(num)<=n and len(s)==300
        last=int(num)
        labs,m=measure(s)
        counter.update(labs);mask|=m
        if 'A30' in labs:distinct.add(s)
    assert sum(1 for l in p.open())==stats['candidates']
    return dict(group=group(run),condition='control' if 'ctrl' in r['sample_title'].lower() else 'mutant',run=run,pairs=n,
            **{k:counter[k] for k in 'A30 A40 A60 A90 A129 A_join A_downstream join1 join2 middle late upstream intron first21 A_first21 A129_first21'.split()},
            distinct=len(distinct),covered=mask.bit_count(),per100M=round(1e8*counter['A30']/n,4),candidates=stats['candidates'],pairfile_sha256=stats['pairfile_sha256'])
if __name__=='__main__':
    rows=[analyze(Path(d),f.name.split('.')[0]) for d in sys.argv[1:] for f in sorted(Path(d).glob('SRR*.stats.json'))]
    assert rows and len({x['run'] for x in rows})==len(rows)
    w=csv.DictWriter(sys.stdout,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
