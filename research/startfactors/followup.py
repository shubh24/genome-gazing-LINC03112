"""After the primary screen, check MXI1 across every time course in FANTOM5."""
from inputs import *
from statistics import median
root=Path(sys.argv[1])
raw=json.loads((root/'list.json').read_text())['hg38']['TSS_activity_TPM']
pos=models(root)[0]['MXI1'][5]
ch='chr10'
observed={}
for name,r in raw.items():
    if not isinstance(r,dict) or 'differentiation to neuron' not in r['longLabel'].lower() or not name.endswith('_fwd'): continue
    group = re.search('category=Human_iPS_to_neuron_(\\S+)',r['subGroups'])[1]
    group = {'wt_1':'L1','wt_2':'L2','Downs_syndrome_1':'L3','Downs_syndrome_2':'L4'}[group]
    d,rep=map(int,re.search('day([0-9]+), rep([0-9]+)',r['longLabel']).groups())
    url=f'https://api.genome.ucsc.edu/getData/track?genome=hg38;track={name};chrom={ch};start={pos-1001};end={pos+1000}'
    p=root/f'MXI1.{d}.{rep}.json' if group=='L2' else root/f'MXI1.{group}.{d}.{rep}.json'
    get(p,url)
    record=json.loads(p.read_text())
    assert record['track']==name and record['chrom']==ch and record['genome']=='hg38'
    observed[group,d,rep]=record[name]
assert len(observed)==48
result=[]
for line in ('L1','L2','L3','L4'):
    h=hashlib.sha256()
    for d in (0,6,12,18):
        for rep in (1,2,3):
            h.update(json.dumps(observed[line,d,rep],sort_keys=True,separators=(',',':')).encode())
    for w in (100,500,1000):
        a,b=pos-1-w,pos+w
        t={k:sum(max(0,min(v['end'],b)-max(a,v['start']))*v['value'] for v in vals)
           for k,vals in observed.items() if k[0]==line}
        m=[round(median(t[line,d,r] for r in (1,2,3)),5) for d in (0,6,12,18)]
        folds=[round(t[line,12,r]/t[line,6,r],5) for r in (1,2,3)]
        result.append([line,w,*m,*folds,h.hexdigest()])
save('followup','series flank median_day0 median_day6 median_day12 median_day18 fold1 fold2 fold3 sha256',result)
