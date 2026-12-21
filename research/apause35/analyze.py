"""Offline peak analysis for E125. No read sequences needed."""
from collections import Counter
from extract import FULL, HERE, RUNS, read, save, offsets

MODES = ['raw','read','umi_proxy','insert','start']
SELECT = ['exact','legacy','one_mm']

def collapse(data,mode):
    groups={}
    for r,p in data:
        start=int(r['raw'])+3
        keys={'raw': r['record'], 'read':r['read_id'], 'insert':r['insert_id'],
              'umi_proxy':(start,r['length'],r['tag7_id']), 'start':start}
        groups[p,keys[mode]]=p
    return list(groups.values())

def choose(rows,key,off):
    return [(dict(r,raw=r[key]),int(r[key])+off[int(r['tag'])])
            for r in rows if r[key] and int(r['tag']) in off]

def maxpos(c):
    if not c:
        return ['','0']
    n=max(c.values())
    return [' '.join(str(p) for p in sorted(c) if c[p]==n),n]

def summarize(positions):
    w=[p for p in positions if 78<=p<123]
    h=Counter(w)
    codons=Counter(p//3+1 for p in w)
    frame0=Counter(p//3+1 for p in w if p%3==0)
    return [len(positions),len(w),sum(frame0.values()),*[h[p] for p in range(99,108)],
            codons[35], *maxpos(codons), *maxpos(frame0), *maxpos(h)]

def derive(dest):
    data=read(HERE/'events.csv')
    summary, profile, lengthwise, shifted=[],[],[],[]
    metrics='assigned window in_frame '+ ' '.join('p'+str(i) for i in range(99,108))
    metrics+=' bin35 top_bins n_top_bin top_frame0_codons n_top_frame0 top_bases n_top_base'
    for run in RUNS:
        for part in (['full','prefix','remaining'] if run==FULL else ['prefix']):
            rows=[r for r in data if r['run']==run and (r['part']==part or part=='full')]
            for rule in (['refit','E008'] if run==FULL else ['E008']):
                off=offsets(run,rule)
                for key in SELECT:
                    base=[run,part,rule,key]
                    chosen=choose(rows,key,off)
                    for mode in MODES:
                        pos=collapse(chosen,mode)
                        summary.append([*base,mode,*summarize(pos)])
                        if key=='exact':
                            h=Counter(pos)
                            profile.extend([*base,mode,p//3+1,h[p],h[p+1],h[p+2]] for p in range(78,123,3))
                if run==FULL and part!='full':
                    continue
                chosen=choose(rows,'exact',off)
                for mode in MODES:
                    pos=collapse(chosen,mode)
                    for step in [-3,-1,0,1,3]:
                        shifted.append([run,part,rule,mode,step,*summarize([p+step for p in pos])])
                    for t in sorted(off):
                        for op in ['only','omit']:
                            sel=[(r,p) for r,p in chosen if (int(r['tag'])==t)==(op=='only')]
                            lengthwise.append([run,part,rule,mode,op,t-8,off[t],*summarize(collapse(sel,mode))])
    stem='run part rule selection mode '
    save(dest,'counts',stem+metrics,summary)
    save(dest,'profile',stem+'codon first second third',profile)
    save(dest,'lengths','run part rule mode subset length raw_offset '+metrics,lengthwise)
    save(dest,'shifts','run part rule mode delta '+metrics,shifted)

if __name__=='__main__':
    derive(HERE)
