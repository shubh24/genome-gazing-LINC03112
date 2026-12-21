"""Call starts from local matches. Do not store sequences in results."""
from helpers import *
import json,hashlib
idx,unique=indexes()
meta={r['run_accession']:r for r in csv.DictReader((root/'ena.tsv').open(),delimiter='\t')}
save('anchors','type exclusive ineligible',[[k,unique[k,True],unique[k,False]] for k in ['ctrl','target']])
starts=[('A',0),('B',-106),('upstream',-339)]
tests={'main':range(27,31),'expanded':range(24,36),'anchor':None}
control,segments,profiles,windows,frames,quality,files,arm,anchors=[],[],[],[],[],[],[],{},[]
def mode_offset(d):
    return min(range(10,16),key=lambda x:(-d[-x],abs(x-12),x))
def window(p):
    if abs(p)<=2:return 'site'
    if -12<=p<=-3:return 'left'
    if 3<=p<=12:return 'right'
    return 'other'
def load_sample(k):
    counts=Counter()
    known=Counter()
    matches=Counter()
    full=Counter()
    for line in (root/(k+'.hits')).open():
        typ,n,s=line.split()
        status,item=parse(s,idx)
        counts[typ,status]+=1
        if typ=='T':
            x=idx.get(s[3:24])
            if x:
                assert x[0]=='LINC03112'
                full[x[1]]+=1
            if item:
                assert item[0]=='LINC03112'
                matches[item[1:]]+=1
        elif item:
            assert item[0]!='LINC03112'
            known[item]+=1
    return counts,known,matches,full
for k in samples():
    source=meta[k]
    arm[k]='treated' if 'Harringtonin' in source['sample_title'] else 'solvent'
    m=next(x for x in json.loads((root/(k+'.json')).read_bytes())['result'][0]['files'] if x['name']==k)
    stats,known,matches,full=load_sample(k)
    total=int(source['read_count'])
    done=next(l for l in (root/(k+'.log')).read_text().splitlines() if l.startswith('done '))
    assert list(map(int,done.split()[1:]))==[total]+[sum(v for (t,r),v in stats.items() if t==kind) for kind in 'TC']
    assert total*50==int(source['base_count'])
    digest=hashlib.sha256((root/(k+'.hits')).read_bytes()).hexdigest()
    files.append([k,arm[k],source['sample_alias'],source['sample_title'][-1],total,m['size'],m['md5'],digest])
    quality.extend([[k,t,r,v] for (t,r),v in sorted(stats.items())])
    anchors.extend([[k,p,n] for p,n in sorted(full.items())])
    bylen=defaultdict(Counter);phases=defaultdict(Counter)
    for (gene,p,n),c in known.items():
        bylen[n][p]+=c
        if 32<=p<=170:phases[n][p%3]+=c
    offsets={};phaseoff={}
    for n in range(21,39):
        d=bylen[n];phase=phases[n];norm=sum(phase.values());mode=phase.most_common(1)[0][0] if norm else 0
        off=offsets[n]=mode_offset(d)
        q=phase[mode]/norm if norm else 0
        if norm>=100 and q>=.5:
            phaseoff[n]=min(range(9,17),key=lambda x:((x+mode)%3!=0,abs(x-off),x))
        control.append([k,n,sum(d.values()),off,d[-off],*[phase[j] for j in range(3)],round(q,5),phaseoff.get(n,'')])
    for (p,n),count in sorted(matches.items()):
        segments.append([k,p,n,count,p+offsets[n],p+phaseoff[n] if n in phaseoff else ''])
    for t,lengths in tests.items():
        if lengths is not None:
            dist=Counter(); ng=set()
            for (gene,p,n),c in known.items():
                if n in lengths:
                    q=p+offsets[n]
                    dist[q]+=c
                    if abs(q)<=2:ng.add(gene)
            nc=sum(c for q,c in dist.items() if abs(q)<=2)
            sides=sum(c for q,c in dist.items() if 3<=abs(q)<=12)
            profiles.append([k,t,nc,sides,len(ng),sum(dist.values()),round(4*nc/sides,4),round(100*nc/sum(dist.values()),3)])
        for label,base in starts:
            nums=Counter();lefts=set();ends=set();exact=0
            observations=[(p,n,p+offsets[n],c) for (p,n),c in matches.items() if n in lengths] if lengths is not None else [(p,None,p+12,c) for p,c in full.items()]
            for p,n,q,c in observations:
                w=window(q-base)
                nums[w]+=c
                if q==base:exact+=c
                if w=='site':lefts.add(p);ends.add((p,n))
            windows.append([k,t,label,nums['site'],exact,nums['left'],nums['right'],len(lefts),len(ends),round(1e6*nums['site']/total,6)])
        if lengths is None:continue
        for collapse in [0,1]:
            cts=Counter()
            for (p,n),copies in matches.items():
                if n not in lengths or n not in phaseoff:continue
                q=p+phaseoff[n]
                if 9<=q<=103:cts[q%3]+=1 if collapse else copies
            frames.append([k,t,collapse,len(set(lengths)&phaseoff.keys()),cts[0],cts[-106%3],cts[1],sum(cts.values())])
save('files','run arm sample repeat reads bytes md5 hits_sha256',files)
save('quality','run subset reason reads',quality)
save('positions','run left length reads estimated_site phase_corrected_site',segments)
save('anchor_positions','run left reads',anchors)
save('calibration','run length exact offset peak_count phase0 phase1 phase2 best_share phase_offset',control)
save('profiles','run range known_start nearby genes_at_start total local_ratio start_percent',profiles)
save('windows','run range start near exact left_flank right_flank left_count boundaries per_million',windows)
save('frames','run range collapsed calibrated_lengths A B other total',frames)
print('Known coding region controls')
for row in profiles:
    if row[1]=='main':print(row)
print('A, B, earlier start. Counts in the five-base window')
for k in samples():
    print(k,arm[k],*[(t,[row[3] for row in windows if row[0]==k and row[1]==t]) for t in tests], 'frames',[row[4:] for row in frames if row[0]==k and not row[2]])
