"""E127. Keep control reads and raw mouse fragments outside the repository."""
import sys, csv, hashlib
from collections import Counter,defaultdict
from pathlib import Path

HERE=Path(__file__).resolve().parent
W=Path(sys.argv[1])
window=(HERE/'../mouse/window.txt').read_text().strip()
rc=window.translate(str.maketrans('ACGT','TGCA'))[::-1]
revstart=len(window)-3000-129
references=[(window,3000),(rc,revstart)]
def rows(name):
    with (HERE/name).open() as f: return list(csv.DictReader(f,delimiter='\t'))

def save(name,columns,values):
    with (HERE/(name+'.csv')).open('w') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(values)

coverage=[];cal=[];ends=[];hits=[];counts=[];near=[];support=[]
def calc(r):
    run=r['run_accession']
    with (W/(run+'.fastq.gz')).open('rb') as f:
        assert hashlib.file_digest(f,'md5').hexdigest()==r['fastq_md5']
    controls=defaultdict(set)
    match=defaultdict(Counter)
    raw=Counter()
    stat=None
    with (W/(run+'.log')).open() as f:
        for line in f:
            tag,*v=line.split()
            if tag=='N':
                stat=tuple(map(int,v))
            elif tag=='C':
                g,p,L,exact,clip,h,t=map(int,v)
                if exact:controls[0,L].add((g,p))
                if clip:controls[5,L].add((g,p))
                k=match[L];k['n']+=1
                for j in range(7):
                    k[j]+=(h>>j)&1;k[j+7]+=(t>>j)&1
            elif tag=='T': raw[int(v[0]),int(v[1]),v[2]]+=1
            else: raise ValueError(tag)
    assert stat[:2]==(int(r['read_count']),int(r['base_count']))
    assert raw.total()==stat[2]
    coverage.append([run,*stat,len(raw),sum(n for (o,p,s),n in raw.items() if o==1)])
    for L,k in sorted(match.items()):
        ends.append([run,L,k['n'],*[k[j] for j in range(14)]])
    for trim in [0,5]:
        offsets={};qualified=set()
        for L in range(25+trim,46):
            sites=controls[trim,L]
            train=Counter(p for g,p in sites if g%2==0 and -30<=p<=30)
            ranked=sorted([(train[-k],k) for k in range(10,21)],key=lambda t:(-t[0],t[1]))
            best,off=ranked[0]
            second=ranked[1][0]
            held=Counter((p+off)%3 for g,p in sites if g%2 and 60<=p+off<150)
            ok=train.total()>=100 and best>0 and best>=1.4*second and held.total()>=100 and 2*held[0]>=held.total()
            cal.append([run,trim,L,L-trim,len(sites),train.total(),best,second,off,held.total(),held[0],held[1],held[2],int(ok)])
            if ok:qualified.add(L)
            if best:offsets[L]=off
        same=Counter(); uncollapsed=Counter()
        for (o,p,s),n in sorted(raw.items()):
            ref,origin=references[o]
            L=len(s);m=L-trim
            overlap=max(0,min(129,p+m)-max(0,p))
            diff=sum(a!=b for a,b in zip(s[:m],ref[origin+p:origin+p+m]))
            valid=diff==0 and overlap>=21 and o==0
            hits.append([run,trim,o,p,L,m,overlap,n,diff,int(valid),int(L in qualified),offsets.get(L,'')])
            if valid:
                same[p,L]+=n;uncollapsed[p,L]+=1
        for mode,offmap in [('accepted',{L:offsets[L] for L in qualified}),('unfiltered',offsets)]:
            for shift in [-3,-1,0,1,3]:
                cor=Counter(); seq=Counter(); data=Counter(); phase=Counter()
                for (p,L),n in same.items():
                    if L not in offmap: continue
                    ix=p+offmap[L]+shift
                    cod=1+ix//3
                    if 1<=cod<=42:
                        cor[cod]+=1;seq[cod]+=uncollapsed[p,L];data[cod]+=n
                        if ix%3==0:phase[cod]+=1
                f=[run,trim,mode,shift]
                local=range(27,42)
                top=max(cor[i] for i in local)
                peaks=' '.join(str(i) for i in local if cor[i]==top) if top else ''
                near.append(f+[data.total(),seq.total(),cor.total(),sum(cor[i] for i in local),
                     data[35],seq[35],cor[35],phase[35],cor[34],top,peaks])
                if shift==0:
                    for i in range(1,43):
                        counts.append(f[:3]+[i,i+1,data[i],seq[i],cor[i],phase[i]])
        support.append([run,trim,sum(same.values()),sum(uncollapsed.values()),len(same),len(qualified),
                        ' '.join(map(str,sorted(qualified)))])
    print(run,stat,'End groups',support[-2:],flush=True)

for r in rows('runs.tsv'):
    if len(sys.argv)>2 and r['run_accession'] not in sys.argv[2:]:continue
    calc(r)

save('coverage','run reads letters target_seed_reads genes unique_raw_sequences opposite_strand',coverage)
save('calibration','run trim read_length insert_length sites train peak next offset test frame_A frame1 frame2 pass',cal)
save('ends','run length records '+' '.join(k+str(i+1) for k in ['first','last'] for i in range(7)),ends)
save('matches','run trim reverse left length insert_length overlap count differences valid passed_length offset',hits)
save('summary','run trim exact_reads different_reads inserts accepted_lengths read_lengths',support)
save('positions','run trim rule P_codon next_A_codon raw full_types inserts exact_frame_inserts',counts)
save('sensitivity','run trim rule offset_shift raw full_types inserts local_inserts raw_P35 types_P35 inserts_P35 frame_P35 inserts_A35 highest_inserts P_peaks',near)
