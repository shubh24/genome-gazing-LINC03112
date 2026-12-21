"""Aggregate the late P sites from E059 and E060 and extend the E010 scan."""
import csv,sys,hashlib
from pathlib import Path
from collections import Counter
from control import write

base=Path(__file__).resolve().parent

def table(path):
    with open(base/(path+'.csv')) as f:return list(csv.DictReader(f))

def metrics(observations):
    def n(lo,hi,phase=None,distinct=False,shift=0):
        hits=[(left,count) for left,q,count in observations if lo<=q+shift<=hi and
              (phase is None or (q+shift)%3==phase)]
        return len({left for left,count in hits}) if distinct else sum(count for left,count in hits)
    return [n(9,103),n(9,103,0),n(105,125),*[n(105,125,x)for x in (0,2,1)],
            n(117,125),*[n(117,125,x)for x in (0,2,1)],n(117,125,0,True),
            n(117,125,0,shift=-3),n(117,125,0,shift=3),n(129,149)]

def neurons():
    rows=[];windows=[]
    offsets={(r['run'],int(r['length'])):r['phase_offset'] for r in table('../initiation/calibration')}
    audit={r['run']:r for r in table('../initiation/audit/offsets') if r['length']=='24' and r['count']=='reads'}
    for source in table('../initiation/files'):
        run=source['run']
        for method,lo,hi in [('main',27,30),('expanded',24,35),('all',21,38),('anchor24',24,24)]:
            prefix=method=='anchor24'
            calib=int(audit[run]['phase_pass']) if prefix else sum(bool(offsets[run,i]) for i in range(lo,hi+1))
            obs=[];seen=0
            inputs=table('../initiation/audit/beginnings' if prefix else '../initiation/positions')
            for r in inputs:
                x=int(r['left']);n=int(r['length']);c=int(r['reads'])
                if run!=r['run'] or not lo<=n<=hi:continue
                offset=audit[run]['phase_offset'] if prefix else offsets[run,n]
                q=x+int(offset) if offset and calib else None
                if not prefix:assert r['phase_corrected_site']==('' if q is None else str(q))
                if x<=123 and x+n-1>=117:seen+=c
                if 89<=x<=116:
                    windows.append([run,method,x,n,c,q if q is not None else '',q%3 if q is not None else ''])
                if q is not None:obs.append((x,q,c))
            rows.append([run,source['arm'],method,calib,seen,*metrics(obs)])
    return rows,windows

def simulations(tool,idx):
    g,z,seq=next(tool.refs())
    assert g=='LINC03112' and seq[z+113:z+116]=='TGA' and seq[z+126:z+129]=='TGA'
    for name,lo,hi in [('main',27,30),('expanded',24,35)]:
        for site in range(105,126,3):
            tested=anchor=exact=kept=wrong=0
            for n in range(lo,hi+1):
                for d in range(10,16):
                    insert=seq[z+site-d:z+site-d+n]
                    raw=('CCC'+insert+'A'*50)[:50]
                    tested+=1
                    test=idx.get(raw[3:24]);anchor+=bool(test and test[:2]==(g,site-d))
                    status,match=tool.parse(raw,idx)
                    if match:
                        assert match[:2]==(g,site-d)
                        exact+=int(match[2]==n)
                        kept+=int(lo<=match[2]<=hi)
                    rev=('CCC'+tool.rc(insert)+'A'*50)[:50]
                    wrong+=int(tool.parse(rev,idx)[1] is not None)
            yield [name,(site//3)+1,tested,anchor,exact,kept,wrong]

def develop(root,idx):
    out=[];audit=[];manifest=[]
    for i in [13,14,17,18,21,22]:
        run='SRR56809'+str(i)
        stage='stem' if i<17 else ('precursor' if i<21 else 'neuron')
        tag={13:'ATCGT',17:'CGTAA',21:'GATCA'}[i-(i%2==0)]+'AGAT'
        p=root/{13:'stem',21:'neuron'}.get(i,'aws-runs/'+run+'-results')/'candidates.tsv'
        reads=Counter(s.split()[2] for s in p.read_text().splitlines())
        manifest.append([run,stage,sum(reads.values()),len(reads),hashlib.sha256(p.read_bytes()).hexdigest()])
        observed=Counter()
        for seq,copies in reads.items():
            mapped=idx.get(seq[3:24])
            if not mapped or mapped[0]!='LINC03112':continue
            g,left,ref=mapped
            # Envelope for all P sites +105 to +125 at offsets 9 through 16.
            if not 89<=left<=116:continue
            t=seq.find(tag,24)
            if t<29:
                observed[left,-1,0,'']+=copies
                continue
            length=t-8
            full=int(seq[3:t-5]==ref[:length])
            observed[left,t,full,seq[t-5:t]]+=copies
            if i==18 and left==107 and t==36:
                # Check read copies differing only in one tag base.
                near=sum(c for s,c in reads.items() if s[:36]==seq[:36] and s[45:]==seq[45:]
                      and sum(a!=b for a,b in zip(s[36:45],tag))==1)
                audit.append([run,left,length,copies,near,full])
        for key,count in sorted(observed.items()):
            left,t,full,_=key
            out.append([run,stage,left,t if t>=0 else '',full,count])
    return out,manifest,audit

def annotate(candidates):
    controls={(r['sample'],int(r['adapter_index'])):[int(r['control'+str(i)]) for i in range(3)] for r in table('../frames/controls')}
    for r in candidates:
        left=int(r['left'])
        values=controls.get((r['run'],int(r['tag_index'] or -1)),[0,0,0])
        best=max(values);total=sum(values)
        passed60=int(total>=100 and best>=.60*total)
        passed50=int(total>=100 and best>=.50*total)
        possible=[left+i for i in range(9,17) if (i+values.index(best))%3==0] if total else []
        phase=possible[0]%3 if possible else ''
        late=int(phase==0 and any(105<=q<=123 for q in possible))
        beyond=int(phase==0 and any(117<=q<=123 for q in possible))
        fixed=int(phase==0 and all(117<=q<=123 for q in possible))
        yield [*r.values(),best,total,passed60,passed50,phase,' '.join(map(str,possible)),late,beyond,fixed]

def summary(candidates):
    for row in table('inputs'):
        run=row['run']
        sub=[r for r in candidates if r['run']==run]
        for t in ['60','50']:
            filtered=[r for r in sub if r['pass'+t]=='1' and r['full']=='1']
            counts=[sum(int(r['copies']) for r in sub),sum(int(r['copies']) for r in sub if r['tag_index'] and r['full']=='1')]
            yield [run,row['stage'],t,*counts,len(filtered),*[sum(int(r[k]) for r in filtered) for k in ['possible_late_A','possible_end_A','all_end_A']]]

if __name__=='__main__':
    sys.path.insert(0,str(base.parent/'initiation'))
    import helpers
    idx,_=helpers.indexes()
    dev,inputs,near=develop(Path(sys.argv[2]),idx)
    write('inputs','run stage candidates different_reads sha256',inputs)
    write('copies','run left length exact_tag single_tag_difference full',near)
    write('anchors','run stage left tag_index full copies',dev)
    write('stages','run stage left tag_index full copies dominant total pass60 pass50 frame inferred_sites possible_late_A possible_end_A all_end_A',annotate(table('anchors')))
    write('development','run stage threshold reads full_tag_reads passing possible_late_A possible_end_A all_end_A',summary(table('stages')))
    rows,windows=neurons()
    write('neurons','run arm method calibrated overlaps_last3 interior A_interior late A_late phase2_late phase1_late end A_end phase2_end phase1_end different_A_end minus3_A_end plus3_A_end after_stop',rows)
    write('windows','run method left length reads estimated_site phase',windows)
    write('recovery','method codon tested anchor correct_length retained reverse',simulations(helpers,idx))
