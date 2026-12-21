"""Score exact raw inserts and calibrate each footprint length separately."""
from collections import Counter, defaultdict
from pathlib import Path
from reference import save, WORK
import csv

LENS = range(27, 33)
# Offsets in the study are consistent with counting the first letter as one.
ORDINAL = {27:12, 28:12, 29:13, 30:13, 31:13, 32:14}
BASE = {k:v-1 for k,v in ORDINAL.items()}
MODES = list(csv.DictReader(open('adapter_modes.csv')))
AD = MODES[6]['word']
BAD = MODES[0]['word']


def loadrefs(file):
    refs={}
    for line in (WORK/file).open():
        i,k,p,left,length,s=line.rstrip().split('\t')
        refs[i]=(k,p,int(left),int(length),s)
    return refs


def trim(read,adapter=AD,n=5):
    i=read.find(adapter[:n],27)
    return i if i in LENS else -1


def differences(s,t):
    return sum(a!=b for a,b in zip(s,t,strict=True))


def relaxed(read):
    return next((i for i in LENS if len(read)>=i+8 and differences(read[i:i+8],AD[:8])<=1), -1)


def extract():
    refs=loadrefs('refs')
    # For each distinct position and length, record the raw count.
    counts=defaultdict(Counter)
    stat=Counter()
    hits=defaultdict(Counter)
    for line in (WORK/'hits').open():
        index,j,s=line.rstrip().split('\t')
        k,p,left,L,seq=refs[index]
        off=int(j)
        pos=left+off
        region=seq[off:off+len(s)]
        length=trim(s)
        stat[k,p,'candidates']+=1
        if p=='target':
            alt={'primary':length,'strict':trim(s,n=12),
                 'relaxed':relaxed(s),'uncorrected':trim(s,adapter=BAD)}
            extra=s.find(AD[:8],20)
            if extra>=20 and extra not in LENS:
                alt['outside']=extra
            for name,n in alt.items():
                if n<0 or len(region)<n: continue
                delta=differences(s[:n],region[:n])
                if delta>int(name=='relaxed'):continue
                hits[name,k,pos,n][s]+=1
        if length<0:
            stat[k,p,'adapter_failed']+=1
            continue
        stat[k,p,'adapter_found']+=1
        if region[:length]!=s[:length]:
            stat[k,p,'sequence_failed']+=1
            continue
        stat[k,p,'exact']+=1
        if p=='target':continue
        ps=pos+BASE[length]
        if k=='inside' and not 30<=ps<L-30:continue
        if k=='end' and not -24<=ps<=6:continue
        stat[k,p,'used']+=1
        counts[k,p,length][int(index),pos]+=1
    save('steps','region partition step reads',[[*key,n] for key,n in sorted(stat.items())])
    table=[]
    for (name,k,pos,n),v in sorted(hits.items()):
        a=pos+BASE[n] if n in BASE else ''
        b=pos+ORDINAL[n] if n in ORDINAL else ''
        table.append([name,k,pos,n,pos+n-1,a,b,len({s[:n] for s in v}),len(v),sum(v.values())])
    save('inserts','method locus first length last p_ordinal p_zero distinct_inserts distinct_full_reads reads',table)
    return counts,hits


def calibrate(counts):
    cal=[]
    peaks=[]
    calls=[]
    for n in LENS:
        decisions=[]
        for p in ('train','test'):
            inside=counts['inside',p,n]
            end=counts['end',p,n]
            attempts=[]
            # Try the three phases centered on the published ordinal position.
            for shift in (-1,0,1):
                offset=BASE[n]+shift
                used=[weight for (i,start),weight in inside.items() if (start+offset)%3==0]
                sites=len(inside)
                reads=sum(inside.values())
                strong=sites>=100 and 2*len(used)>=sites and 2*sum(used)>=reads
                cal.append([p,n,offset,sites,len(used),round(len(used)/sites,6),
                            reads,sum(used),round(sum(used)/reads,6),int(strong)])
                if strong: attempts.append(offset)
            occ=Counter(start for i,start in end)
            signal=Counter()
            for (i,start),v in end.items():
                signal[start]+=v
            for i in range(-24-BASE[n],7-BASE[n]):
                peaks.append([p,n,i,i+BASE[n],occ[i],signal[i]])
            off=attempts[0] if len(attempts)==1 else None
            decisions.append((off,occ,signal))
        off=decisions[0][0]
        ok=off is not None and decisions[1][0]==off
        endok=ok
        row=[n,BASE[n],decisions[0][0],decisions[1][0],int(ok)]
        for candidate,occ,signal in decisions:
            row.extend([max(occ,key=occ.get),max(signal,key=signal.get),occ[-14],signal[-14]])
            if ok:
                same=[i for i in occ if (i+off)%3==0]
                if not same or any(x[-3-off]!=max(x[i] for i in same) for x in [occ,signal]):
                    endok=False
        row.extend([int(endok),off if endok else ''])
        calls.append(row)
    save('calibration','partition length offset sites phase_sites fraction_sites reads phase_reads fraction_reads passes',cal)
    save('control_ends','partition length first_before_stop p_before_stop sites reads',peaks)
    save('decisions','length published_ordinal_offset train test interior_ok train_sites_mode train_reads_mode train_14_sites train_14_reads test_sites_mode test_reads_mode test_14_sites test_14_reads same_phase_end_ok accepted',calls)
    return {r[0]:r[-1] for r in calls if r[-1]!=''}


def compare(hits,accepted):
    # Reproduce old tracks without using their positions in selection.
    expected=defaultdict(Counter)
    for r in csv.DictReader(open('../afishreading/observations.csv')):
        expected[r['chrom']][int(r['relative_to_A'])]=float(r['signal'])
    for r in csv.DictReader(open('../afishreading/dhrsx.csv')):
        if r['stage']=='5dpf':
            expected['dhrsx'][int(r['coding_base_zero_based'])]=float(r['signal'])
    rows=[]
    detail=[]
    for method in ('uncorrected','primary','strict','relaxed'):
        for k,L in [('chr1',126),('chr9',126),('dhrsx',975)]:
            for rule,map_ in [('ordinal',BASE),('zero',ORDINAL),('calibrated',accepted)]:
                counts=Counter()
                starts=set()
                insert_count=0
                for (m,c,j,n),v in hits.items():
                    if c!=k or m!=method or n not in map_:continue
                    ps=j+map_[n]
                    if not 0<=ps<L:continue
                    counts[ps]+=sum(v.values())
                    starts.add(j)
                    insert_count+=len(set(s[:n] for s in v))
                x=expected[k]
                union=sorted(set(x)|set(counts))
                same=sum(min(x[i],counts[i]) for i in union)
                rows.append([method,k,rule,len(starts),insert_count,len(counts),sum(counts.values()),
                             len(x),sum(x.values()),sum(x[i]==counts[i] for i in union),same])
                if method=='primary':
                    detail.extend([k,rule,i,x[i],counts[i]] for i in union)
    save('overlap','method locus rule starts inserts sites reads E116_sites E116_units identical_site_counts overlap_units',rows)
    save('positions','locus rule relative_to_A_or_dhrsx E116_units reads',detail)

if __name__=='__main__':
    counts,hits=extract()
    accepted=calibrate(counts)
    compare(hits,accepted)
