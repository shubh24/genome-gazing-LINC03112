"""Reproduce E072 in the full run. Check positions without exact triplet selection."""
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import csv, json, subprocess, sys
from run import reference

RUN='SRR9596299'
PREFIX=19666465
TOTAL=31248323
CODE={''.join(c):a for c,a in zip(product('TCAG',repeat=3),
      'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG')}
SPLITS=('prefix','remaining','full')
def read(name):
    with open(name) as f:return list(csv.DictReader(f))

def save(name,columns,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)

def seq(ref):
    rat=ref[60:189]
    human=json.load(open('../../human.json'))['dna'].upper().translate(str.maketrans('ACGT','TGCA'))[::-1]
    predictions={r['assembly']:r['prediction'] for r in read('../animalstarts/sequences.csv')}
    for dna,build in [(rat,'rn7'),(human,'hg38')]:
        assert len(dna)==129
        assert ''.join(CODE[dna[i:i+3]] for i in range(0,129,3))==predictions[build]
    return [(i//3+1,rat[i:i+3],human[i:i+3]) for i in range(0,129,3)]

def include(record,group):
    return group=='full' or (record<=PREFIX)==(group=='prefix')

def grouped(positions):
    c=Counter(p%3 for p in positions)
    return [len(positions),len(set(positions)),c[0],c[1],c[2]]

def controls(work):
    # Anchor positions use the same convention as E008.
    old={int(r['tag_position']):int(r['best_offset']) for r in read('../pause/calibration.csv')
         if r['run']==RUN and r['used']=='True'}
    word={(int(g),int(k)+1,int(d)):w for w,k,g,d in map(str.split,open(work/'ctrl.tsv'))}
    trim=Counter()
    rows=[]
    for k,g,d,t,s in map(str.split,open(work/'control.txt')):
        k,g,d,t=map(int,(k,g,d,t))
        assert t==s.find('ATCGTA',27)
        rows.append((k,g,d,t,s))
        if t not in old:continue
        # Reconstruct adjacent bases from overlapping 21-base control words.
        for side in ('left','right'):
            for j in range(8):
                i=j if side=='left' else t-1-j
                key=(g,k,d+i-6 if side=='left' else d+i-26)
                if key in word:
                    match=s[i]==word[key][0 if side=='left' else -1]
                    trim[side,j,match]+=1
    save('ends','edge distance_one_based matching total',
         [[key,i+1,trim[key,i,True],trim[key,i,True]+trim[key,i,False]]
          for key in ('left','right') for i in range(8)])
    cal=[]
    ctrl=[]
    for part,data in [('first15000',rows[:15000]),('full',rows)]:
        peaks=defaultdict(Counter)
        for k,g,d,t,s in sorted(set(data)):
            if k==1:peaks[t][-d]+=1
        offsets={}
        for t in sorted(peaks):
            peak=peaks[t]
            n=sum(peak.values())
            # The exact tie order has no effect on accepted positions.
            (x,a),(_,b)=(sorted(peak.items(),key=lambda a:(-a[1],a[0]))+[(0,0)])[:2]
            accept=n>=150 and a>=1.4*b and 11<=x<=20
            if accept:offsets[t]=x
            cal.append([part,t,n,x,a,b,int(accept),old.get(t,'')])
        if part=='first15000':
            assert old==offsets
        for method,selected in [('E008',old),('refit',offsets)]:
            stop=defaultdict(list)
            for k,g,d,t,s in data:
                if k!=2 or t not in selected:continue
                p=d+selected[t]
                if -27<=p<=-9:
                    stop[t].append((s,p))
                    stop['all'].append((s,p))
            for t in [*sorted(selected),'all']:
                for mode,v in [('raw',stop[t]),('distinct',set(stop[t]))]:
                    ctrl.append([part,len(data),method,t,mode,*grouped([p for s,p in v])])
    save('calibration','subset tag start_controls offset peak second_peak pass original_offset',cal)
    save('controls','subset input_rows offsets tag counts n positions frame_A frame1 frame2',ctrl)
    return old,offsets

def legacy(work):
    evidence=read('../../fullrat/matches.csv')
    records=[]
    same={}
    for line,r in zip(open(work/'legacy.txt'),evidence,strict=True):
        record,x,y,n,s=line.split()
        assert r['run']==RUN
        assert (record,x,y,n)==tuple(r[k] for k in ['record','read_start_zero_based',
                                                'reference_start_zero_based','exact_length'])
        assert same.setdefault(s,len(same)+1)==int(r['identical_read_group'])
        records.append((int(record),s,int(y)-int(x)))
    assert len(records)==124 and len(same)==91
    return records

def align(s,ref):
    tag=s.find('ATCGTA',27)
    insert=s[3:tag-5]
    matches=[]
    for pos in range(21-len(insert),109):
        region=ref[60+pos:60+pos+len(insert)]
        diff=[j+pos for j,(a,b) in enumerate(zip(region,insert,strict=True)) if a!=b]
        if len(diff)<=4:matches.append((pos,diff))
    assert matches
    return insert,matches

def mask(insert,matches,quality,i):
    # Ignore the tested three bases during placement. Reject ties before filtering quality.
    placements=[p for p,err in matches if p<=i and i+3<=p+len(insert)
                and sum(j<i or j>=i+3 for j in err)<=1]
    if len(placements)!=1:return ('ambiguous' if placements else 'ineligible',None,None)
    p=placements[0]
    j=i-p
    if min(ord(q)-33 for q in quality[j+3:j+6])<20:return 'lowQ',p,None
    return 'accepted',p,insert[j:j+3]

def simulate(work,ref,codons,adjust):
    cases=[]
    for site,rat,human in codons:
        if CODE[rat]==CODE[human]:continue
        i=3*(site-1)
        for extra in (0,1):
            for alt in CODE:
                left=min(i-12,108) if adjust else i-12
                insert=list(ref[60+left:60+left+30])
                if extra:insert[2]='ACGT'[('ACGT'.index(insert[2])+1)%4]
                insert[i-left:i-left+3]=alt
                s='AAA'+''.join(insert)+'CCCCC'+'ATCGTA'+'G'*8
                cases.append((site,extra,alt,human,s))
    fastq=''.join(f'@synthetic{n}\n{s}\n+\n{"I"*len(s)}\n' for n,(*_,s) in enumerate(cases))
    result=subprocess.run([work/'candidate',ref],input=fastq,text=True,capture_output=True,check=True)
    counts=Counter()
    for line in result.stdout.splitlines():
        n,s,q=line.split()
        site,extra,alt,human,expected=cases[int(n)-1]
        assert expected==s
        counts[site,extra,'retained']+=1
        i=3*(site-1)
        status,p,obs=mask(*align(s,ref),q,i)
        if status=='accepted' and p==(min(i-12,108) if adjust else i-12) and obs==alt:
            counts[site,extra,'recovered']+=1
            if alt==human:counts[site,extra,'human']+=1
    save('replacements' if adjust else 'replacements_original','codon extra_mismatches simulated retained recovered human_codon_recovered',
         [[site,extra,64,*[counts[site,extra,key] for key in ('retained','recovered','human')]]
          for site,rat,human in codons if CODE[rat]!=CODE[human] for extra in (0,1)])

def calls(work,ref,codons,records):
    # Keep insert and complete-read counts separate. A tag is part of a complete read.
    screen=[]
    loose=[]
    ties=0
    for n,s,q in map(str.split,open(work/'candidate.txt')):
        insert,matches=align(s,ref)
        screen.append((int(n),s,q,insert,matches))
        one=[pos for pos,diff in matches if len(diff)<=1]
        if len(one)==1:loose.append((int(n),s,one[0]-3))
        elif one:ties+=1
    n,valid,potential=map(int,(work/'candidate.log').read_text().split())
    assert n==TOTAL and potential==len(screen)
    save('screen','input declared_tag_clean_21 possible_masked unmasked_1mm ambiguous_1mm also_legacy',
         [[TOTAL,valid,len(screen),len(loose),ties,len(set(records)&set(loose))]])
    all_rows=[]
    by_call=[]
    serial={}
    for site,rat,human in codons:
        outputs=Counter()
        accepted=[]
        for n,s,q,insert,matches in screen:
            status,p,triplet=mask(insert,matches,q,3*(site-1))
            outputs[status]+=1
            if status=='accepted':
                accepted.append((n,s,insert,p,triplet))
                by_call.append([site,n,serial.setdefault(s,len(serial)+1),p,len(insert),triplet,
                                CODE[triplet],int((n,s,p-3) in records)])
        def category(triplet):
            if CODE[triplet]==CODE[rat]:return 'rat'
            if CODE[triplet]==CODE[human]:return 'human'
            return 'other'
        c=Counter(category(a[4]) for a in accepted)
        u=Counter(category(triplet) for s,triplet in {(s,t) for _,s,_,_,t in accepted})
        all_rows.append([site,rat,CODE[rat],human,CODE[human],
                         outputs['ineligible'],outputs['ambiguous'],outputs['lowQ'],
                         len(accepted),sum(t==rat for *_,t in accepted),c['rat'],c['human'],c['other'],
                         sum(u.values()),u['rat'],u['human'],u['other'],
                         len(set(insert for _,_,insert,_,_ in accepted)),len(set(p for _,_,_,p,_ in accepted)),
                         sum((n,s,p-3) not in records for n,s,_,p,_ in accepted)])
    save('codons','codon rat_triplet rat_aa human_triplet human_aa ineligible ambiguous lowQ '
         'raw rat_triplet_raw rat_aa_raw human_alt_raw other_raw full_read_types rat_types human_alt_types '
         'other_types inserts start_positions outside_legacy_raw',all_rows)
    save('calls','codon record read_group insert_start_zero_based insert_bases triplet amino_acid legacy',by_call)
    return loose

def frames(records,loose,old,new):
    diag=[]
    windows=[]
    by_tag=[]
    positions=[]
    assignments=[]
    reads={}
    inserts={}
    for source,data,method,off in [('legacy',records,'E008',old),('legacy',records,'refit',new),
                                   ('one_mm',loose,'E008',old),('one_mm',loose,'refit',new)]:
        for part in SPLITS:
            sub=[r for r in data if include(r[0],part)]
            events=[]
            for n,s,x in sub:
                t=s.find('ATCGTA',27)
                if t not in off:continue
                p=x+off[t]
                ins=s[3:t-5]
                events.append((s,p,ins,t))
                if part=='full':
                    assignments.append([source,method,n,reads.setdefault(s,len(reads)+1),
                                        inserts.setdefault(ins,len(inserts)+1),t,off[t],p,p//3+1,p%3])
            diag.append([source,method,part,len(sub),len(set(s for n,s,x in sub)),
                         len(events),len(set((s,p) for s,p,_,_ in events)),
                         len(set((ins,p) for _,p,ins,_ in events)),len(set(p for _,p,_,_ in events))])
            for mode in ('raw','distinct','insert','position'):
                # Collapse complete reads or trimmed sequences, retaining assigned position.
                def selected(t0=None):
                    ev=[(s,p,ins) for s,p,ins,t in events if t0 is None or t0==t]
                    if mode=='raw':return [p for _,p,_ in ev]
                    if mode=='distinct':return [p for s,p in set((s,p) for s,p,_ in ev)]
                    if mode=='insert':return [p for ins,p in set((ins,p) for _,p,ins in ev)]
                    return list(set(p for _,p,_ in ev))
                a=selected()
                for left,right in ((2,34),(2,27),(2,42),(1,42),(28,34),(35,39),(40,42)):
                    w=[p for p in a if 3*(left-1)<=p<3*right]
                    windows.append([source,method,part,mode,left,right,*grouped(w)])
                hist=Counter(a)
                for c in sorted(set(range(1,44))|{p//3+1 for p in a}):
                    positions.append([source,method,part,mode,c,*[hist[3*(c-1)+j] for j in range(3)]])
                if part=='full':
                    for t in sorted(off):
                        by_tag.append([source,method,t,mode,*grouped([p for p in selected(t) if 3<=p<102])])
    save('assignment','method offsets record read_group insert_group tag offset p_zero_based codon frame',assignments)
    save('selection','method offsets subset hits different_reads assigned different_assigned_reads '
         'different_assigned_inserts occupied_positions',diag)
    save('windows','method offsets subset counts first last n positions frame_A frame1 frame2',windows)
    save('positions','method offsets subset counts codon frame_A frame1 frame2',positions)
    save('by_tag','method offsets tag counts n positions frame_A frame1 frame2',by_tag)

def main(work):
    ref=reference(work)
    codons=seq(ref)
    for adjust in (False,True):simulate(work,ref,codons,adjust)
    records=legacy(work)
    old,new=controls(work)
    loose=calls(work,ref,codons,records)
    frames(records,loose,old,new)

if __name__=='__main__':main(Path(sys.argv[1]).resolve())
