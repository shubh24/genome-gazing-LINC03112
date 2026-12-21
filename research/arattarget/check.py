"""Offline consistency checks. Raw read recovery is a separate step."""
from collections import Counter
from analyze import CODE, PREFIX, TOTAL, RUN, grouped, include, read

def ints(row,keys):
    return tuple(int(row[k]) for k in keys.split())

def count_frame(row):
    values=ints(row,'frame_A frame1 frame2')
    if 'n' in row:assert int(row['n'])==sum(values)
    return values

# Reconstruct position counts independently from the reduced assignments.
legacy={int(r['record']):r for r in read('../../fullrat/matches.csv')}
assert len(legacy)==124 and sum(i<=PREFIX for i in legacy)==73
assert [r for r in read('../../rawcheck/matches.csv') if r['run']==RUN]==[r for n,r in legacy.items() if n<=PREFIX]
olds={int(r['tag_position']):int(r['best_offset']) for r in read('../pause/calibration.csv')
      if r['run']==RUN and r['used']=='True'}
offsets={}
for r in read('calibration.csv'):
    n,x,a,b,t,passed=ints(r,'start_controls offset peak second_peak tag pass')
    assert passed==int(n>=150 and a>=1.4*b and 11<=x<=20)
    if passed:offsets.setdefault(r['subset'],{})[t]=x
assert offsets=={'first15000':olds,'full':{38:15,39:15}}
controls={}
for r in read('controls.csv'):
    f=count_frame(r)
    if r['tag']=='all' and r['counts']=='distinct':
        controls[r['subset'],r['offsets']]=f
assert controls['first15000','E008']==(1023,397,376)
assert controls['full','E008']==(6514,2594,2394)
assert controls['full','refit']==(3773,1225,1660)
events={}
for r in read('assignment.csv'):
    n,u,v,tag,x,p,c,f=ints(r,'record read_group insert_group tag offset p_zero_based codon frame')
    assert c==p//3+1 and f==p%3
    assert x==(olds if r['offsets']=='E008' else offsets['full'])[tag]
    if r['method']=='legacy':
        a,b=ints(legacy[n],'read_start_zero_based reference_start_zero_based')
        assert p==b-a+x
    events.setdefault((r['method'],r['offsets']),[]).append((n,u,v,tag,p))

def selected(r,tag=None):
    sub=r.get('subset','full')
    active=[]
    for n,u,v,t,p in events[r['method'],r['offsets']]:
        if include(n,sub) and (tag is None or tag==t):
            key={'raw':n,'distinct':u,'insert':v,'position':p}[r['counts']]
            active.append((key,p))
    return [p for _,p in set(active)]

for r in read('positions.csv'):
    counts=Counter(selected(r))
    assert count_frame(r)==tuple(counts[3*(int(r['codon'])-1)+j] for j in range(3))
for r in read('by_tag.csv'):
    assert list(ints(r,'n positions frame_A frame1 frame2'))==grouped(
        [p for p in selected(r,int(r['tag'])) if 3<=p<102])
for r in read('selection.csv'):
    r['counts']='raw'
    fields='assigned different_assigned_reads different_assigned_inserts occupied_positions'
    totals=[]
    for mode in ('raw','distinct','insert','position'):
        r['counts']=mode
        totals.append(len(selected(r)))
    assert ints(r,fields)==tuple(totals)
    if r['method']=='legacy':
        hits=[k for k in legacy if include(k,r['subset'])]
        assert ints(r,'hits different_reads')==(len(hits),len({legacy[k]['identical_read_group'] for k in hits}))
windows={}
for r in read('windows.csv'):
    start,end=ints(r,'first last')
    locations=[p for p in selected(r) if start<=1+p//3<=end]
    assert grouped(locations)==list(ints(r,'n positions frame_A frame1 frame2'))
    windows[r['method'],r['offsets'],r['subset'],r['counts'],start,end]=count_frame(r)
assert len(windows)==4*3*4*7
for r in read('../animalstarts/rat_frame.csv'):
    if r['run']==RUN:
        mode='raw' if r['filter']=='all' else 'distinct'
        assert windows['legacy','E008','prefix',mode,2,int(r['final_codon'])]==count_frame(r)
assert windows['legacy','E008','full','distinct',2,34]==(18,6,12)
assert windows['legacy','refit','full','distinct',2,34]==(7,2,11)
assert windows['one_mm','E008','full','distinct',2,34]==(19,6,12)

# Cross-check the triplets, independent group totals, calibration and competing reads.
screen,=read('screen.csv')
assert ints(screen,'input declared_tag_clean_21 possible_masked unmasked_1mm ambiguous_1mm also_legacy')==(
    TOTAL,25795921,123,110,0,108)
calls=read('calls.csv')
codons=read('codons.csv')
assert [int(r['codon']) for r in codons]==list(range(1,44))
for key,build in [('rat','rn7'),('human','hg38')]:
    prediction=next(x['prediction'] for x in read('../animalstarts/sequences.csv') if x['assembly']==build)
    assert ''.join(CODE[x[key+'_triplet']] for x in codons)==prediction
    assert ''.join(x[key+'_aa'] for x in codons)==prediction
assert len(set(x['record'] for x in calls))==117
sensitivity={(int(r['codon']),r['condition']):ints(r,'raw rat_raw distinct rat_distinct')
             for r in read('sensitivity.csv')}
for r in codons:
    i=int(r['codon'])
    assert sum(ints(r,'ineligible ambiguous lowQ raw'))==123
    v=[x for x in calls if int(x['codon'])==i]
    assert all(CODE[x['triplet']]==x['amino_acid'] for x in v)
    assert len(v)==len(set(x['record'] for x in v))
    g={(x['read_group'],x['amino_acid']) for x in v}
    assert ints(r,'raw rat_aa_raw full_read_types rat_types')==sensitivity[i,'candidate']==(
        len(v),sum(x['amino_acid']==r['rat_aa'] for x in v),len(g),sum(a==r['rat_aa'] for _,a in g))
    assert ints(r,'outside_legacy_raw start_positions rat_triplet_raw')==(
        sum(x['legacy']=='0' for x in v),len(set(x['insert_start_zero_based'] for x in v)),
        sum(x['triplet']==r['rat_triplet'] for x in v))
    assert int(r['rat_types'])>=2
    limits=[sensitivity[i,k] for k in ('candidate','beats_Nnat','also_flanks','also_exact_elsewhere')]
    assert all(a>=b for subset in zip(*limits) for a,b in zip(subset,subset[1:]))
changes=[r for r in codons if r['rat_aa']!=r['human_aa']]
assert [int(r['codon']) for r in changes]==[3,5,12,18,36,42]
assert [int(r['rat_types']) for r in changes]==[11,13,9,5,42,9]
assert all(r['rat_types']==r['full_read_types'] for r in changes)
assert [sensitivity[int(r['codon']),'also_exact_elsewhere'][3] for r in changes]==[5,13,4,5,28,5]
conflicts=read('conflicts.csv')
assert len(conflicts)==7 and all(r['codon']=='29' for r in conflicts)
assert sum(ints(r,'A_mismatches best_Nnat_mismatches')==(4,0) for r in conflicts)==6
assert sensitivity[29,'beats_Nnat']==(43,42,30,29)
assert sensitivity[29,'also_flanks']==(40,40,27,27)
for name,total in [('replacements_original',640),('replacements',768)]:
    v=read(name+'.csv')
    assert len(v)==12 and sum(int(r['recovered']) for r in v)==total
    assert all(int(r['recovered'])==64*int(r['human_codon_recovered']) for r in v)
assert [r['count'] for r in read('discovery.csv')]==['0','1','1']
assert all(r['url'] and len(r)==5 for r in read('sources.csv'))
print('E122 rat sequence, offsets, frames, controls and competing reads agree.')
