"""Offline checks of the saved summaries, reference windows and earlier results."""
import csv
from pathlib import Path

def read(name):
    with (Path(__file__).parent/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))

sources=read('sources')
assert len(sources)==11 and all(len(x['sha256'])==64 for x in sources)
rates=read('rates')
assert len(rates)==8
for r in rates:
    assert int(r['gene_hits'])==0 and min(int(r[k]) for k in ['GAPDH_rows','XG_rows'])>0
    if r['table'].endswith('sites'):
        assert int(r['terminal_hits'])==0
        assert (int(r['rows']),int(r['locus_hits']))==((207316,1) if r['table'].startswith('counts') else (141950,0))
    else:
        assert int(r['rows'])==17226
intervals=read('intervals')
for p in ['0','150','500']:
    spans=[(int(r['start0']),int(r['end0'])) for r in intervals if r['padding']==p]
    assert all(2567292<=a<b<=2583663 for a,b in spans)
    assert all(b<=c for (_,b),(c,_) in zip(spans,spans[1:]))
    assert all(b<=2576062 or a>=2576094 for a,b in spans)
    if p=='150':
        assert len(spans)==7 and sum(y-x for x,y in spans)==12802
samples={(r['study'],r['stage']):int(r['groups']) for r in read('../synthesis/samples')}
totals=read('totals')
libs=read('library')
assert len(totals)==56 and len(libs)==len(samples)==8
for r in libs:
    assert int(r['groups'])==samples[r['study'],r['stage']]
    assert int(r['marker'])+int(r['alt'])<=int(r['joins'])
    assert 0<int(r['all_intron_bases'])<int(r['total'])
    vals={x['interval']:int(x['aligned_base_sum']) for x in totals if x['study']==r['study'] and x['stage']==r['stage']}
    assert vals['low']+vals['high']==vals['i150']
    assert vals['i0']>=vals['i150']>=vals['i500']>0
changes=read('changes')
controls=read('controls')
assert len(changes)==162 and len(controls)==210
for r in changes+controls:
    assert int(r['up'])+int(r['tie'])<=int(r['eligible'])<=int(r['paired'])
    assert bool(r['median_fold'])==(int(r['eligible'])>0)
ref={(r['study'],r['start'],r['end'],r['numerator']):r for r in read('../synthesis/changes') if r['denominator']=='total'}
for r in changes:
    if r['numerator'] in ('A','shared') and r['denominator']=='total' and r['min_bases']=='0':
        x=ref[r['study'],r['start'],r['end'],r['numerator']]
        assert all(x[k]==r[k] for k in ('eligible','up','median_fold'))
for s,fold,i,shared,gl,mark,j,p,q in [
    ('GSE67528','1.5156','1.3811','1.448','1.3851','1.5331','2.4274',11,9),
    ('GSE106589','1.7039','1.1242','1.271','1.1443','1.7829','2.2015',17,14)]:
    c={(r['numerator'],r['denominator']):r for r in changes if r['study']==s and r['start']=='NPC' and r['mask']=='i150' and r['min_bases']=='500'}
    assert c['A','i150']['median_fold']==fold and int(c['A','i150']['up'])==p
    assert c['i150','total']['median_fold']==i and c['shared','i150']['median_fold']==shared
    g={(r['marker'],r['normalization']):r for r in controls if r['study']==s and r['start']=='NPC' and r['min_joins']!='1'}
    assert g['all_i','per_total']['median_fold']==gl and g['marker','per_local']['median_fold']==mark
    assert g['marker','relative']['median_fold']==j and int(g['marker','relative']['up'])==q
print('RNA lifetime table, coverage, overlap and library checks passed')
