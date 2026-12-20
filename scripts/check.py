"""Check the reported results with local files only. Run without -O."""
from pathlib import Path
from collections import Counter
import csv, re
if not __debug__:
    raise SystemExit("Run Python without -O")
root = Path(__file__).resolve().parents[1]
def rows(name):
    with (root/'research'/(name+'.csv')).open(newline='') as f:
        return list(csv.DictReader(f))
def sums(data,*keys):
    return tuple(sum(int(r[k]) for r in data) for k in keys)
for stage,expected in [('iPSC',(9,268)),('NPC',(28,231)),('CN',(403,105))]:
    group=[r for r in rows('longreads/samples') if r['sample'].startswith(stage+'_')]
    a,b=sums(group,'with_recipe','without_recipe')
    assert (a,b)==expected
    p,=[r for r in rows('longreads/groups') if r['stage']==stage and r['line']=='pooled']
    assert float(p['percent_within_two'])==round(100*a/(a+b),2)
    print(stage,a,a+b,p['percent_within_two']+'%')
for label,start,n,up in [('QC','NPC',18,15),('matched_clones','NPC',12,8),('matched_clones','iPSC',9,2)]:
    x,=[r for r in rows('public_methods/donor_summary') if (r['filter'],r['comparison'],r['denominator'],r['minimum'])==(label,start,'all','5')]
    assert (int(x['pairs']),int(x['higher']))==(n,up)
for metric in ['recipe','shared']:
    r,=[x for x in rows('neural/coverage_comparison') if (x['study'],x['start'],x['metric'])==('SRP056822','iPSC',metric)]
    assert r['groups']==r['increased']=='12'
met=rows('neural/metabolic')
assert len(met)==4 and all(r['down']==r['pairs']=='34' for r in met)
assert sums(rows('mouse/verified'),'pairs')==(373306028,)
assert sums(rows('othercells/longsummary'),'reads','A_both','Aspan_both')==(12388039,9,6)
assert sums(rows('frames/summary'),'distinct_21','strong_A','strong_B','strong_other')==(135,3,1,1)
audit=rows('spectra/audit')
assert len(audit)==12 and sums(audit,'all_level_scans','candidate_scans')==(905145,26028)
hits=[r for r in rows('spectra/scores') if r['target'] in ('A','B') and r['passes_screen']=='True' and float(r['shuffle_tail'])<=.01]
assert Counter(r['target'] for r in hits)==dict(A=9,B=1)
comp=rows('spectra/competition')
assert len(comp)==10 and all(float(r['top_score'])>float(r['query_score']) for r in comp)
assert Counter((r['file'],r['scan'],r['query']) for r in comp)==Counter((r['file'],r['scan'],r['peptide']) for r in hits)
print('Summary tables passed')
missing=[]
for f in root.rglob('*.md'):
    for url in re.findall(r'\]\(([^)\s]+)\)',f.read_text()):
        if not url.startswith(('http:','https:','#')) and not (f.parent/url.split('#')[0]).exists():
            missing.append((str(f.relative_to(root)),url))
for line in (root/'research/history/files.txt').read_text().splitlines():
    if not (root/line).is_file():missing.append(('history',line))
assert not missing,missing
print('Local links and historical file list passed')
