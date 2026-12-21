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
binding=rows('switch/binding')
assert len(binding)==16 and len({r['sample'] for r in binding})==4
assert all(int(r['within5kb'])==0 for r in binding)
assert min(int(r['nearest_distance']) for r in binding if r['model']=='with' and r['chrom']=='chrX')==30132
org={(r['day_a'],r['day_b']):r for r in rows('need/organoids') if r['subset']=='paired' and r['metric']=='recipe'}
assert org['0','11']['up']=='5' and org['11','31']['down']=='12'
sensitivity=[r for r in rows('need/sensitivity') if r['day_a']=='11']
assert sums(sensitivity,'exclusion_sets')==(17296,) and min(int(r['down']) for r in sensitivity)==9
tails=rows('product/tails')
assert len(tails)==38 and sum(r['residues36_42']=='VDCDHGI' for r in tails)==37
assert [int(r['gap_to_join']) for r in rows('decay/position')]==[182,195]
pairs=[r for r in rows('decay/pairs') if min(int(r['total'+k]) for k in ['0','4','30'])>=20]
assert len(pairs)==1568 and sum(float(r['share30'])>float(r['share0']) for r in pairs)==1083
assert max(int(r['marker']) for r in rows('decay/screen'))==2
print('Mechanism checks passed')
variants=rows('natural/variants')
assert len(variants)==44
assert {(r['id'],r['alt'],r['A_site'],r['AC'],r['AN']) for r in variants if r['effect']=='early_stop' and r['filter']=='PASS' and r['nhomalt']=='0'}=={('rs1313712262','T','30','8','151886'),('rs2046169077','T','26','1','151822')}
assert any(r['id']=='rs2046169388' and r['B_change']=='Q45*' and r['effect']=='same' for r in variants)
assert len(rows('natural/phenotypes'))==5 and all(r['ensembl_phenotype_entries']=='0' for r in rows('natural/phenotypes'))
losses=rows('disruption/losses')
assert len(losses)==71 and min(int(r['length']) for r in losses)==1982244
assert Counter(r['status'] for r in rows('disruption/animals'))==dict(aligned=38,gap=8,missing=3,discontinuous=2)
anchors=[r for r in rows('location/windows') if r['frame']=='A' and r['length']=='19']
assert len(anchors)==39 and all((r['first'],r['last'])==('11','29') for r in anchors)
assert len(rows('celltypes/runs'))==47 and len(rows('regulators/peaks'))==41
nuc={r['stage']:float(r['mean_tpm']) for r in rows('production/summary') if r['fraction']=='nuc'}
assert round(nuc['npc']/nuc['hesc'],2)==6.52
print('Natural variants and cell studies passed')
small=rows('bothcopies/genotypes')
assert len(small)==31 and all(r['homozygotes']=='0' for r in small)
assert len(rows('bothcopies/brackets'))==4
group_calls=rows('copyloss/groups')
assert len(group_calls)==6
for sample_set,n in [('all','1'),('non_neuro','1'),('controls_and_biobanks','0')]:
    subset=[r for r in group_calls if r['subset']==sample_set]
    assert len(subset)==2 and all(r['homozygous']==n for r in subset)
dels=[r for r in rows('copyloss/overlap') if r['SVTYPE']=='DEL' and int(r['N_HOMALT'])]
assert {int(r['end'])-int(r['pos']) for r in dels}=={7000,126141}
assert all(int(r['pos'])<2584026 and int(r['end'])>=2584154 for r in dels)
clinical=rows('copyloss/clinical')
assert len(clinical)==7 and min(int(r['genes']) for r in clinical)==26
assert all(int(r['end1'])>2781479 and r['reported_copy_number']=='0' for r in clinical)
assert Counter(r['flank'] for r in rows('rnaalleles/counts'))=={'8':5,'10':5,'12':5} and sums(rows('rnaalleles/counts'),'alternate')==(0,)
assert len([r for r in rows('healthlinks/results') if r['source']=='GWAS' and r['result']=='0'])==5
assert rows('animalcheck/summary')[0]['exact_count']=='1'
print('Two-copy and follow-up checks passed')
import xml.etree.ElementTree as ET
ET.parse(root/'research/brake/timecourse.svg')
brake={r['run']:r for r in rows('brake/runs')}
assert len(brake)==53 and len(rows('brake/binding'))==13
series=[brake['SRR'+str(i)] for i in range(6144792,6144799)]
for key,fold in [('recipe',10.63),('shared',1.80)]:
    assert round(float(series[5][key])/float(series[0][key]),2)==fold
audit=rows('rnfcheck/profiles')
assert len(audit)==25
for r in audit:
    assert abs(float(r['A'])-float(brake[r['run']]['recipe']))<.001
donors={x['gene']:x for x in rows('neuralreg/donors') if x['start']=='iPSC' and x['end']=='Neuron'}
assert donors['KDM2B']['down']==donors['LINC03112']['up']=='12' and donors['RNF2']['down']=='4'
assert len(rows('finished/summary'))==10 and all(r['exact']==r['end8_IL']=='0' for r in rows('finished/summary'))
print('Regulation and peptide catalog checks passed')

# Mouse GSE222464. Recompute rates and cross-check labels and intervention results.
import hashlib,sys
mouse_dir = root/'research/gse222464'
sys.path.insert(0,str(mouse_dir))
from summarize import contrasts
from windows import summarize as summarize_windows
from audit import test as check_boundaries
check_boundaries()
assert hashlib.sha256((root/'research/mouse/window.txt').read_bytes()).hexdigest()=='138eed323a8a746317735c26820ce36656d3198fbeda4bdc436a8cb3e51224a4'
ET.parse(mouse_dir/'rates.svg')
data=rows('gse222464/counts')
lookup={r['run']:r for r in data}
assert len(data)==len(lookup)==18 and sums(data,'pairs')==(423465715,)
assert sums(data,'candidates','A30','A129','A129_first21')==(52486,2523,367,185)
archives=rows('mouse_kdm2b/manifest')+rows('mouse_rnf2/manifest')
assert len(archives)==18 and {r['run'] for r in archives}==set(lookup)
assert sums(archives,'bytes')==(42052149132,)
assert all(re.fullmatch('[a-f0-9]{32}',r['md5']) for r in archives)
with (mouse_dir/'runs.tsv').open() as f:
    runs={r['run_accession']:r for r in csv.DictReader(f,delimiter='\t')}
assert set(runs)==set(lookup)
for run,r in lookup.items():
    assert r['pairs']==runs[run]['read_count'] and int(r['pairs'])*300==int(runs[run]['base_count'])
    assert (r['condition']=='control')==('Ctrl' in runs[run]['sample_title'])
    assert int(r['A30'])>=int(r['A40'])>=int(r['A60'])>=int(r['A90'])>=int(r['A129'])>0
    assert int(r['A_join'])>=int(r['A_first21'])>=int(r['A129_first21'])>0
    assert int(r['covered'])==129 and re.fullmatch('[a-f0-9]{64}',r['pairfile_sha256'])
    assert float(r['per100M'])==round(1e8*int(r['A30'])/int(r['pairs']),4)
assert [{k:str(v) for k,v in r.items()} for r in contrasts(data)]==rows('gse222464/summary')
windows_data=[{**lookup[r['run']],**{i:int(r[str(i)]) for i in range(1,101)}} for r in rows('gse222464/window_counts')]
assert len(windows_data)==18
assert [list(map(str,r)) for r in summarize_windows(windows_data)]==[list(r.values()) for r in rows('gse222464/windows')]
for r in rows('mouse_rnf2/verified'):
    assert all(lookup[r['run']][k]==r[k] for k in ('pairs','candidates','pairfile_sha256'))
assert sums(rows('mouse_rnf2/control'),'join2_5')==(250,)
for name in ('mouse_kdm2b','mouse_rnf2'):
    joins=rows(name+'/local_joins')
    for run in {x['run'] for x in joins}:
        common=[x for x in joins if x['run']==run and x['donor_last']=='492712' and x['acceptor_first'] in ('493313','493317')]
        assert sums(common,'pairs','A30_same_pair')==tuple(int(lookup[run][k]) for k in ('first21','A_first21'))
kdm=rows('mouse_kdm2b/junctions')
assert len(kdm)==14
for r in kdm:
    assert lookup[r['run']]['pairs']==r['pairs']
    assert (r['group']=='Ctrl')==(lookup[r['run']]['condition']=='control')
for r in rows('mouse_kdm2b/support'):
    assert lookup[r['run']]['A30']==r['A30']
print('Mouse GSE222464 checks passed')

# Recheck PXD002815 and independent HeLa and neural RNA data.
ET.parse(root/'research/sercacheck/context.svg')
series=rows('sercacheck/files')
assert sums(series,'spectra','measurements_examined','blocks')==(44485,173,179)
for table,counts in [('scores',(2,1,0)),('strict',(0,0,0))]:
    data=rows('sercacheck/'+table)
    assert len({(x['file'],x['scan']) for x in data})==len(data)==173
    assert Counter(x['label'] for x in data)=={'A':91,'TUNAR':70,'pump':12}
    for lab,expected in [('A',counts),('TUNAR',(0,0,0)),('pump',(2,2,2))]:
        hits=[x for x in data if x['label']==lab]
        stage1=[x for x in hits if int(x['initial'])]
        stage2=[x for x in stage1 if float(x['shuffle_tail'])<=.01]
        stage3=[x for x in stage2 if not x['best_score'] or float(x['score'])>float(x['best_score'])]
        assert (len(stage1),len(stage2),len(stage3))==expected
        assert [x for x in hits if int(x['survives'])]==stage3
d=rows('sercacheck/hela')
assert len(d)==12 and all(float(r['TUNAR'])==float(r['targetX'])==float(r['targetY'])==0 for r in d)
d=[x for x in rows('sercacheck/donors') if x['start']=='iPSC' and x['end']=='Neuron']
assert {x['gene']:int(x['up']) for x in d}=={'LINC03112':12,'TUNAR':0,'ATP2A2':2}
assert all(int(x['down'])+int(x['up'])==12 for x in d)
assert len(rows('sercacheck/fractions'))==24
print('HeLa protein and RNA checks passed')
import subprocess
for subdir in ('tunar','brainserca'):
    subprocess.run([sys.executable,'check.py'],cwd=root/'research'/subdir,check=True)
subprocess.run([sys.executable,'verify.py'],cwd=root/'research/ringpair',check=True)
extra=rows('sercacheck/expanded')
assert sums(extra,'candidates','above_target','above_and_pass')==(175184,1,0)
assert [int(r['cuts']) for r in rows('sercacheck/tolerance')]==[6,6,3,1,0]
print('Additional brain spectrum comparison passed')
target=[r for r in rows('brainserca/candidates') if r['group']=='LINC03112']
assert len({(r['run'],r['scan']) for r in target})==1604
pump=rows('brainserca/calibration')
assert [sum(r[k]=='True' for r in pump) for k in ('passes','alternate')]==[8,9]
print('Human brain results verified')
subprocess.run([sys.executable,'check.py'],cwd=root/'research/sercamodel',check=True)
for script in ('check_pairs.py','quality_check.py','check.py'):
    subprocess.run([sys.executable,script],cwd=root/'research/sarcolipin',check=True)
subprocess.run([sys.executable,'check.py'],cwd=root/'research/synthesis',check=True)
subprocess.run([sys.executable, str(root/'scripts/guide.py'), '--check'], check=True)
for module in ('initiation','initiation/audit','startfactors','turnover','animalstarts'):
    subprocess.run([sys.executable,'check.py'],cwd=root/'research'/module,check=True)
for module in ('kozak_mammals','kozak_apes','kozak_outgroups','kozak_measure','kozak'):
    subprocess.run([sys.executable,'check.py'],cwd=root/'research'/module,check=True)
for module in ('aend','acontrols','aidentity','aintact','amembrane','aneural','aprotein','framepost'):
    subprocess.run([sys.executable,'check.py'],cwd=root/'research'/module,check=True)
for module in ('pondaudit','pondfish'):
    subprocess.run([sys.executable,'check.py'],cwd=root/'research'/module,check=True)
for module in ('aneurons','afractions','aintactdev','aextension','adeep','aneuralfractions','areader','apumps','abond'):
    subprocess.run([sys.executable,'check.py'],cwd=root/'research'/module,check=True)

# E107 and E109 repeat searches in earlier files. Check that the sample sets agree.
neuron_runs={r['file'].removesuffix('.raw') for r in rows('aneurons/coverage') if r['group']=='NGN2'}
assert len(neuron_runs)==6
for search in ('ngout','ngfree','nggel'):
    repeat_runs={r['run'] for r in rows('areader/counts') if r['search']==search and r['run']!='pooled'}
    assert repeat_runs==neuron_runs
def peak_files(module,group):
    return {r['file']:int(r['spectra']) for r in rows(module+'/coverage') if r.get('group',group)==group}
hues9=peak_files('aintactdev','HUES9_hypothalamic')
assert len(hues9)==2 and sum(hues9.values())==34397
assert peak_files('abond','HUES9_hypothalamic')==hues9
print('Repeated neural sample sets agree')
for module in ('aformula','aactin','amixture','amotoractin','aretention','atwins'):
    subprocess.run([sys.executable,'check.py'],cwd=root/'research'/module,check=True)
subprocess.run([sys.executable,'draw.py','--check'],cwd=root/'research/aformula',check=True)
# The two studies use different numbers for the same modified A fragment.
brain_form=next(r for r in rows('afractions/forms') if r['form']=='18')
motor_form=next(r for r in rows('aneuralfractions/forms') if r['form']=='5')
for key in ('target','sequence','oxidized','acetylated','neutral_Da'):
    assert brain_form[key]==motor_form[key]
old_brain=[r for r in rows('afractions/proxi_scores') if r['form']=='18' and r['top']=='50']
old_motor=[r for r in rows('aneuralfractions/scores') if r['form']=='5' and r['min_pct']=='1']
assert Counter(r['assignment'] for r in old_brain)=={'unassigned':21,'other':8}
assert Counter(r['role'] for r in old_motor)=={'unassigned':71,'alternate':2}
assert len({r['index'] for r in old_brain})==29
assert len({r['index'] for r in old_motor})==73
print('Original brain and motor neuron subsets for the modified A start agree')

# E116 and E117 use different samples and tests.
for module in ('afishreading','acoremap'):
    subprocess.run([sys.executable,'check.py'],cwd=root/'research'/module,check=True)
subprocess.run([sys.executable,'end_chart.py','--check'],cwd=root/'research/afishreading',check=True)

# The rat protein screens use the same E067 prediction.
rn,=[r for r in rows('animalstarts/sequences') if r['assembly']=='rn7']
hm,=[r for r in rows('animalstarts/sequences') if r['assembly']=='hg38']
ref,=rows('aratintact/reference')
assert ref['protein']+'*'==rn['prediction']
assert len(ref['protein'])==42 and ref['context_sha256']==rn['context_sha256']
assert [i for i,(x,y) in enumerate(zip(rn['prediction'],hm['prediction']),1) if x!=y]==[3,5,12,18,36,42]
base=[float(r['neutral_da']) for r in rows('aratintact/targets') if r['form']=='base']
assert len(base)==3 and all(abs(x-float(rows('aratcell/mass')[0]['prediction_Da']))<0.00001 for x in base)
pieces={r['piece']:r['sequence'] for r in rows('aratpieces/masses')}
assert ref['protein']==pieces['start']+pieces['middle']+pieces['end']
print('Rat sequence and predicted intact masses agree')
for module in ('aratintact','aratpieces','aratcell','arattarget','aratslices','aratbiever','apause35','adapairs','amouse35'):
    subprocess.run([sys.executable,'check.py'],cwd=root/'research'/module,check=True)
subprocess.run([sys.executable,'check.py'],cwd=root/'research/afishraw',check=True)
subprocess.run([sys.executable,'rat_reading.py','--check'],cwd=root/'research/arattarget',check=True)
subprocess.run([sys.executable,'check.py'],cwd=root/'research/alibrary',check=True)
