"""Run offline from research/animalstarts. Inputs are only the saved summaries."""
import csv,re
from collections import Counter
from pathlib import Path

def rows(name):
 with open(name+'.csv') as f:return list(csv.DictReader(f))
def nums(v,k):
 return [int(r[k]) for r in v]
def total(v,k):
 return sum(nums(v,k))

seq=rows('sequences')
assert [int(r['matching_residues']) for r in seq]==[42,42,41,36,42,39]
for i,r in enumerate(seq):
 assert int(r['last'])-int(r['first'])==128
 assert r['prediction'][-1]=='*' and '*' not in r['prediction'][:-1] and len(r['prediction'])==43
 assert sum(a==b for a,b in zip(r['prediction'][:-1],seq[0]['prediction']))==int(r['matching_residues'])
 assert (r['triplet_minus106']=='ATG')==(i==0)
 assert ('-106:113' in r['starts_in_457'])==(i==0)
 assert all(int(x.split(':')[1])<0 for x in r['start_and_stop_offsets'].split() if i and x!='none')
assert total(rows('intervals'),'hits')==5 and total(rows('fish_words'),'matches_between_copies')==0
assert sorted(nums(rows('models'),'first_exon_overlap'))==[0,0,43,48,129,129,129,129]
assert sum(r['accession']!='none' for r in rows('alignments'))==13
clones=rows('clones')
assert {r['accession'].split('.')[0] for r in clones}=={r['accession'] for r in rows('alignments') if int(r['overlap_in_blocks'])}
complete=[r for r in clones if r['A_first_base_oriented']]
assert len(complete)==4 and len({r['clone'] for r in complete})==3
assert {r['clone'] for r in complete if r['first_ATG_is_A']=='1'}=={'ChEST566h7'}
assert next(r for r in complete if r['accession']=='BX950546.2')['A_first_base_oriented']=='98'
assert next(r for r in complete if r['accession']=='EB857143.1')['A_first_base_oriented']=='124'
f=rows('fish_rna')
assert len(f)==len({(r['sample'],r['strand']) for r in f})==210
assert {r['sample'] for r in f if r['strand']=='pos'}=={r['sample'] for r in f if r['strand']=='neg'}
for r in f:
 for key in [k for k in r if k.endswith('_bases')]:
  assert 0<=int(r[key])<=129 and bool(int(r[key]))==bool(float(r[key[:-6]+'_mean']))
for a in rows('fish_stage'):
 group=[v for v in f if all(v[k]==a[k] for k in ['study','stage','strand'])]
 assert len(group)==int(a['tracks'])
 for k in ['A1','A9','later1','later9','near1','near9','skip1']:
  assert sum(n>0 for n in nums(group,k+'_bases'))==int(a[k+'_any'])
for s in rows('fish_summary'):
 group=[v for v in f if v['study']=='PRJEB12982' and v['strand']==s['strand'] and int(s['first_stage'])<=int(v['stage'][:2])<=int(s['last_stage'])]
 assert len(group)==int(s['tracks'])
 for j in '19':
  vals=nums(group,'A'+j+'_bases')
  for n,k in [(1,'any'),(100,'over99_'),(129,'full')]:
   assert sum(x>=n for x in vals)==int(s[k+j])
 dense=[v for v in group if int(v['later1_bases'])>=100]
 assert len(dense)==int(s['later1_over99'])
 assert sum(n>0 for n in nums(dense,'A1_bases'))==int(s['A1_given_later1_over99'])
summary=rows('fish_summary')
assert nums(summary,'any1')==[0,3,18,0,0,0]
assert nums(summary,'any9')==[2,1,12,0,0,2]
assert nums(summary,'tracks')==[54,14,20]*2
assert nums(summary[:3],'later1_over99')==[12,8,16] and nums(summary[:3],'A1_given_later1_over99')==[0,2,14]
brain=[v for v in f if v['stage']=='38_90_Days-2_Years']
assert len(brain)==31 and len({r['study'] for r in brain})==4
assert nums(brain,'A1_bases').count(129)==31 and nums(brain,'A9_bases').count(129)==24
cg=rows('fish_cage')
assert len(cg)==16 and [total(cg,'clusters_'+s) for s in ['with1','with9','without1']]==[0,0,13]
assert [sum(x>0 for x in nums(cg,'signal_bases_'+s)) for s in ['with1','with9','without1']]==[4,2,16]
assert len(rows('fish_files'))==242
for n in ['fish_files','clones','sequences','refsha','intervals']:
 assert all(re.fullmatch('[0-9a-f]{64}',v) for r in rows(n) for k,v in r.items() if k.endswith('sha256'))
m=rows('mouse_ends')
assert len(m)==6 and len({v['pool'] for v in m})==3
assert nums(m,'aligned_start')==[492538]*6 and nums(m,'exact_upstream')==[3]*6
assert sorted(nums(m,'terminal_Gs'))==[4]*5+[5]
assert nums(rows('mouse_short'),'upstream10')==[0,0,0,4,0,0]
assert total(rows('mouse_short'),'upstream4')==7 and total(rows('mouse_short'),'upstream20')==0
r=rows('rat_frame')
assert len(r)==24
for t in r:
 assert sum(int(t[k]) for k in ['frame_A','frame1','frame2'])==int(t['in_window'])
 assert int(t['positions'])<=int(t['in_window'])<=int(t['all_p_sites'])
 assert int(t['control_A'])>max(int(t[k]) for k in ['control1','control2'])
main=[t for t in r if t['filter']=='distinct' and t['final_codon']=='34']
assert nums(main,'frame_A')==[1,0,1,11] and nums(main,'in_window')==[2,0,4,22]
print('Animal sequences, transcript alignments, zebrafish RNA, mouse read ends and rat frame controls passed')
