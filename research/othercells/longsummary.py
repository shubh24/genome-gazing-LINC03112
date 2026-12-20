from align import *
labels={r['run_accession']:r['sample_alias'] for r in csv.DictReader(open('mlabels.tsv'),delimiter='\t')}
with open('longsummary.csv','w') as out,open('linked.csv','w') as detail:
 w=csv.writer(out);w.writerow(['run','stage','reads','A100','Aspan','late100','join1','join2','A_both','Aspan_both','chr15'])
 v=csv.writer(detail);v.writerow('run stage record direction length feature_set recipe_start recipe_end recipe_identity recipe_matches recipe_columns best_first_acceptor chain_score chain_start chain_end chain_identity chain_matches chain_columns genomic_score'.split())
 for f in sorted(Path('.').glob('SRR146*.align.csv')):
  id=f.name.split('.')[0];a=collections.defaultdict(dict)
  if id+' Counter' not in Path('align.log').read_text():continue
  for r in csv.DictReader(open(f)):
   k=r['target'];l=int(r['start']);h=int(r['end'])
   if k.startswith('join'):
    if l>20 or h<80 or float(r['identity'])<0.85:continue
   elif h-l<100 or float(r['identity'])<0.85:continue
   a[(r['record'],r['direction'])][k]=r
  c=collections.Counter()
  reads={u:s for u,x,y,s in map(str.split,open(id+'.hits')) if (u,'+') in a or (u,'-') in a}
  for (u,d),r in a.items():
   if 'alt' in r:
    c['chr15']+=1
    if len(r)==1:continue
   s=reads[u] if d=='+' else rc(reads[u])
   best=max((align(g[3000:3172]+g[q:3895]+g[4078:4350],s),q) for q in [3772,3776])
   z,q=best;gen=align(g[3000:4350],s)
   A=r.get('A',{});span=A and int(A['start'])==0 and int(A['end'])==129
   if A:c['A100']+=1
   if span:c['Aspan']+=1
   if 'late' in r:c['late100']+=1
   j1='join1a' in r or 'join1b' in r
   if j1:c['join1']+=1
   if 'join2' in r:c['join2']+=1
   if j1 and 'join2' in r and A and z[1]<=10 and z[2]>=370 and z[7]>=0.85 and z[0]>gen[0]:
    c['A_both']+=1
    if span:c['Aspan_both']+=1
   v.writerow([id,labels[id],u,d,len(s),' '.join(sorted(r)),*[A.get(k,'') for k in ['start','end','identity','matches','columns']],q+489541,z[0],z[1],z[2],z[7],z[5],z[6],gen[0]])
  row=[id,labels[id],Path(id+'.done').read_text().split()[1]]+[c[k] for k in 'A100 Aspan late100 join1 join2 A_both Aspan_both chr15'.split()]
  print(row);w.writerow(row)
