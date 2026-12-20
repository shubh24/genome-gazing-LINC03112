from pathlib import Path
import csv,json,hashlib
ref=json.load(open('neuron/region.json'))['dna'].upper().translate(str.maketrans('ACTG','TGAC'))[::-1][60:189]
db={r['run_accession']:r for r in csv.DictReader(open('aws-runs/expected.tsv'),delimiter='\t')}
rows=[]
for i in [13,14,17,18,21,22]:
 id='SRR56809'+str(i)
 p=Path({13:'stem',21:'neuron'}.get(i,'aws-runs/'+id+'-results'))
 n=int(db[id]['read_count'])
 if i not in (13,21):
  info=json.load(open(p/'verified.json'))
  assert info['reads']==n and hashlib.sha256((p/'candidates.tsv').read_bytes()).hexdigest()==info['matches_sha256']
 assert (p/'status.txt').read_text().splitlines()[-1]=='total '+str(n)
 seqs=[s.split()[2] for s in (p/'candidates.tsv').read_text().splitlines()]
 row=[id,db[id]['sample_title'],n]
 for k in [21,30]:
  matches=[s for s in seqs if any(s[j:j+k] in ref for j in range(len(s)-k+1))]
  if i not in (13,21) and k==21:assert len(matches)==info['internal'] and len(set(matches))==info['internal_distinct']
  row.extend([len(matches),len(set(matches)),1e8*len(matches)/n,1e8*len(set(matches))/n])
 rows.append(row);print(*row)
with open('stage-comparison.csv','w') as f:
 w=csv.writer(f);w.writerow(['run','sample','reads']+[field+str(k) for k in (21,30) for field in ['raw','distinct','raw_per100M_','distinct_per100M_']]);w.writerows(rows)
for i in (0,1):
 print(i+1,'raw,distinct change in percent at 21 and 30',*[round(100*(rows[i+4][k]/rows[i+2][k]-1),2) for k in (5,6,9,10)])
