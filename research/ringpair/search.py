import urllib.parse as u,json,subprocess as sp,time
e='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
import csv
rows=[]
for cell in ['(hESC OR "H1" OR pluripotent OR "embryonic stem")','(HAP1)']:
 term='("RING1A" OR "RING1B" OR "RING1A/B" OR "RING1AB" OR "RNF2" OR "RING1") AND '+cell+' AND "Homo sapiens"[Organism] AND gse[ETYP] AND "expression profiling by high throughput sequencing"[DataSet Type]'
 print(term)
 ids=json.loads(sp.check_output(['curl','-fsSL',e+'esearch.fcgi?db=gds&retmode=json&retmax=100&term='+u.quote(term)]))['esearchresult']['idlist']
 print(ids)
 if ids:
  time.sleep(.5)
  obj=json.loads(sp.check_output(['curl','-fsSL',e+'esummary.fcgi?db=gds&retmode=json&id='+','.join(ids)]))['result']
  for x in ids:
   r=obj[x]
   labels=[q['title'] for q in r.get('samples',[]) if any(y in q['title'].lower() for y in ['ring1','rnf2','ring 1'])]
   print(r['accession'],r['title'][:55],labels[:3])
   rows.append([cell,r['accession'],r['title'],len(r.get('samples',[])),len(labels)])
 time.sleep(.5)
with open('search.csv','w',newline='') as f:
 w=csv.writer(f,lineterminator='\n')
 w.writerow(['cell_query','series','title','sample_titles','ring_titles'])
 w.writerows(rows)
