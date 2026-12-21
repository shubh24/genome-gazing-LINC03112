"""Extract the authors' count and the reported peptide sequences. No spectra needed."""
import csv,hashlib,sys,zipfile,xml.etree.ElementTree as ET,subprocess,collections
from pathlib import Path
D=Path(sys.argv[1])
def write(file,fields,data):
 with open(file,'w',newline='') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(fields.split());w.writerows(data)
def check(r):
 p=D/r['file']
 if not p.exists():subprocess.run(['curl','-fsSL','--retry','4','--retry-all-errors',r['url'],'-o',p],check=True)
 assert p.stat().st_size==int(r['bytes'])
 assert hashlib.sha1(p.read_bytes()).hexdigest()==r['sha1']
 return p
for r in csv.DictReader(open('study.csv')):check(r)
z=zipfile.ZipFile(D/'Liste_counts.xlsx')
strings=[x.text for x in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('.//{*}t')]
table=[]
for row in ET.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('.//{*}row'):
 vals={c.get('r'):strings[int(c.findtext('{*}v'))] if c.get('t')=='s' else c.findtext('{*}v') for c in row.findall('{*}c') if c.findtext('{*}v')}
 if vals.get('A44')=='Sarcoplasmic/endoplasmic reticulum calcium ATPase 2':
  for i,c in enumerate('BCDEFG'):
   table.append([i//2+1,'APP' if i%2 else 'FE65',vals.get(c+'44','0'),vals['Q44'],vals['R44']])
assert len(table)==6
write('workbook.csv','replicate bait reported_SERCA2_count normalized_ratio_reported t_test_reported',table)
samples=[]
for r in csv.DictReader(open(D/'PXD000437_community_annotated.sdrf.tsv'),delimiter='\t'):
 assert r['characteristics[organism]']=='Homo sapiens' and r['characteristics[organism part]']=='occipital cortex'
 samples.append([r['assay name'],r['characteristics[biological replicate]'],r['comment[fraction identifier]'],{'GST-APP secreted domain':'APP','GST-FE65':'FE65'}[r['factor value[bait]']]])
assert len(samples)==len({x[0] for x in samples})==60
write('samples.csv','run replicate fraction bait',samples)
hits=[];counts=collections.Counter()
targets=['MQSLISPVTK','AILVALFIFAILLILYVILWYICR','DVDCDHGI','MVITSENDEDR','EESVLAMLGIIGTILNLIVIIFVYIYTTL']
for r in csv.DictReader(open('files.csv')):
 if not r['file'].endswith('.csv'):continue
 p=check(r)
 for x in csv.DictReader(p.open()):
  counts[p.name]+=1
  if x['accession']=='P16615' or x['seq'].replace('I','L') in {t.replace('I','L') for t in targets}:
   hits.append([p.name,x['accession'],x['file'].split('.')[0],x['seq'],x['mass'],x['charge'],x['unique'],x['score']])
write('published.csv','source accession dat seq mz charge unique score',hits)
write('reports.csv','source rows',sorted(counts.items()))
print(sum(counts.values()),'peptide entries',len(hits),'matches')
