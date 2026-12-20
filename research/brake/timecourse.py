"""Compare whole gene RNA with local coverage. Use GSE104690 normalized TPM."""
import csv,gzip,sys
ids={'6045':'RNF2','6015':'RING1','101928092':'LINC03112','84678':'KDM2B','54880':'BCOR','2146':'EZH2'}
with gzip.open(sys.argv[1],'rt') as f:
 data={r['GeneID']:r for r in csv.DictReader(f,delimiter='\t') if r['GeneID'] in ids}
assert len(data)==len(ids)
rows=[r for r in csv.DictReader(open('runs.csv')) if r['study']=='SRP119523']
assert len(rows)==25
with open('tpm.csv','w',newline='') as f:
 w=csv.writer(f,lineterminator='\n')
 w.writerow(['sample','run',*ids.values()])
 for r in rows:
  w.writerow([r['sample'],r['run'],*[data[k][r['sample']] for k in ids]])
