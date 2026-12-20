import sys,duckdb,csv
from pathlib import Path
p=Path(sys.argv[1] if len(sys.argv)>1 else '../longreads')
c=duckdb.read_parquet(str(p/'final_classification.parquet'))
d=duckdb.read_parquet(str(p/'final_expression.parquet'))
samples=d.columns[1:]
totals=d.aggregate(','.join('sum('+s+')' for s in samples)).fetchall()[0]
with open('atlas.csv','w',newline='') as f:
 w=csv.writer(f,lineterminator='\n')
 w.writerow(['gene','stock','iPSC','NPC','CN'])
 for gene in ['LINC03112','RNF2','RING1','KDM2B','BCOR','EZH2','SMC3','MXI1','RAD21','NEUROG2']:
  expr=','.join('sum('+s+')' for s in samples)
  counts=duckdb.sql("select "+expr+" from d join c using(isoform) where associated_gene='"+gene+"'").fetchall()[0]
  if counts[0] is None:print('No assigned models',gene);continue
  for stock in ['pooled','1','2','3']:
   row=[gene,stock]
   for stage in ['iPSC','NPC','CN']:
    idx=[i for i,s in enumerate(samples) if s.split('_')[0]==stage and (stock=='pooled' or s.split('_')[1]==stock)]
    row.append(round(1e6*sum(counts[i] for i in idx)/sum(totals[i] for i in idx),4))
   w.writerow(row)
