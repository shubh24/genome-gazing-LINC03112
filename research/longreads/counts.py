import duckdb,csv
from collections import defaultdict
d=duckdb.read_parquet('final_expression.parquet')
ids=['PB.107472.768','PB.107472.770']
models=duckdb.read_parquet('final_classification.parquet')
matched=models.filter("associated_gene ilike '%LINC03112%'").project("isoform").fetchall()
assert sorted(x[0] for x in matched)==ids
rows=[d.filter("isoform='"+i+"'").fetchall() for i in ids]
assert all(len(x)==1 for x in rows)
totals=d.aggregate(','.join('sum('+s+')' for s in d.columns[1:])).fetchall()[0]
groups=defaultdict(lambda:[0,0,0])
with open('samples.csv','w') as f:
 w=csv.writer(f);w.writerow(['sample','with_recipe','without_recipe','table_total','percent_within_two','with_per_million','without_per_million'])
 for s,a,b,n in zip(d.columns[1:],rows[0][0][1:],rows[1][0][1:],totals):
  w.writerow([s,a,b,n,round(100*a/(a+b),2),round(1e6*a/n,3),round(1e6*b/n,3)])
  stage,l,*_=s.split('_')
  for k in [(stage,l),(stage,'pooled')]:
   for i,x in enumerate([a,b,n]):groups[k][i]+=x
with open('groups.csv','w') as f:
 w=csv.writer(f);w.writerow(['stage','line','with_recipe','without_recipe','table_total','percent_within_two','with_per_million','without_per_million','both_per_million'])
 for (stage,l),(a,b,n) in groups.items():
  w.writerow([stage,l,a,b,n,round(100*a/(a+b),2),round(1e6*a/n,3),round(1e6*b/n,3),round(1e6*(a+b)/n,3)])
