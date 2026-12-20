import csv,statistics
from pathlib import Path
def rows(f):return list(csv.DictReader(open(f)))
stages=['Stem cells','Neural precursors','Neurons']
with open('stage_summary.csv','w') as out:
 w=csv.writer(out);w.writerow(['species','stage','test','sample1_rate','sample2_rate','mean_recipe_per100M','mean_shared_per100M','recipe_fold_vs_stem','shared_fold_vs_stem','recipe_shared_ratio_relative_to_stem'])
 def table(species,label,data,recipe,total,shared=None):
  assert len(data)==6
  for i,stage in enumerate(stages):
   a=data[i*2:i*2+2]
   rates=lambda col:[1e8*int(r[col])/int(r[total]) for r in a]
   x=rates(recipe);m=statistics.mean(x)
   b=statistics.mean(rates(shared)) if shared else None
   if not i:stem=m;other=b
   vals=[*x,m,b,m/stem,b/other if b else None,m/stem/(b/other) if b else None]
   row=[species,stage,label]+[round(v,4) if v!=None else '' for v in vals]
   w.writerow(row);print(*row)
 for k,mode in [('21','all'),('30','all'),('21','distinct')]:
  data=[r for r in rows('human_counts.csv') if r['strand']=='sense' and r['mode']==mode and r['k']==k]
  table('Human',k+' '+mode,data,'recipe','reads','last')
  if mode=='all' and k=='21':table('Human','600 shared',data,'recipe','reads','common600')
 table('Human','trimmed',rows('human_check.csv'),'recipe_trimmed','reads','shared_trimmed')
 for field in ['total30','total40','distinct30']:table('Mouse',field,rows('mouse129.csv'),field,'pairs')
 table('Mouse','both ends',rows('mouse_location.csv'),'both_reads','pairs')
