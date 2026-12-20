from pathlib import Path
from collections import defaultdict
from statistics import mean,median
import gzip,csv,sys,math
genes={'6045':'RNF2','6015':'RING1','101928092':'LINC03112','84678':'KDM2B','54880':'BCOR','2146':'EZH2'}
def tpm(p):
 with gzip.open(p,'rt') as f:
  ds={genes[x['GeneID']]:x for x in csv.DictReader(f,delimiter='\t') if x['GeneID'] in genes}
  assert len(ds)==len(genes)
  return ds
def tab(p):return csv.DictReader(open(p),delimiter='\t')
d=tpm(sys.argv[1])
names={r['sample_title']:r['sample_alias'] for r in tab('../../human71/SRP109126.tsv')}
with open('fractions.csv','w',newline='') as f:
 w=csv.writer(f,lineterminator='\n')
 w.writerow('gene fraction stage TPM1 TPM2 mean'.split())
 for gene,x in d.items():
  for frac in ['cyto','nuc']:
   for stage in ['hesc','npc','neu14','neu50']:
    values=[float(x[names[f'{stage}_{frac}_rep{i}']]) for i in (1,2)]
    w.writerow([gene,frac,stage,*values,round(mean(values),5)])
d=tpm(sys.argv[2])
aliases={r['run_accession']:r['sample_alias'] for r in tab(sys.argv[3])}
groups=defaultdict(list)
for r in csv.DictReader(open(sys.argv[4])):
 if r['study']=='SRP056822':groups[r['unit'],r['stage']].append(aliases[r['run']])
units=sorted({k for k,s in groups})
assert len(units)==12 and len(groups)==36
with open('donors.csv','w',newline='') as f:
 w=csv.writer(f,lineterminator='\n')
 w.writerow('gene start end donors up down equal median_before median_after'.split())
 for gene,x in d.items():
  for s,t in [('iPSC','NPC'),('NPC','Neuron'),('iPSC','Neuron')]:
   pairs=[tuple(mean(float(x[g]) for g in groups[k,stage]) for stage in (s,t)) for k in units]
   w.writerow([gene,s,t,len(pairs),sum(a<b for a,b in pairs),sum(a>b for a,b in pairs),sum(a==b for a,b in pairs),*[round(median(z),4) for z in zip(*pairs)]])
def ranks(x):
 return [sum(a<b for a in x)+sum(a==b for a in x)/2 for b in x]
from statistics import correlation
from collections import Counter
cov=defaultdict(Counter)
for r in csv.DictReader(open(sys.argv[4])):
 if r['study']=='SRP056822':
  cov[r['unit'],r['stage']].update({k:float(r[k]) for k in ['recipe','shared','total']})
def value(k,s,label):
 y=cov[k,s]
 return y[label]/y['total'] if label!='ratio' else y['recipe']/y['shared']
with open('rank.csv','w',newline='') as f:
 w=csv.writer(f,lineterminator='\n')
 w.writerow(['gene','recipe','shared','ratio'])
 for gene,x in d.items():
  fold=[mean(float(x[g]) for g in groups[k,'Neuron'])/mean(float(x[g]) for g in groups[k,'iPSC']) for k in units]
  row=[gene]
  for label in ['recipe','shared','ratio']:
   signal=[value(k,'Neuron',label)/value(k,'iPSC',label) for k in units]
   row.append(round(correlation(ranks(fold),ranks(signal)),4))
  w.writerow(row)
