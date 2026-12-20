from process import *
from statistics import median
groups=collections.defaultdict(list)
def meta(r,k):
 return re.search(k+';;([^|]+)',r['attrs'])[1]
for r in read('summary.tsv'):
 study=r['study'];t=r['title']
 if study=='SRP094424': label=meta(r,'cell type')
 elif study=='SRP140509': label=t.split()[-1]
 elif study=='SRP041159': label=meta(r,'time')
 elif study=='ERP104602': label=meta(r,'disease')+' '+meta(r,'cell_type')
 elif study=='SRP191503' and 'KO' not in t: label=t.split('-')[0]
 elif study=='SRP152979' and re.match(r'day\d+.RNA.Rep',t):label=t.split('.')[0]
 elif study=='SRP068078' and t.startswith(('hESC ','cardiomyocyte ')):label=t.split()[0]
 elif study=='SRP082460' and '_C_' in t:label=t.split('_C_')[0]
 elif study=='SRP126289': label=meta(r,'cell type')
 else:continue
 groups[study,label].append(r)
with open('comparison.csv','w') as f,open('runs.csv','w') as g:
 w=csv.writer(f);w.writerow('study group runs positive marker total other2609105 other2570010 share mean_rate median_rate'.split())
 v=csv.writer(g);v.writerow(['group']+list(r))
 for (study,label),a in sorted(groups.items()):
  for s in a:v.writerow([label]+list(s.values()))
  m,n,o,p=[sum(int(s[k]) for s in a) for k in ['marker','sum','other1','other2']]
  rates=[1e8*int(s['marker'])/int(s['n']) for s in a]
  w.writerow([study,label,len(a),sum(x>0 for x in rates),m,n,o,p,round(m/n,3) if n else '',round(sum(rates)/len(a),2),round(median(rates),2)])
