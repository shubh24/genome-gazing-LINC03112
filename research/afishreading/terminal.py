"""Exploratory comparison to other ends. The signal at A was already known."""
from tracks import ref,split,signal
from fetch import WORK
from matched import save
from collections import defaultdict,Counter
import py2bit, pyBigWig

def compare():
 _,genes=ref('danRer7')
 refseq=py2bit.open(str(WORK/'danRer7.2bit'))
 bw=pyBigWig.open(str(WORK/'5dpf_fwd.bw'))
 pairs=[]
 last=defaultdict(int)
 for c,cds in genes:
  x,y=cds[-1]
  if y-x<255 or y-255<last[c]: continue
  last[c]=y
  stop=refseq.sequence(c,y-3,y).upper()
  if stop not in ('TAA','TAG','TGA'):continue
  D=dict(signal(bw,c,y-255,y-3,y-3))
  part='training' if split(True,c) else 'validation'
  results=[part,c,y-2,stop]
  for rel in (0,-126):
   w=[h for k,h in D.items() if rel-126<=k<rel]
   e1,e2=D.get(rel-3,0),D.get(rel-2,0)
   both=int(min(e1,e2)>0)
   half=int(both and 2*(e1+e2)>=sum(w))
   results.extend([len(w),sum(w),e1,e2,both,half])
  pairs.append(results)
 refseq.close()
 bw.close()
 matched=[]
 for lo,hi in [(15,58),(22,36)]:
  for label,low,high in [('any',0,126),('1-10',1,10)]:
   for mode in ['individual','paired']:
    both=[x for x in pairs if all(lo<=x[i+1]<=hi and low<=x[i]<=high for i in (4,10))]
    for i,region in [(4,'end'),(10,'prior')]:
     eligible=[x for x in pairs if lo<=x[i+1]<=hi and low<=x[i]<=high]
     group=eligible if mode=='individual' else both
     matched.append([lo,hi,label,mode,region,len(group),sum(x[i+4] for x in group),sum(x[i+5] for x in group)])
 save('end_amount','min_units max_units sites filtering region genes both half',matched)
 save('end_pairs','partition chrom stop_first_letter stop_codon end_sites end_sum end_minus3 end_minus2 end_both end_half prior_sites prior_sum prior_minus3 prior_minus2 prior_both prior_half',pairs)
 groups=[]
 for subset in ['all','training','validation']:
  for keep in ['all','TGA']:
   for support,lo,hi in [('all',0,126),('positive',1,126),('1-10',1,10),('5',5,5)]:
    p=[x for x in pairs if (subset=='all' or x[0]==subset) and (keep=='all' or keep==x[3])]
    for cond in ['individual','paired']:
     if cond=='paired':
      p=[x for x in p if lo<=x[4]<=hi and lo<=x[10]<=hi]
     for i,region in [(4,'end'),(10,'prior')]:
      sub=[x for x in p if lo<=x[i]<=hi]
      groups.append([subset,keep,support,cond,region,len(sub),sum(x[i+4] for x in sub),sum(x[i+5] for x in sub)])
 save('end_groups','partition stop_codon sites filtering region genes both half',groups)
 print(*[x for x in groups if x[:2]==['all','all']],sep='\n')

if __name__=='__main__':compare()
