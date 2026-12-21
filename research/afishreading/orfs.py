"""Does the published open reading frame table actually cover these loci?"""
from collections import defaultdict,Counter
import gzip,csv,re
from matched import save,verified
from fetch import WORK

loci=verified()
seen=defaultdict(set)
overlap=defaultdict(set)
dhrsx=set()
for source,file in [('ens73','Zv9.73.gtf.gz'),('schier','zv9_lnc.gz')]:
 for line in gzip.open(WORK/file,'rt'):
  if line.startswith('#'):continue
  r=line.rstrip().split('\t')
  if r[2]!='exon':continue
  tid=re.search('transcript_id "([^"]+)"',r[-1]).group(1)
  seen[source].add(tid)
  key='chr'+r[0].removeprefix('chr')
  if key not in loci or r[6]!='+':continue
  if 'gene_name "dhrsx"' in line:
   dhrsx.add(tid)
  p=loci[key]
  overlap[source,tid,key].update(range(max(p,int(r[3])-1),min(p+129,int(r[4]))))
found=Counter()
tx=defaultdict(set)
hits=Counter()
control=[]
for r in csv.reader(gzip.open(WORK/'orfs.gz','rt'),delimiter='\t'):
 if r[0]=='orfID': continue
 source=r[7];t=r[2]
 found[source]+=1
 tx[source].add(t)
 if t in dhrsx:
  hits[t]+=1
  if r[3:5]==r[5:7]:
   control.append([source,t,r[3],r[4],r[9],r[29],r[30]])
stats=[]; partial=[]
for source,N in sorted(found.items()):
 for c in loci:
  covers={t:positions for (s,t,ch),positions in overlap.items() if ch==c and s==source and positions}
  n=sum(len(pos)==129 for t,pos in covers.items() if t in tx[source])
  stats.append([source,c,N,len(tx[source]),len(tx[source]&seen[source]),len(covers),n])
  for tid,v in covers.items():
   partial.append([source,c,tid,min(v)-loci[c],max(v)-loci[c],len(v),int(tid in tx[source]),hits[tid]])
save('models','source chrom total_rows unique_transcripts matched_exon_model overlapping_models tested_models_covering_all_129bp',stats)
save('partial','source chrom transcript first_relative last_relative covered_bases in_table dhrsx_rows',partial)
save('published','source transcript start stop global_signal signal_48h fraction_48h',sorted(control))
