import gzip,subprocess,collections,csv,json
from pathlib import Path
chrom=b''.join(gzip.open('/tmp/linc-chr19.gz').read().splitlines()[1:]).upper()
assert len(chrom)==58617616
genes={}
for line in gzip.open('/tmp/linc-refGene.gz','rt'):
 f=line.split()
 if f[2]!='chr19' or not f[1].startswith('NM_') or f[13:15]!=['cmpl','cmpl']:continue
 a,b=map(int,f[6:8]);ex=list(zip(*[map(int,x.strip(',').split(',')) for x in f[9:11]]))
 s=b''.join(chrom[max(i,a):min(j,b)] for i,j in ex if i<b and j>a)
 if f[3]=='-':s=s.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
 if s.startswith(b'ATG') and len(s)%3==0 and s[-3:] in [b'TAA',b'TAG',b'TGA'] and len(s)>len(genes.get(f[12],b'')):genes[f[12]]=s
print(len(genes),'genes',flush=True)
idx={}
for g,s in genes.items():
 for i in range(45,len(s)-66):
  k=s[i:i+21];idx[k]=i%3 if k not in idx else -1
print(len(idx),'keys',flush=True)
with open('control.csv','w') as out,open('frame.csv','w') as detail:
 w=csv.writer(out);w.writerow(['sample','adapter_index','same_phase0','phase1','phase2','dominant','share'])
 z=csv.writer(detail);z.writerow(['sample','group','copies','adapter_index','target_phase','control_phase','agrees','raw_start'])
 for sample,id,tag in [('stem','SRR5680913',b'ATCGTAGAT'),('neuron','SRR5680921',b'ATCAAGATC')]:
  if not (Path.home()/"Downloads"/id).exists():continue
  c=collections.defaultdict(collections.Counter);observed=set()
  p=subprocess.Popen(['/tmp/linc-ncbi/bin/vdb-dump',str(Path.home()/'Downloads'/id),'-C','READ','-R','1-3000000','-f','tab'],stdout=subprocess.PIPE)
  for n,s in enumerate(p.stdout,1):
   h=idx.get(s[3:24],-1)
   if h<0 or s in observed:continue
   t=s.find(tag,24)
   if t<0:continue
   observed.add(s);c[t][h]+=1
  assert p.wait()==0 and n==3000000
  for t,q in sorted(c.items()):
   mode,m=q.most_common(1)[0];w.writerow([sample,t,q[0],q[1],q[2],mode,round(m/sum(q.values()),3)])
  cand=collections.Counter((int(d),s) for _,d,s in map(bytes.split,(Path('..')/sample/'candidates.tsv').read_bytes().splitlines()))
  ref=json.load(open('region.json'))['dna'].upper().translate(str.maketrans('ACTG','TGAC'))[::-1].encode()
  for group,((d,s),copies) in enumerate(cand.items(),1):
   t=s.find(tag,24);q=c[t];mode,m=q.most_common(1)[0] if q else (None,0)
   ok=sum(q.values())>=100 and m/sum(q.values())>=0.6 and s[3:24]==ref[63+d:84+d] and 0<=d+3 and d+24<=129
   z.writerow([sample,group,copies,t,d%3,mode,d%3==mode if ok else '',d])
  print(sample,n,len(observed),flush=True)
