from pathlib import Path
import csv, json, subprocess, re, collections
root=Path(__file__).resolve().parent.parent
ref=json.loads((root/'neuron/region.json').read_text())['dna'].upper().translate(str.maketrans('ACTG','TGAC'))[::-1]
with (root/'neuron/comparison.csv').open('w') as out,(root/'neuron/segments.csv').open('w') as det:
 w=csv.writer(out);z=csv.writer(det)
 w.writerow(['sample','subset','reads_scanned','hits','distinct_full_sequences','hits_per_100_million','distinct_per_100_million','distinct_exact_spans','codon35_spanning_reads','codon35_spanning_distinct'])
 z.writerow(['sample','read','start_1based','end_inclusive','exact_length','strict','covers_35','sequence_group'])
 for name,acc in [('stem','SRR5680913'),('neuron','SRR5680921')]:
  d=root/name
  N=int((d/'status.txt').read_text().split()[-1])
  assert N==int(next(csv.DictReader((d/'metadata.tsv').open(),delimiter='\t'))['read_count'])
  reads=[line.split() for line in (d/'candidates.tsv').read_text().splitlines()]
  tally=collections.defaultdict(list);groups={}
  for i in range(0,len(reads),100):
   batch=reads[i:i+100]
   data=subprocess.check_output(['/tmp/linc-ncbi/bin/vdb-dump',str(Path.home()/'Downloads'/acc),'-C','READ','-R',','.join(a[0] for a in batch),'-f','tab'],text=True)
   assert data.splitlines()==[a[2] for a in batch]
  for rec,raw,s in reads:
   start=int(raw)
   mask=''.join('1' if 0<=60+start+i<len(ref) and ref[60+start+i]==base else '0' for i,base in enumerate(s))
   spans=[(start+m.start(),start+m.end()) for m in re.finditer('1+',mask)]
   a,b=max(spans,key=lambda pair:pair[1]-pair[0])
   strict=any(min(y,129)-max(x,0)>=21 for x,y in spans)
   cover=any(x<=102 and y>=105 and y-x>=21 for x,y in spans)
   z.writerow([name,rec,a+1,b,b-a,strict,cover,groups.setdefault(s,len(groups)+1)])
   for key in ['screen']+(['internal21'] if strict else []):tally[key].append((s,a,b,cover))
  for key in ['screen','internal21']:
   t=tally[key];count=len(set(x[0] for x in t))
   w.writerow([name,key,N,len(t),count,round(len(t)*1e8/N,3),round(count*1e8/N,3),len(set(x[1:3] for x in t)),sum(x[3] for x in t),len(set(x[0] for x in t if x[3]))])
