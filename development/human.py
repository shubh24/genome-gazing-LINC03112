import sys,subprocess as sp,concurrent.futures,csv,time
sys.path.insert(0,'../rna-pairs')
from fields import *
last=json.load(open('last.json'))['dna'].upper()
assert last[-192:]==sub(2567101,2567292)
segments=[target,last[-192:],last[-600:],last,sub(2583844,2584025),sub(2570011,2570166),sub(2605000,2605281),sub(2583505,2583633),sub(2584250,2584378)]
names=['recipe','common192','common600','last','leader_exon','other2570','other2605','below','above']+['j'+str(i) for i in ends]
key=[]
for i,x in enumerate(segments):
 for word in windows(rc(x),21)|windows(x,21):key.append(f'{1<<i} {word}')
for i,x in enumerate(joins):
 for k in [40,41]:
  for w in [x[k:k+21],rc(x[k:k+21])]:key.append(f'{1<<(i+len(segments))} {w}')
Path('human.keys').write_text('\n'.join(key)+'\n')
db={r['run_accession']:r for r in csv.DictReader(open('../aws-runs/expected.tsv'),delimiter='\t')}
def run(i):
 id='SRR56809'+str(i);src=root/id
 if not src.exists():return
 f=Path(id+'.hits')
 if not f.exists():
  with open(id+'.temp','w') as out,open(id+'.progress','w') as log:
   p=sp.Popen(['../aws-runs/vdb-dump',str(src),'-C','READ','-f','tab'],stdout=sp.PIPE)
   q=sp.run(['./scan','human.keys'],stdin=p.stdout,stdout=out,stderr=log)
   p.stdout.close()
   assert p.wait()==q.returncode==0
  assert Path(id+'.progress').read_text().splitlines()[-1]=='total '+db[id]['read_count']
  Path(id+'.temp').rename(f)
 print(id,len(f.read_text().splitlines()),flush=True)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(3) as pool:list(pool.map(run,[15,16,19,24,23,20]))
