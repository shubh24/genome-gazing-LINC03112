"""Select mm39 controls and check placements of the C57BL/6J target."""
from pathlib import Path
import sys,hashlib,csv,gzip
work=Path(sys.argv[1])
ref=Path('../mouse/window.txt').read_text().strip()
assert len(ref)==8000 and hashlib.sha256(ref.encode()).hexdigest() in Path('../animalstarts/intervals.csv').read_text()
ref=ref[3000:3129]
assert ref[102:111]=='GACGTGGAC'
import mmap,struct

with open(sys.argv[2],'rb') as fh:
 assert hashlib.file_digest(fh,"sha256").hexdigest()=="40b4c36f83e761a40ba6d1b5357435ae56dd4df4db6cbafd7f5b1a4c85c2e360"
 d=mmap.mmap(fh.fileno(),0,access=mmap.ACCESS_READ)
def num(p):return struct.unpack_from('<I',d,p)[0]
assert num(0)==0x1a412743
index={};p=16
for i in range(num(8)):
 n=d[p];p+=1;name=d[p:p+n].decode();p+=n
 a=num(p);p+=4
 b=a+8+8*num(a+4)
 index[name]=(b+8+8*num(b),num(a))
def seq(ch,l,h):
 a,n=index[ch]
 assert 0<=l<h<=n
 return ''.join('TCAG'[(d[a+j//4]>>(6-2*(j%4)))&3] for j in range(l,h))
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def find(s):
 for strand,t in [('+',s),('-',rc(s))]:
  for j in range(4):
   w=t[j:j+(len(t)-j)//4*4]
   packed=bytes(sum('TCAG'.index(z)<<(6-i*2) for i,z in enumerate(w[k:k+4])) for k in range(0,len(w),4))
   pos=d.find(packed)
   while pos>=0:
    for ch,(a,n) in index.items():
     l=(pos-a)*4-j
     if 0<=l<=n-len(s) and seq(ch,l,l+len(s))==t:yield ch,l+1,l+len(s),strand
    pos=d.find(packed,pos+1)
with open('reference.csv','w') as out:
 writer=csv.writer(out,lineterminator='\n')
 writer.writerow(['query_position_1','length','placements_in_mm39'])
 for a,k in [(0,129),(0,40),(42,40),(86,40),(90,30)]:
  writer.writerow([a+1,k,len(list(find(ref[a:a+k])))])
genes={}
for line in gzip.open(work/'mm.tsv.gz','rt'):
 f=line.split()
 if f[2] not in {'chr1','chr2','chr3','chr4'} or not f[1].startswith('NM_') or f[13:15]!=['cmpl','cmpl']:continue
 a,b=map(int,f[6:8])
 ex=list(zip(*[map(int,x.strip(',').split(',')) for x in f[9:11]]))
 left,mid,right=[''.join(seq(f[2],max(i,l),min(j,h)) for i,j in ex if i<h and j>l) for l,h in [(0,a),(a,b),(b,1000000000)]]
 if f[3]=='-':left,mid,right=map(rc,(right,mid,left))
 if len(mid)<300 or len(left)<75 or len(mid)%3 or not mid.startswith('ATG') or mid[-3:] not in {'TAA','TGA','TAG'}:continue
 item=(len(mid),f[1],left[-75:]+mid[:210])
 if item>genes.get(f[12],()):genes[f[12]]=item
with (work/'ref.txt').open('w') as out:
 out.write(ref+'\n'+rc(ref)+'\n')
 for key in sorted(genes):out.write(genes[key][2]+'\n')
print('control genes',len(genes))
