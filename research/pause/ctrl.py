from pathlib import Path
import gzip,struct,csv,collections,json,subprocess
d=Path('rn7head.2bit').read_bytes()
def num(i):return struct.unpack_from('<I',d,i)[0]
lookup=[bytes(b'TCAG'[(n>>k)&3] for k in (6,4,2,0)) for n in range(256)]
p=16;chrom={}
for _ in range(num(8)):
 k=d[p];ch=d[p+1:p+1+k].decode();p+=1+k;a=num(p);p+=4
 if ch not in ['chr1','chr10']:continue
 n=num(a);b=a+8+8*num(a+4);start=b+8+8*num(b)
 assert start+(n+3)//4<=len(d)
 chrom[ch]=start
def seq(ch,l,h):
 a=chrom[ch]
 return b''.join(map(lookup.__getitem__,d[a+l//4:a+(h+3)//4]))[l%4:l%4+h-l]
genes={}
for line in gzip.open('rat.tsv.gz','rt'):
 f=line.split()
 if f[2] not in chrom or not f[1].startswith('NM_') or f[13:15]!=['cmpl','cmpl']:continue
 a,b=map(int,f[6:8])
 ex=list(zip(*[map(int,x.strip(',').split(',')) for x in f[9:11]]))
 left,mid,right=[b''.join(seq(f[2],max(i,l),min(j,h)) for i,j in ex if i<h and j>l) for l,h in [(0,a),(a,b),(b,1000000000)]]
 if f[3]=='-':left,mid,right=[x.translate(bytes.maketrans(b'ACTG',b'TGAC'))[::-1] for x in (right,mid,left)]
 if mid.startswith(b'ATG') and not len(mid)%3 and mid[-3:] in [b'TAA',b'TAG',b'TGA'] and len(mid)>len(genes.get(f[12],(0,b''))[1]) and len(left)>=45 and len(right)>=45:
  genes[f[12]]=left[-45:],mid,right[:45]
print(len(genes),flush=True)
with open('ctrl.tsv','wb') as out:
 for i,(l,m,r) in enumerate(genes.values()):
  if len(m)<200:continue
  for cat,s in [(0,l+m[:75]),(1,m[-48:]+r)]:
   for j in range(0,len(s)-20):
    out.write(s[j:j+21]+b' %d %d %d\n'%(cat,i,j-45-6))
