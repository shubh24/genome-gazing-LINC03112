import mmap,struct
from locate import ref
with open('t2t.2bit','rb') as fh:
 d=mmap.mmap(fh.fileno(),0,access=mmap.ACCESS_READ)
def num(p):return struct.unpack_from('<I',d,p)[0]
assert num(0)==0x1a412743
index={};p=16
for i in range(num(8)):
 n=d[p];p+=1;name=d[p:p+n].decode();p+=n
 a=num(p);p+=4+4*num(4)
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
if __name__=='__main__':
 for t in [ref,ref[:40],ref[42:82],ref[-40:]]:print(len(t),list(find(t)),flush=True)
