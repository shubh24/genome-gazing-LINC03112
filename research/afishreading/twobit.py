"""Decode UCSC 2bit v0. The library py2bit failed on Zv9 chrM."""
from itertools import product
from struct import unpack
from fetch import WORK

def sequences():
 table=[bytes(w) for w in product(b'TCAG',repeat=4)]
 with (WORK/'danRer7.2bit').open('rb') as f:
  def nums(count=1):return unpack('<%dI'%count,f.read(4*count))
  magic,version,n,res=nums(4)
  assert (magic,version,res)==(0x1a412743,0,0)
  idx={}
  for _ in range(n):
   name=f.read(f.read(1)[0]).decode()
   idx[name]=nums()[0]
  for name,start in idx.items():
   f.seek(start)
   n,nb=nums(2)
   ns=nums(nb)
   nl=nums(nb)
   mb,=nums()
   f.seek(8*mb,1)
   assert nums()[0]==0
   raw=f.read((n+3)//4)
   blocks=(b''.join(map(table.__getitem__,raw[j:j+500000])) for j in range(0,len(raw),500000))
   dna=bytearray(b''.join(blocks)[:n])
   for j,L in zip(ns,nl):
    dna[j:j+L]=b'N'*L
   assert len(dna)==n
   yield name,dna
