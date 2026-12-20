import sys,csv,itertools
sys.path.insert(0,'../../rna-pairs')
from fields import rc,sub,target
def records(f):
 name=None;buf=[]
 for l in open(f):
  if l.startswith('>'):
   if name:yield name,''.join(buf).upper()
   name=l.strip()[1:].split()[0];buf=[]
  else:buf.append(l.strip())
 if name:yield name,''.join(buf).upper()
a=rc(target);b=rc(sub(2584039,2584260))
assert b.startswith('ATG') and len(b)==222
code=dict(zip(map(''.join,itertools.product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def aa(t):return ''.join(code[t[j:j+3]] for j in range(0,len(t)-2,3))
assert all(aa(t).index('*')==len(t)//3-1 for t in [a,b])
with open('sequence_matches.csv','w') as o:
 w=csv.writer(o);w.writerow(['id','length','A_offset','B_offset','upstream_in_frame_starts_after_last_stop'])
 for name,t in records('final_transcripts.fasta'):
  x=t.find(a);y=t.find(b)
  if x<0 and y<0 and name not in ['PB.107472.768','PB.107472.770']:continue
  starts=[]
  if x>=0:
   for k in range(x-3,-1,-3):
    if t[k:k+3] in ['TAA','TAG','TGA']:break
    if t[k:k+3]=='ATG':starts.append(k-x)
  w.writerow([name,len(t),x,y,starts])
c=[0,0];n=0
for name,t in records('hybrid.fasta'):
 n+=1
 for i,r in enumerate([a,b]):
  if aa(r)[:-1] in t:c[i]+=1
print(n,'hybrid entries. Full A and B matches',c)
