"""Measure mappability for the track's possible footprint lengths."""
import py2bit, subprocess, csv
from coordinates import lift,contexts
from fetch import A, WORK
from twobit import sequences

def save(filename,columns,rows):
 with open(filename+'.csv','w',newline='') as f:
  w=csv.writer(f,lineterminator='\n')
  w.writerow(columns.split())
  w.writerows(rows)

def verified():
 ctx=contexts()
 old={}
 table=[]
 db=py2bit.open(str(WORK/'danRer7.2bit'))
 for c,sites in lift().items():
  (dest,p,sign,cid,L,R),=sites
  assert dest==c and sign=='+' and L>=457 and R>=166
  seq=db.sequence(c,p-457,p+166).upper()
  assert seq==ctx[c] and len(seq)==623
  old[c]=p
  table.append([c,sign,A[c]+1,A[c]+129,p+1,p+129,cid,len(seq),0])
 db.close()
 save('coordinates','chrom strand danRer11_first danRer11_last danRer7_first danRer7_last chain aligned_bp differences',table)
 return old

if __name__=='__main__':
 old=verified()
 words=[]
 for c,seq in contexts().items():
  for off in range(-14,114):
   words.append((c,off,seq[457+off:457+off+27]))
 binary=WORK/'unique'
 subprocess.run(['cc','-O3','-std=c99','unique.c','-o',str(binary)],check=True)
 (WORK/'words').write_text(''.join(w+'\n' for c,i,w in words))
 db=py2bit.open(str(WORK/'danRer7.2bit'))
 with (WORK/'counts').open('w') as dest:
  proc=subprocess.Popen([str(binary),str(WORK/'words')],stdin=subprocess.PIPE,stdout=dest)
  chroms={}
  for c,s in sequences():
   chroms[c]=len(s)
   if c in old: assert s[old[c]-457:old[c]+166].decode()==contexts()[c]
   proc.stdin.write(s)
   proc.stdin.write(b'\n')
  assert chroms==db.chroms()
  proc.stdin.close()
  assert proc.wait()==0
 results=(WORK/'counts').read_text().splitlines()
 rows=[]
 for (c,i,w),line in zip(words,results[1:],strict=True):
  ex,near=map(int,line.split())
  assert ex>=1
  rows.append([c,i,ex,near])
 save('words','chrom first_relative exact_both_strands one_difference_both_strands',rows)
 save('genome','sequences bases windows_without_N_27bp queries exact_unique also_one_difference_unique',
      [[len(db.chroms()),sum(db.chroms().values()),int(results[0]),len(rows),
        sum(x[2]==1 for x in rows),sum(x[2]==1 and x[3]==0 for x in rows)]])
 db.close()
 print(open('genome.csv').read())
