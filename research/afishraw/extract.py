"""Identify the terminal adapter and screen the full read archive."""
from collections import Counter
import tempfile,shutil,subprocess,os,csv
from fetch import WORK,RUN,filehash,MD5
from reference import save
from adapter import infer

assert filehash(WORK/RUN,'md5')==MD5
cmd=['vdb-dump',str(WORK/RUN),'-C','READ','-f','tab']
sample=subprocess.check_output(cmd+['-R','1-100000']).decode().splitlines()
assert len(sample)==100000
infer(sample)
print('Sample read lengths',Counter(map(len,sample)))
counts=Counter()
rows=[]
for i in range(22,38):
    ctr=Counter(s[i:i+12] for s in sample if len(s)>=i+12)
    if not ctr: continue
    k,n=ctr.most_common(1)[0]
    rows.append([i,k,n,len(sample)])
    if 27<=i<=32:
        counts.update(ctr)
save('adapter','offset common_12mer count sample',rows)
print('Most common 12-mers at positions 27-32',counts.most_common(6),flush=True)
program=str(WORK/'filter')
subprocess.run(['cc','-O3','-std=c99','filter.c','-o',program],check=True)
tmp=WORK/'hits.tmp'
with tmp.open('wb') as out,subprocess.Popen(cmd,stdout=subprocess.PIPE) as inp:
    result=subprocess.run([program,str(WORK/'refs'),'scan.csv'],stdin=inp.stdout,stdout=out)
    inp.stdout.close()
    assert inp.wait()==0 and result.returncode==0
r,=csv.DictReader(open('scan.csv'))
assert int(r['raw_reads'])==121349883
tmp.replace(WORK/'hits')
print('Verified read count',r['raw_reads'],flush=True)
