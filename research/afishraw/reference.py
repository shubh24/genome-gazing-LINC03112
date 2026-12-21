"""Make intervals for the main test, including independent control genes."""
import csv,gzip,hashlib,re,sys
from collections import defaultdict,Counter
from pathlib import Path
from fetch import WORK,filehash
sys.path.append(str(Path('../afishreading').resolve()))
from twobit import sequences

def save(name,cols,rows):
    with open(name+'.csv','w',newline='') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow(cols.split())
        wr.writerows(rows)

def regions():
    refs=list(csv.DictReader(open('../afishreading/sources.csv')))
    for f in ('danRer7.2bit','danRer7.ref.gz'):
        record,=[r for r in refs if r['file']==f]
        assert filehash(WORK/f,'sha256')==record['sha256']
    entries=[]
    for r in csv.reader(gzip.open(WORK/'danRer7.ref.gz','rt'),delimiter='\t'):
        if not(r[1].startswith('NM_') and re.fullmatch('chr[1-9][0-9]?',r[2])
               and r[3]=='+' and r[13:15]==['cmpl','cmpl']): continue
        x,y=map(int,r[6:8])
        exons=list(zip(*[map(int,t.strip(',').split(',')) for t in r[9:11]]))
        cds=[(max(x,i),min(y,j)) for i,j in exons if j>x and i<y]
        if not cds or sum(j-i for i,j in cds)%3:continue
        entries.append((r[1],r[12],r[2],cds,exons))
    controls=[]
    seen=set()
    for acc,name,c,cds,exons in sorted(entries):
        if name=='dhrsx':
            if acc=='NM_001256719':
                target=(cds,exons)
            continue
        if name in seen:continue
        seen.add(name)
        controls.append((c,cds,exons))
    result=defaultdict(list)
    last=defaultdict(int)
    for c,cds,exons in sorted(controls):
        split='train' if int(c[3:])%2==0 else 'test'
        x,y=cds[0]
        if y-x>=90 and x>=last[c,'first']:
            last[c,'first']=y
            # Keep sufficient flanks around sites 30 to length-31, P-site offset 11–15.
            result[c].append(('inside',split,x+15,y-8,x,y-x))
        x,y=cds[-1]
        if y-x>=45 and y-36>=last[c,'end']:
            last[c,'end']=y+4
            if not any(i<=y-45 and j>=y+24 for i,j in exons):continue
            result[c].append(('end',split,y-3-39,y+24,y-3,y-x))
    pos={r['chrom']:int(r['danRer7_first'])-1 for r in csv.DictReader(open('../afishreading/coordinates.csv'))}
    sha={r['chr']:r['context_sha256'] for r in csv.DictReader(open('../animalstarts/sequences.csv')) if r['assembly']=='danRer11'}
    rows=[]
    for c,dna in sequences():
        for kind,split,i,j,x,length in result[c]:
            s=dna[i:j].decode()
            if 'N' in s:continue
            rows.append((kind,split,i-x,length,s))
        if c in pos:
            x=pos[c]
            assert hashlib.sha256(dna[x-457:x+129]).hexdigest()==sha[c]
            rows.append((c,'target',-270,126,dna[x-270:x+196].decode()))
        if c=='chr1':
            cds,exons=target
            s=''.join(dna[i:j].decode() for i,j in exons)
            x=cds[0][0]-exons[0][0]
            assert s[x:x+3]=='ATG' and s[x+972:x+975] in ('TGA','TAG','TAA')
            rows.append(('dhrsx','target',-18,972,s[x-18:x+997]))
    cnt=Counter((k,t) for k,t,i,L,s in rows)
    save('regions','role partition retained_regions candidate_starts',
         [[k,t,n,sum(len(s)-26 for kind,p,i,L,s in rows if kind==k and p==t)] for (k,t),n in sorted(cnt.items())])
    with (WORK/'refs').open('w') as f:
        for i,(kind,p,offset,n,s) in enumerate(rows):
            f.write(f'{i}\t{kind}\t{p}\t{offset}\t{n}\t{s}\n')
    print(cnt,flush=True)

if __name__=='__main__':
    regions()
