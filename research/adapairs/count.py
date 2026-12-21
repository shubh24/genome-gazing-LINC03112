"""Convert E126 exact mapping counts to eligible opportunities and frame controls."""
from collections import Counter,defaultdict
from pathlib import Path
import sys
from model import BASE, CODE, write, read

def matched(counts):
    """Strata with zero opportunities in either arm contribute no evidence."""
    for (gene,p),a in counts.items():
        if a[0] and a[1]:
            yield [gene,p,*a]


def run(work):
    raw=[list(map(int,l.split())) for l in (work/"mapping.tsv").read_text().splitlines()]
    assert sum(r[5] for r in raw)==1663896
    write("mapping","length tagged invalid_insert other_or_ambiguous wrong_last exact bad_label",raw)
    ctrl=defaultdict(lambda:[0,0,0,0])
    screened=Counter()
    tests=[]
    nonD=defaultdict(lambda:[0,0,0,0])
    zeros=(0,0,0,0)
    cols=work/"positions.tsv"
    streams=(list(map(int,l.split())) for l in cols.open())
    row=next(streams)
    total=0
    genes=0
    for spec,uniq in zip((work/"genes.tsv").open(),(work/"keep.tsv").open(),strict=True):
        gene,prot,ch,dna=spec.split()
        g,bits=uniq.split()
        assert gene==g and len(bits)==len(dna)
        gene=int(gene)
        genes+=1
        n=len(dna)//3-1
        assigned={}
        while row and row[0]==gene:
            _,p,a,b,u,v=row
            assert p not in assigned and bits[p]=='1'
            assert 0<=u<=a and 0<=v<=b
            assigned[p]=(a,b,u,v)
            total+=a+b
            if 16*3<=p<(n-17)*3:
                part='body'
            elif -45<=p-n*3<=-21:
                part='near_stop'
            else:
                part='other'
            for z,r,t in [(30,a,u),(31,b,v)]:
                stat=ctrl[part,z,p%3]
                stat[0]+=r;stat[1]+=t;stat[2]+=int(r>0)
            row=next(streams,None)
        for z in (30,31):
            for f in range(3):
                ctrl['body',z,f][3]+=bits[16*3+f:(n-17)*3:3].count("1")
                ctrl['near_stop',z,f][3]+=bits[n*3-45+f:n*3-20:3].count("1")
        words=[dna[k:k+3] for k in range(0,n*3,3)]
        aa="".join(CODE[c] for c in words)
        for j in range(16,n-17):
            if aa[j+1] not in "AV":continue
            before=aa[j]
            a=aa[j+1]
            left=words[j]
            right=words[j+1]
            p=j*3
            key=before+a
            screened[key,'interior']+=1
            if bits[p:p+3]!="111" or "0" in bits[p-15:p+16:3]:continue
            screened[key,'mappable']+=1
            x,y,z,w=assigned.get(p,zeros)
            if before!="D":
                side=int(a=="V")
                grp=nonD[gene,left]
                grp[side]+=1;grp[2+side]+=x+y
                continue
            local=[sum(assigned.get(p+3*d,zeros)[:2]) for d in range(-5,6)]
            rec=[gene,j+1,aa[j-1],left,right,words[j+2],aa[j+3],x,y,z,w,
                 sum(assigned.get(p+1,zeros)[:2]),sum(assigned.get(p+2,zeros)[:2]),
                 *local[:5],*local[6:]]
            tests.append(rec)
    assert row is None and total==1663896 and genes==17746
    write("calibration","region length frame raw labels positions possible",[
        [part,z,f,*t] for (part,z,f),t in sorted(ctrl.items()) if part!='other'])
    write("eligible","pair interior mapped",[
        [k,screened[k,'interior'],screened[k,'mappable']] for k in sorted({a for a,b in screened})])
    for f in ("DA","DV"):
        write("sites_"+f,"gene position previous P next after plus3 r30 r31 u30 u31 frame1 frame2 m5 m4 m3 m2 m1 p1 p2 p3 p4 p5",
              (r for r in tests if CODE[r[4]]==f[-1]))
    with (work/"others_counts.tsv").open("w") as f:
        for row in matched(nonD):print(*row,sep="\t",file=f)
    print("Genes",genes,"retained reads",total,"D pair opportunities",len(tests))
if __name__=="__main__":
    run(Path(sys.argv[1]))
