"""Compare two windows from each known protein-coding gene, using raw 5-prime starts."""
import csv
from collections import Counter,defaultdict
from score import trim,loadrefs,WORK,BASE,LENS,save

FLAGS=['sites','reads','starts','p_pair','single_start','single_half','n27','n30','both_lengths','exact_pair','exact_half']


def evaluate(positions):
    total=sum(positions.values())
    starts={j for j,n in positions}
    sites={j+BASE[n] for j,n in positions}
    endpoints={(j,n):x for (j,n),x in positions.items() if j+BASE[n] in (-3,-2)}
    startset={j for j,n in endpoints}
    both=int({-3,-2}<=sites)
    same=int(both and len(startset)==1)
    half=int(2*sum(endpoints.values())>=total)
    n27=int((-14,27) in endpoints)
    n30=int((-14,30) in endpoints)
    exact=int(set(endpoints)=={(-14,27),(-14,30)})
    return [len(sites),total,len(starts),both,same,same*half,n27,n30,n27*n30,exact,exact*half]


def extract():
    refs=loadrefs('pairrefs')
    counts=defaultdict(Counter)
    by_gene=[]
    for line in (WORK/'pairhits').open():
        i,j,s=line.split()
        j=int(j)
        _,chrom,offset,p,seq=refs[i]
        n=trim(s)
        if n<0 or s[:n]!=seq[j:j+n]: continue
        pos=offset+j
        at=pos+BASE[n]
        if not -252<=at<0: continue
        side='end' if at>=-126 else 'prior'
        counts[i,side][pos if side=='end' else pos+126,n]+=1
    anchors=defaultdict(dict)
    for r in csv.DictReader(open('paired_mapping.csv')):
        anchors[r['index']][r['side']]=(int(r['exact']),int(r['one_change']))
    detail=[]
    for i,(_,c,_,p,_) in refs.items():
        checks=anchors[i]
        assert len(checks)==2
        uniq=all(x==1 for x,y in checks.values())
        near=all(x==1 and y==0 for x,y in checks.values())
        fields=[i,c,p,int(uniq),int(near)]
        for side in ['end','prior']:
            d=counts[i,side]
            fields.extend(evaluate(d))
            for (j,n),v in sorted(d.items()):
                if j+BASE[n] in (-3,-2):
                    detail.append([i,side,j,n,j+BASE[n],v])
        by_gene.append(fields)
    labels=[side+'_'+field for side in ['end','prior'] for field in FLAGS]
    save('paired','index chrom stop_first_one_based unique unique_with_one_change '+' '.join(labels),by_gene)
    save('paired_endpoints','index side first length p_site reads',detail)


def summarize():
    data=list(csv.DictReader(open('paired.csv')))
    result=[]
    for mask in ('any','unique','unique_with_one_change'):
        d=[r for r in data if mask=='any' or int(r[mask])]
        for depth,min_sites,max_sites,lo,hi in [
                ('all',0,126,0,10**15),('1_10',1,10,1,10**15),('5',5,5,1,10**15),
                ('1_10_and_15_58',1,10,15,58),('1_10_and_22_36',1,10,22,36)]:
            rows=[r for r in d if all(min_sites<=int(r[side+'_sites'])<=max_sites and
                       lo<=int(r[side+'_reads'])<=hi for side in ('end','prior'))]
            for side in ('end','prior'):
                numbers=[sum(int(r[side+'_'+x]) for r in rows) for x in FLAGS[3:]]
                result.append([mask,depth,side,len(rows),*numbers])
    return result


if __name__=='__main__':
    extract()
    save('paired_totals','prefix_filter support side genes '+' '.join(FLAGS[3:]),summarize())
