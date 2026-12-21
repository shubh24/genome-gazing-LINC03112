"""Describe repeated sequences and apply the earlier positional rule."""
from collections import Counter
from score import csv, save, LENS, BASE, extract

def evaluate(rows,decisions):
    offsets={int(r['length']):int(r['accepted']) for r in decisions if r['accepted']}
    results=[]
    for method in ('primary','strict','relaxed'):
        for k in ('chr1','chr9'):
            for rule,delta in [('ordinal',BASE),('calibrated',offsets)]:
                x=Counter()
                for r in rows:
                    n=int(r['length'])
                    pos=int(r['first'])
                    if r['method']==method and r['locus']==k and n in delta and 0<=pos+delta[n]<126:
                        x[pos+delta[n]]+=int(r['reads'])
                thirds=[sum(j%3==0 and i<=j<i+42 for j in x) for i in (0,42,84)]
                favored=sum(v for j,v in x.items() if j%3==0)
                valid=sum(thirds)>=6 and min(thirds)>0 and 2*sum(thirds)>len(x) and 2*favored>sum(x.values())
                results.append([method,k,rule,len(x),sum(x.values()),sum(thirds),favored,*thirds,int(valid)])
    return results

if __name__=='__main__':
    rows=list(csv.DictReader(open('inserts.csv')))
    decisions=list(csv.DictReader(open('decisions.csv')))
    save('screen','method locus rule sites reads in_frame_sites in_frame_reads first_third middle_third last_third pass',
         evaluate(rows,decisions))
    counts,_=extract()
    table=[]
    for k in ('inside','end'):
        for n in LENS:
            for label in (['all','minus14'] if k=='end' else ['all']):
                values=[val for subset in ('train','test') for (i,off),val in counts[k,subset,n].items()
                        if label=='all' or off==-14]
                table.append([k,n,label,len(values),sum(values),sum(v==1 for v in values),
                              sum(v>=6 for v in values),sum(v>=11 for v in values)])
    save('multiplicity','set length support distinct_inserts reads singleton at_least6 at_least11',table)
