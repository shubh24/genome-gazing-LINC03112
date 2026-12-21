"""Summarize start activity for protein genes, without donor or sample labels."""
from inputs import *
from statistics import median

root=Path(sys.argv[1])
data,dist=models(root)
tracks_by_sample=tracks(root)
stage={(x['gene'],x['study']):x for x in rows('stage.csv')}
link={(x['gene'],x['study'],x['measure']):x for x in rows('association.csv')}
series=rows('../synthesis/cage.csv')
assert [x['repeat'] for x in series if x['line']=='L2' and x['day']=='6']==['1','2','3']
for rep in ('1','2','3'):
    p=[x for x in series if x['line']=='L2' and x['repeat']==rep and x['day'] in ('6','12')]
    assert len(p)==2 and float(p[0]['long_tpm'])<float(p[1]['long_tpm']) and float(p[0]['other_tpm'])>float(p[1]['other_tpm'])

result=[]
table=[]
digests=[]
for g,cat,_,_,ch,pos,strand in data.values():
    records={}
    for d in (0,6,12,18):
        h=hashlib.sha256()
        for rep in (1,2,3):
            rec=json.loads((root/f'{g}.{d}.{rep}.json').read_text())
            name=tracks_by_sample[d,rep,strand]
            assert rec['genome']=='hg38' and rec['track']==name
            assert rec['chrom']==ch and (rec['start'],rec['end'])==(pos-1001,pos+1000)
            records[d,rep]=rec[name]
            assert len(rec[name])==rec.get('itemsReturned',0)
            h.update(json.dumps(rec[name],sort_keys=True,separators=(',',':')).encode())
        digests.append([g,d,h.hexdigest()])
    for w in (100,500,1000):
        a,b=pos-1-w,pos+w
        vals={idx:sum(max(0,min(v['end'],b)-max(v['start'],a))*v['value'] for v in items)
              for idx,items in records.items()}
        base=[vals[6,i] for i in (1,2,3)]
        later=[vals[12,i] for i in (1,2,3)]
        up=sum(x<y for x,y in zip(base,later))
        down=sum(x>y for x,y in zip(base,later))
        sign='low' if min(base+later)<1 else 'up' if up==3 else 'down' if down==3 else 'mixed'
        med=[round(median(vals[d,rep] for rep in (1,2,3)),5) for d in (0,6,12,18)]
        changes=[round(y/x,5) if x>0 else '' for x,y in zip(base,later)]
        result.append([g,w,sign,up,down,round(min(base+later),5),*med,*changes])
        if w==500:
            earlier,other=[stage[g,k]['direction'] for k in projects.values()]
            agree=sign if sign in ('up','down') and earlier==other==sign else ''
            rs=[] if g in checks else [float(link[g,k,z]['spearman']) for z in ['relative','join'] for k in projects.values()]
            table.append([g,cat,sign,earlier,other,agree,*(rs or ['']*4)])
save('cage','gene flank direction up down min_tpm_day6_12 median_day0 median_day6 median_day12 median_day18 fold1 fold2 fold3',result)
save('combined','gene category FANTOM5 GSE67528 GSE106589 same_direction relative_12 relative_18 join_12 join_18',table)
save('intervals','gene day sha256',digests)
