"""Recover the PRIDE index with the retained PASEF and survey frame order."""
import json
from pathlib import Path
import sqlite3
import sys
from timing import parse,write

def indexed(w):
    data=parse(w,'MQ_NM')
    rows={p.key:p for p in data if p.run==1}
    key=next(x['fileName'][:-6] for x in json.load(open(w/'files.json')) if '_NM07_' in x['fileName'])
    assert key==open(w/'MQ_NM').readlines(520)[1].split('\t')[0]
    c=sqlite3.connect('file:'+str(w/'tdf')+'?immutable=1',uri=True)
    assert c.execute('pragma quick_check').fetchone()[0]=='ok'
    survey=0;frag=0;out=[]; rec=[]
    ids={id:p for p in rows.values() for id in p.ids}
    query="""select f.Id,f.Time,f.MsMsType,i.ScanNumBegin,p.Id,p.MonoisotopicMz,p.Charge
    from Frames f left join PasefFrameMsMsInfo i on i.Frame=f.Id
    left join Precursors p on p.Id=i.Precursor order by f.Id,i.ScanNumBegin"""
    last=None;rank=0
    for frame,t,kind,position,pid,mz,z in c.execute(query):
        if frame!=last:
            rank=0;last=frame
        if kind==0:
            assert position is None
            survey+=1;continue
        if position is None:continue
        assert kind==8
        idx=survey+frag
        if idx==5733:
            assert pid==1441 and frame==574 and abs(t-99.580515)<.000001 and abs(mz-658.7363223454349)<1e-7
        if pid in ids:
            p=ids[pid]
            rec.append({'scan':p.key,'id':pid,'frame':frame,'index':idx,'z':z,'mz':mz,'time':t,'key':key,'peptide':p.peptide,'mod':p.mod,'form':p.form})
            out.append([p.key,p.peptide,p.form,pid,frame,survey,frag-rank,rank,idx,z,p.z,mz,p.mz,round((mz/p.mz-1)*1e6,6),t,round(p.rt,6),round(t-p.rt,6)])
        frag+=1;rank+=1
    assert {r['id']for r in rec}==set(ids)
    write('index','scan known form id frame prior_survey prior_ms2 rank index z combined_z mz combined_mz delta_ppm time_s combined_s delta_s',out)
    (w/'jobs.json').write_text(json.dumps(rec))
    print('survey',survey,'fragments',frag,'records',len(rec));return rec

if __name__=='__main__':indexed(Path(sys.argv[1]))
