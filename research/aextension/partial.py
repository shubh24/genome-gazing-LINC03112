"""Check the narrow part of GSE100007 retained by the older target filter."""
from pathlib import Path
from collections import Counter
import sys,hashlib
from rna import table,write
from ends import annotate

def extract(old,idx):
    rows=[]
    for source in table('../aend/inputs'):
        run,stage=source['run'],source['stage']
        i=int(run[-2:])
        tag={13:'ATCGT',17:'CGTAA',21:'GATCA'}[i-(i%2==0)]+'AGAT'
        path=old/{13:'stem',21:'neuron'}.get(i,'aws-runs/'+run+'-results')/'candidates.tsv'
        assert hashlib.sha256(path.read_bytes()).hexdigest()==source['sha256']
        seen=Counter(r.split()[2] for r in path.read_text().splitlines())
        for seq,n in seen.items():
            mapped=idx.get(seq[3:24])
            if not mapped or mapped[0]!='LINC03112':continue
            _,left,ref=mapped
            if not 113<=left<=131:continue
            t=seq.find(tag,24)
            full=int(t>=29 and seq[3:t-5]==ref[:t-8])
            rows.append([run,stage,left,t if t>=29 else '',full,n])
    return rows

if __name__=='__main__':
    sys.path.insert(0,'../initiation')
    import helpers
    idx,_=helpers.indexes()
    write('limited','run stage left tag_index full copies',extract(Path(sys.argv[2]),idx))
    write('limited_frames','run stage left tag_index full copies dominant total pass60 pass50 frame inferred_sites',[row[:12]for row in annotate(table('limited'))])
