"""E119. Confirm the rat sequence. Check assigned peptide names and all neuron precursor masses."""
from collections import Counter, defaultdict
import csv
import hashlib
import json
from itertools import product
import math
from pathlib import Path
import re
import sys

from collect import ROOT, URLS, ZS
sys.path.insert(0,str(ROOT.parent/'afractions'))
from score import AA, AC, H, W, fit

CONTROL={'Actb':'P60711','Gapdh':'P04797','Uqcr11':'A9UMV7','Tomm7':'D3ZMR1','Atp5me':'P29419','Atp5mf':'D3ZAF6'}
RAT='MQPLVSPVTKALLVALFVFAILLILYVILWYICRDADCDHGL'
HUMAN='MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI'
SPANS={'start':(0,10),'middle':(10,34),'end':(34,42),'start_middle':(0,34),'middle_end':(10,42)}

def canon(x):
    return x.replace('I','L')

def write(name,fields,values):
    with (ROOT/(name+'.csv')).open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(fields.split())
        out.writerows(values)

def read(path,sep=','):
    with path.open() as f:
        yield from csv.DictReader(f,delimiter=sep)

def confirm(w):
    data=json.load(open(w/'rn7.json'))['dna'].upper()
    interval=next(r for r in read(ROOT.parent/'animalstarts/intervals.csv') if 'rn7,chr20' in ','.join(r.values()))
    assert hashlib.sha256(data.encode()).hexdigest()==list(interval.values())[-1]
    ref={r['assembly']:r for r in read(ROOT.parent/'animalstarts/sequences.csv')}
    p=ref['rn7']
    assert p['strand']=='+' and p['chr']=='chr20' and p['prediction']==RAT+'*'
    assert ref['hg38']['prediction']==HUMAN+'*'
    start=int(p['first'])-1-54419500
    assert hashlib.sha256(data[start-457:start+129].encode()).hexdigest()==p['context_sha256']
    genetic=dict(zip(map(''.join,product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
    assert ''.join(genetic[data[i:i+3]] for i in range(start,start+129,3))==RAT+'*'

def getproteins(w):
    rows={}
    for block in (w/'rat.fasta').read_text().lstrip('>').split('\n>'):
        title,*lines=block.splitlines()
        acc=title.split('|')[1]
        rows[acc]=''.join(lines)
    return rows

def forms():
    result=[]
    for piece,(i,j) in SPANS.items():
        seq=RAT[i:j]
        for ox,ac in product(range(2 if 'M' in seq else 1),range(2 if i==0 else 1)):
            text=seq.replace('M','m') if ox else seq
            mass=W+ac*AC+sum(AA[x] for x in text)
            result.append((piece,text,ox,ac,mass))
    return result

def eligible(r):
    return r['Reverse']!='+' and r['Potential contaminant']!='+'

def compare(w,proteins):
    table=[];controls=[];coverage=[]
    experiment={'rat.fasta':[(seq,False) for seq in proteins.values()]}
    for arch in ZS:
        allrows=list(read(w/(arch+'_peptides.txt'),'\t'))
        rows=[r for r in allrows if eligible(r)]
        seq=[(x['Sequence'],int(x['MS/MS Count'])>0) for x in rows]
        experiment[arch]=seq
        coverage.append([arch,len(allrows),len(rows),sum(direct for _,direct in seq),len(set(s for s,d in seq if d))])
        for gene,acc in CONTROL.items():
            hits=[s for s,d in seq if d and canon(s) in canon(proteins[acc])]
            annotated=[r['Sequence'] for r in rows if int(r['MS/MS Count'])>0 and acc in r['Proteins'].split(';')]
            controls.append([arch,gene,acc,len(proteins[acc]),len(set(hits)),len(set(annotated)),max(map(len,hits),default=0)])
    for arch,pairs in experiment.items():
        for part,(i,j) in SPANS.items():
            rat,human=RAT[i:j],HUMAN[i:j]
            overlaps=[k+1 for k in range(i,j) if RAT[k]!=HUMAN[k]]
            same=[(s,d) for s,d in pairs if canon(rat) in canon(s)]
            exact=[(s,d) for s,d in same if rat in s]
            inside=[s for s,d in pairs if len(s)>=7 and d and canon(s) in canon(rat)]
            table.append([arch,part,rat,human,' '.join(map(str,overlaps)),len(exact),len(same),
                          sum(d for _,d in same) if arch!='rat.fasta' else '',len(inside) if arch!='rat.fasta' else ''])
    write('reported','source piece rat human changes exact_containing IL_containing IL_direct_containing direct_inside_at_least7',table)
    write('controls','source gene accession aa direct_distinct_IL annotated_direct_distinct longest_IL',controls)
    write('tables','source rows eligible direct direct_distinct',coverage)
    write('library','file sequences',[[ 'rat.fasta',len(proteins)]])

def measure(w,proteins):
    groups=forms()
    counts=defaultdict(Counter);controls={};hits=[]
    ctl={g:canon(proteins[acc]) for g,acc in CONTROL.items()}
    runs=sorted(Path(r['fileName']).stem for r in json.load(open(w/'PXD088924_0.json')) if r['fileName'].endswith('.raw'))
    assert len(runs)==4
    for r in read(w/'combined_msmsScans.txt','\t'):
        run=r['Raw file']
        assert run in runs
        n=runs.index(run)+1
        counts[n]['all']+=1
        mass=float(r['Mass']); z=int(r['Charge'])
        if not math.isfinite(mass) or mass<=0 or not 2<=z<=8:continue
        counts[n]['usable']+=1
        seq=r['Sequence']; rev=r['Reverse']=='+'
        kind='decoy' if rev else ('assigned' if seq and r['Identified']=='+' else 'unassigned')
        counts[n][kind]+=1
        item={'n':n,'run':run,'scan':int(r['Scan number']),'mass':mass,'z':z,'seq':seq,
              'kind':kind,'mod':r['Modifications'],'signal':float(r['Total ion current']),'rt':float(r['Retention time'])}
        if not rev and len(seq)>=7 and r['Modifications']=='Unmodified' and r['Identified']=='+' and math.isfinite(item['signal']):
            for gene,aa in ctl.items():
                if canon(seq) in aa and item['signal']>controls.get((n,gene),{'signal':0})['signal']:
                    controls[n,gene]=dict(**item,idx=-1,role=gene,ppm=0.)
        for i,(piece,text,ox,ac,target) in enumerate(groups):
            ppm=(mass/target-1)*1e6
            if abs(ppm)<=5:
                hits.append(dict(**item,idx=i,role='A',ppm=ppm))
                counts[n]['hits']+=1
    assert len(counts)==4
    def order(r):return (r['kind']!='unassigned',abs(r['ppm']),r['n'],r['scan'])
    chosen={}
    for hit in sorted(hits,key=order):
        chosen.setdefault((hit['n'],hit['idx']),hit)
    first={(h['n'],h['scan']) for h in chosen.values()}
    for h in hits:h['first']=(h['n'],h['scan']) in first
    hits.sort(key=lambda r:(not r['first'],order(r)))
    jobs=hits[:80]+[controls[k] for k in sorted(controls)]
    (w/'jobs.json').write_text(json.dumps(jobs))
    write('runs','run scans usable assigned decoy unassigned hits',[[i,*(counts[i][k] for k in ['all','usable','assigned','decoy','unassigned','hits'])] for i in sorted(counts)])
    out=[]
    for i,(piece,text,ox,ac,target) in enumerate(groups):
        b=[r for r in hits if r['idx']==i]
        out.append([i,piece,text.upper(),ox,ac,round(target,7),len(b),*[sum(x['kind']==status for x in b) for status in ('assigned','decoy','unassigned')],sum(r['idx']==i for r in jobs)])
    write('masses','form piece sequence ox acetyl neutral_Da hits assigned decoy unassigned scheduled',out)
    write('selection','index run role form mass_Da ppm z status assignment modification',[
       [ix,r['n'],r['role'],r['idx'],round(r['mass'],7),round(r['ppm'],5),r['z'],r['kind'],r['seq'],r['mod']]
       for ix,r in enumerate(jobs)])
    print(len(hits),'mass matches',len(controls),'controls',len(jobs),'scheduled')

def sources(w):
    files=[]
    for name,url in URLS.items():
        if name.endswith('_0.json'):continue
        path=w/name
        files.append([name,url,path.stat().st_size,'',hashlib.sha256(path.read_bytes()).hexdigest()])
    for archive,(base,size) in ZS.items():
        for p in sorted(w.glob(archive+'_*.txt')):
            files.append([p.name,base+archive+'.zip',p.stat().st_size,archive+'/txt/'+p.name[len(archive)+1:],hashlib.sha256(p.read_bytes()).hexdigest()])
    write('sources','file source bytes archive_member sha256',files)

if __name__=='__main__':
    w=Path(sys.argv[1])
    confirm(w)
    prot=getproteins(w)
    measure(w,prot)
    compare(w,prot)
    sources(w)
