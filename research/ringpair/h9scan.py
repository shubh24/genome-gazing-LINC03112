"""Scan all pairs for the target, six splice joins and four human coding references."""
from pathlib import Path
import sys,csv,json,hashlib,subprocess as sp,shutil,time,concurrent.futures as cf,tempfile,re
from collections import Counter,defaultdict
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D/'../../rna-pairs'))
from fields import rc,sub,target,ends,joins,windows
folder=Path(sys.argv[1]).resolve()
seq_file=folder/'refs.fa'
if not seq_file.exists():
    url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_000280.6,NM_005986.3,NM_007212.4,NM_002931.4&rettype=fasta_cds_na&retmode=text'
    sp.run(['curl','-fsSL','--retry','3',url,'-o',str(seq_file)],check=True)
cds={}
for piece in seq_file.read_text().split('>')[1:]:
    head,*seq=piece.splitlines()
    gene=re.search(r'\[gene=(\w+)\]',head).group(1)
    cds[gene]=''.join(seq)
assert set(cds)=={'PAX6','SOX1','RNF2','RING1'}
ref=cds['RING1']
assert ref[279]=='A'
last=json.loads((D/'../../development/last.json').read_text())['dna'].upper()[1:]
assert len(last)==1263 and last[-192:]==sub(2567101,2567292)
regions={'A30':target,'first':sub(2583844,2584611),'shared':last,'shared129':last[-129:],
         'alternate':sub(2609106,2609183),'intronic':sub(2583505,2583633),
         'upstream':sub(2584701,2584829)}
lookup=defaultdict(set)
keys=set()
def register(seq,label):
    for w in [seq,rc(seq)]:
        lookup[w].add(label)
        keys.add(w[:21])
for label,seq in regions.items():
    for w in windows(seq,30):register(w,label)
for label,seq in cds.items():
    for w in windows(seq,40):register(w,label)
for end,seq in zip(ends,joins):
    register(seq[39:63],'join12_'+str(end))
    register(seq[30:72],'join21_'+str(end))
# Search all possible single-base deletions in the local interval. Use fixed flanks.
register(ref[224:335],'RING1_ref111')
variants=defaultdict(list)
for i in range(249,310):
    variants[ref[224:i]+ref[i+1:335]].append(str(i+1)+ref[i])
for seq,pos in variants.items():
    register(seq,'RING1_del_'+'_'.join(pos))
# Shorter check with centered flanks that can also pass on reads that do not cover all 111 bases.
for i in range(249,310):
    register(ref[i-20:i]+ref[i+1:i+21],'short_del_'+str(i+1)+ref[i])
    register(ref[i-20:i+21],'short_ref_'+str(i+1)+ref[i])
assert len(keys)<40000
lengths=sorted(set(map(len,lookup)))
assert len(lookup)>100
def measure(seq):
    assert len(seq)==300
    mates=[seq[:150],seq[150:]]
    labs=set()
    for t in mates:
        for j in range(130):
            if t[j:j+21] not in keys:continue
            for n in lengths:
                if j+n<=150:labs.update(lookup.get(t[j:j+n],()))
    if 'A30' in labs:
        for k in [40,60,90,129]:
            if any(t[j:j+k] in target for t in (*mates,*map(rc,mates)) for j in range(151-k)):
                labs.add(f'A{k}')
        if 'join12_2583843' in labs:labs.add('A_with_join')
        if 'shared' in labs:labs.add('A_with_shared')
    return labs
def run(run):
    p=folder/run
    out=folder/(run+'.pairs')
    n=int(metadata[run]['pairs'])
    ck=folder/(run+'.stats.json')
    if not ck.exists():
        with out.with_suffix('.part').open('wb') as dest,sp.Popen([dump,str(p),'-C','READ','-f','tab'],stdout=sp.PIPE) as vdb:
            r=sp.run([str(tmp/'scan'),str(tmp/'keys')],stdin=vdb.stdout,stdout=dest,stderr=sp.PIPE)
            vdb.stdout.close()
            assert vdb.wait()==0 and r.returncode==0,(r.returncode,r.stderr)
        assert r.stderr.decode().splitlines()[-1]=='total '+str(n),r.stderr
        out.with_suffix('.part').replace(out)
        ck.write_text(json.dumps(dict(run=run,pairs=n,sha256=hashlib.sha256(out.read_bytes()).hexdigest()))+'\n')
    stats=json.loads(ck.read_text())
    assert stats==dict(run=run,pairs=n,sha256=hashlib.sha256(out.read_bytes()).hexdigest())
    counts=Counter()
    distinct=defaultdict(set)
    prev=0
    for line in out.open():
        spot,_,seq=line.split()
        assert prev<int(spot)<=n
        prev=int(spot)
        labs=measure(seq)
        counts['candidates']+=1
        counts.update(labs)
        for lab in labs:distinct[lab].add(seq)
    print(run,counts['candidates'],counts['A30'],counts['shared'],counts['RING1_ref111'],[(k,v) for k,v in counts.items() if 'del_' in k],flush=True)
    return counts,distinct,stats['sha256']
def save(name,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
metadata={r['run']:r for r in csv.DictReader(open('npc.csv')) if r['title'].startswith(('NPC_RING1-/-','NPC_wildtype'))}
assert len(metadata)==6
if __name__=='__main__':
    print('CDS SHA256',hashlib.sha256(seq_file.read_bytes()).hexdigest(),flush=True)
    assert not measure('N'*135+target[:30]+'N'*135)
    assert 'A129' in measure(rc(target)+'N'*171)
    dump=shutil.which('vdb-dump') or str(D.parents[2]/'aws-runs/vdb-dump')
    with tempfile.TemporaryDirectory(dir=folder) as td,cf.ThreadPoolExecutor(3) as pool:
        tmp=Path(td)
        src=(D/'../../development/pairscan.c').read_text()
        assert 'len!=98&&len!=100' in src
        (tmp/'scan.c').write_text(src.replace('len!=98&&len!=100','len!=300'))
        sp.run(['cc','-O3',str(tmp/'scan.c'),'-o',str(tmp/'scan')],check=True)
        (tmp/'keys').write_text(''.join('1 '+w+'\n' for w in sorted(keys)))
        jobs={}
        for _ in range(1500):
            for item in csv.DictReader(open('h9_manifest.csv')):
                key=item['run']
                if key not in jobs and item['url']:
                    assert key in metadata and (folder/key).stat().st_size==int(item['bytes'])
                    jobs[key]=pool.submit(run,key)
            if len(jobs)==6:break
            time.sleep(3)
        assert len(jobs)==6
        results={k:jobs[k].result() for k in metadata}
    mutant_names=sorted({k for c,d,h in results.values() for k in c if k.startswith('RING1_del_')})
    rows=[]
    checks=[]
    for run_id,m in metadata.items():
        c,d,h=results[run_id]
        fields=['candidates','A30','A40','A60','A90','A129','A_with_join','A_with_shared',*list(regions)[1:],*cds,'RING1_ref111',*mutant_names]
        fields+=[f'join{k}_{j}' for k in (12,21) for j in ends]
        row={k:m[k] for k in ['sample','run','title','pairs']}
        row.update({k:c[k] for k in fields})
        row.update({'distinct_'+k:len(d[k]) for k in ['A30','shared','join12_2583843','join12_2609105']})
        row['sha256']=h
        rows.append(row)
        for i in range(249,310):
            site=str(i+1)+ref[i]
            checks.append(dict(run=run_id,position=i+1,reference=ref[i],reference41=c['short_ref_'+site],deletion40=c['short_del_'+site]))
    save('h9_counts',rows)
    save('h9_deletions',checks)
