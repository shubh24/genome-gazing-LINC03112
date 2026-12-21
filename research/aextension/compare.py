"""Compare the frames up to the first human splice junction. Exclude interrupted alignment paths."""
from pathlib import Path
import sys,json
from collections import defaultdict, Counter
from rna import table, rc, sub, digest, translated, write
def compare(work):
    rows=[];reasons=[];sources=[]
    ref=rc(sub(2583844,2584154))
    ids={(r['panel'],r['assembly']):r for r in table('../kozak_mammals/assemblies')}
    for panel in ('cactus447','multiz470'):
        t=panel+'way'
        data=json.loads((work/(t+'.json')).read_text())[t]
        pieces=[];available=set();rejected=Counter()
        for record in data:
            block=[line.split()for line in record['mafBlock'].split(';')if line.startswith('s ')]
            assert block[0][1]=='hg38.chrX' and block[0][4]=='+'
            available.update(r[1].split('.')[0] for r in block)
            by=defaultdict(list)
            for r in block:by[r[1].split('.')[0]].append(r)
            pieces.append((int(block[0][2]),int(block[0][3]),by))
        pieces.sort()
        assert all(a+n==b for (a,n,_),(b,_,_)in zip(pieces,pieces[1:]))
        refrow=''.join(by['hg38'][0][-1]for a,n,by in pieces)
        ix=[i for i,x in enumerate(refrow) if x!='-']
        lo,j,hi=[ix[x-pieces[0][0]]for x in (2583843,2584025,2584153)]
        sources.append([t,len(pieces),len(available),digest(''.join(r['mafBlock'] for r in data))])
        for asm in sorted(available):
            if (panel,asm) not in ids:rejected['outside_previous_A_panel']+=1;continue
            if any(len(by[asm])!=1 for a,n,by in pieces):rejected['missing_or_multiple']+=1;continue
            rec=[by[asm][0] for a,n,by in pieces]
            if any(r[1]!=s[1] or r[4]!=s[4] or int(r[2])+int(r[3])!=int(s[2]) for r,s in zip(rec,rec[1:])):
                rejected['discontinuous']+=1;continue
            arr=''.join(r[-1].upper() for r in rec)
            if any(arr[x]=='-' for x in (lo,j,hi)):rejected['endpoint_gap']+=1;continue
            if set(arr[lo:hi+1])-set('ATGC-'):rejected['ambiguous']+=1;continue
            core=rc(arr[j:hi+1].replace('-',''))
            ext=rc(arr[lo:j].replace('-',''))
            match=ids[panel,asm]
            if asm=='hg38':assert core+ext==ref
            if digest(core)!=match['A_sha256']:rejected['changed_A']+=1;continue
            if len(core)!=129 or core[-3:]!='TGA' or core[:3]!='ATG' or '*' in translated(core[:126]):rejected['other_A']+=1;continue
            if len(ext)<126:rejected['too_short']+=1;continue
            aa=translated(ext)
            first=aa.find('*')+1
            sameA=sum(a==b for a,b in zip(translated(core[:126]),translated(ref[:126])))
            sameE=sum(a==b for a,b in zip(aa[:42],translated(ref[129:129+126])))
            rows.append([panel,asm,match['species'],match['group'],len(ext),(len(ext)-182)%3,first or '',int(not first),sameA,sameE,digest(core+ext)])
            rejected['retained']+=1
        reasons.extend([panel,k,v]for k,v in sorted(rejected.items()))
    return rows,reasons,sources
if __name__=='__main__':
    rows,reasons,sources=compare(Path(sys.argv[1]))
    write('comparison','panel assembly species group bases shift stop_after_UGA open A_matches_42 extra_matches_42 sha256',rows)
    write('exclusions','panel criterion n',reasons)
    write('alignments','track blocks assemblies maf_sha256',sources)
