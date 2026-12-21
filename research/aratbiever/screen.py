"""E124. Test the rat A predictions in Biever's accepted evidence table."""
from collections import Counter,defaultdict
import sys,json,csv,hashlib,zipfile,zlib
from pathlib import Path
from xml.etree import ElementTree as ET
from fetch import NAMES,API

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'aratpieces'))
from survey import forms,CONTROL,RAT,HUMAN,SPANS,H,canon
ISO=1.00335484

def table(name,fields,rows):
    with (HERE/(name+'.csv')).open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(fields.split())
        writer.writerows(rows)

def read(name):
    with (HERE/(name+'.csv')).open() as f:return list(csv.DictReader(f))

def check_seq():
    refs={r['assembly']:r for r in read('../animalstarts/sequences')}
    assert refs['rn7']['prediction']==RAT+'*'
    assert refs['hg38']['prediction']==HUMAN+'*'
    assert sum(a==b for a,b in zip(RAT,HUMAN))==36
    for s,r in zip(forms(),read('../aratpieces/masses'),strict=True):
        assert s[0]==r['piece'] and s[1].upper()==r['sequence']
        assert abs(s[-1]-float(r['neutral_Da']))<1e-6

def info(root):
    rows=json.loads((root/'files.json').read_bytes())
    m=json.loads((root/'metadata.json').read_bytes())
    assert m['accession']=='PXD016552' and m['references'][0]['doi']=='10.1126/science.aay4991'
    allfiles={v['fileName']:v for v in rows}
    names=sorted(Path(k).stem for k in allfiles if k.endswith('.raw'))
    assert len(names)==18
    with (root/NAMES[2]).open() as f:
        sdrf=list(csv.DictReader(f,delimiter='\t'))
    assert sorted(Path(r['comment[data file]']).stem for r in sdrf)==names
    replicates={Path(r['comment[data file]']).stem:(r['characteristics[biological replicate]'],r['comment[technical replicate]']) for r in sdrf}
    xml=ET.parse(root/NAMES[1]).getroot()
    assert xml.findtext('maxQuantVersion')=='1.6.2.2'
    assert xml.findtext('minPepLen')=='7' and xml.findtext('maxPeptideMass')=='4600'
    assert xml.findtext('matchBetweenRuns')=='True'
    src=[]
    for name in ['files.json','metadata.json']+NAMES[1:]+['evidence.txt']:
        if name=='evidence.txt':
            pub=allfiles[NAMES[0]]
            path=root/name
            h=hashlib.sha256()
            crc=0
            with path.open('rb') as f:
                while block:=f.read(1000000):
                    h.update(block)
                    crc=zlib.crc32(block,crc)
            assert path.stat().st_size==495874030 and crc==147135416
            url=next(x['value'].replace('ftp://','https://')for x in pub['publicFileLocations']if x['value'].startswith('ftp://'))
            src.append([name,url,path.stat().st_size,'',h.hexdigest()])
            table('archive','member size compressed crc32 zip_bytes PRIDE_zip_sha1',[[name,path.stat().st_size,108233425,f'{crc:08x}',pub['fileSizeBytes'],pub['checksum']]])
            continue
        pub=allfiles.get(name,{})
        url=next((x['value'].replace('ftp://','https://') for x in pub.get('publicFileLocations',[]) if x['value'].startswith('ftp://')), API+('/files' if name=='files.json' else ''))
        with (root/name).open('rb') as f: sha256=hashlib.file_digest(f,'sha256').hexdigest()
        if pub.get('checksum'):
            with (root/name).open('rb') as f: assert hashlib.file_digest(f,'sha1').hexdigest()==pub['checksum']
        src.append([name,url,(root/name).stat().st_size,pub.get('checksum',''),sha256])
    table('sources','file source bytes PRIDE_sha1 sha256',src)
    return names,replicates

def analyze(root):
    check_seq()
    if not (root/'evidence.txt').exists():
        with zipfile.ZipFile(root/NAMES[0]) as z:z.extract('evidence.txt',root)
    names,reps=info(root)
    models=forms()
    ctrl=defaultdict(list)
    clips={canon(RAT[k:k+8]) for k in range(35)}
    count=defaultdict(Counter);kinds=Counter();seen=set()
    cov=defaultdict(set);seqs=defaultdict(set);peptides=defaultdict(set);rawhits=[];ctl=defaultdict(set)
    with (root/'evidence.txt').open(encoding='utf-8-sig') as src:
        for r in csv.DictReader(src,delimiter='\t'):
            run=r['Raw file']; n=names.index(run)+1
            c=count[run]; c['rows']+=1
            if r['Reverse']=='+':c['reverse']+=1;continue
            if r['Potential contaminant']=='+':c['contaminant']+=1;continue
            seq=r['Sequence']; v=canon(seq);mass=float(r['Mass'])
            zc=int(r['Charge']);scan=r['MS/MS scan number'];mz=r['MS/MS m/z']
            direct=bool(int(r['MS/MS count']) and scan and mz)
            status='direct' if direct else 'no_scan'
            c[status]+=1
            if direct:
                c['charge_'+str(zc)]+=1
            kinds[(status,r['Type'])]+=1
            if seq not in seen:
                seen.add(seq)
                cov[seq]=[part for part,(i,j) in SPANS.items() if canon(RAT[i:j]) in v]
                if any(v[k:k+8] in clips for k in range(len(v)-7)):cov[seq].append('any8')
            seqs[status].add(seq)
            for part in cov[seq]:peptides[status,part].add(seq)
            if direct:
                for g,a in CONTROL.items():
                    if a in r['Proteins'].split(';'):
                        ctl[g].add(seq)
                        if 2<=zc<=5 and r['Modifications']=='Unmodified' and 8<=len(seq)<=15 and r['Type']=='MULTI-MSMS':
                            ctrl[g].append((float(r['Score']),dict(n=n,run=run,scan=int(scan),seq=seq,mod=r['Modifications'],mass=mass,z=zc,rt=float(r['Retention time']),mz=float(mz),form=-1,role=g,kind=r['Type'])))
            for i,(_,target,ox,ac,pred) in enumerate(models):
                if abs(pred-mass)>5 and not (direct and abs((float(mz)-H)*zc-pred)<2.1):continue
                theoretical=(mass-pred)*1e6/pred
                raw=None;shift=None
                if direct:
                    obs=(float(mz)-H)*zc
                    shift=min(range(-2,3),key=lambda k:abs(obs-k*ISO-pred))
                    raw=(obs-shift*ISO-pred)*1e6/pred
                exact=canon(target.upper())==v
                if not exact and abs(theoretical)>5 and (raw is None or abs(raw)>5):continue
                if abs(theoretical)<=5:c['label_mass']+=1
                if raw is not None and abs(raw)<=5:c['selected_mass']+=1
                rawhits.append(dict(n=n,run=run,scan=int(scan) if direct else -1,seq=seq,mod=r['Modifications'],mass=mass,z=zc,rt=float(r['Retention time']),mz=float(mz) if direct else None,form=i,role='A',kind=r['Type'],status=status,theory=theoretical,raw=raw,shift=shift,exact=exact,score=float(r['Score'] or 0)))
    table('runs','run sdrf_group technical rows reverse contaminant direct no_scan label_mass selected_mass',
          [[i,*reps[k],*[count[k][key] for key in 'rows reverse contaminant direct no_scan label_mass selected_mass'.split()]]for i,k in enumerate(names,1)])
    charges=sorted({int(k.split('_')[-1])for ctr in count.values()for k in ctr if k.startswith('charge_')})
    table('charges','charge direct',[[n,sum(ctr['charge_'+str(n)]for ctr in count.values())]for n in charges])
    table('types','status type rows',[[*k,v] for k,v in sorted(kinds.items())])
    table('assigned','status distinct_sequences any8 '+' '.join(SPANS),
          [[group,len(seq),*[len(peptides[group,p]) for p in ['any8',*SPANS]]] for group,seq in sorted(seqs.items())])
    mass_rows=[]
    for i,(part,target,ox,ac,pred) in enumerate(models):
        hs=[h for h in rawhits if h['form']==i]
        mass_rows.append([i,part,target.upper(),ox,ac,round(pred,7),
           *[sum(r['status']==s and r[f] is not None and abs(r[f])<=tol for r in hs) for tol in [4.5,5] for s,f in [('no_scan','theory'),('direct','theory'),('direct','raw')]]])
    table('masses','form part sequence ox ac neutral_Da no_scan_label4_5 direct_label4_5 selected4_5 no_scan_label5 direct_label5 selected5',mass_rows)
    unshifted=[]
    for form in range(len(models)):
        for cutoff in [4.5,5]:
            d=[r for r in rawhits if r['form']==form and r['status']=='direct' and 2<=r['z']<=5]
            def within(r,tol,s=0):return abs(r['shift'])<=s and abs(r['raw'])<=tol
            unshifted.append([form,cutoff,sum(abs(r['theory'])<=cutoff for r in d),
                              *[sum(within(r,cutoff,i)for r in d)for i in [0,1,2]],
                              sum(within(r,cutoff)and abs(r['theory'])<=cutoff for r in d),
                              len(set(r['seq']for r in d if within(r,cutoff))),
                              len(set((r['n'],r['scan'])for r in d if within(r,cutoff)))])
    table('isotopes','form tolerance_ppm theory direct_no_shift plus_minus_1 plus_minus_2 theory_and_no_shift no_shift_assignments no_shift_scans',unshifted)
    hits=[h for h in rawhits if h['status']=='direct' and 2<=h['z']<=5]
    hits.sort(key=lambda h:(not h['exact'],not(h['shift']==0 and abs(h['raw'])<=5),abs(h['theory'])>5,abs(h['shift']),abs(h['raw']),-h['score'],h['n'],h['scan']))
    jobs=[max(ctrl[g],key=lambda r:r[0])[1] for g in CONTROL if ctrl[g]]
    table('controls','gene accession distinct_direct eligible_rows picked',[[g,a,len(ctl[g]),len(ctrl[g]),int(bool(ctrl[g]))] for g,a in CONTROL.items()])
    used=set();ordr=[]
    for keys in [('seq','form'),('n',),('n','scan')]:
        categories=set()
        for h in hits:
            scan=h['n'],h['scan']
            key=tuple(h[k] for k in keys)
            if key not in categories and scan not in used:
                used.add(scan);ordr.append(h)
            categories.add(key)
    jobs+=ordr[:30]
    (root/'jobs.json').write_text(json.dumps(jobs))
    table('selection','index run role kind form assignment modifications charge neutral_Da label_ppm selected_ppm isotope_shift scan',[[i,r['n'],r['role'],r['kind'],r['form'],r['seq'],r['mod'],r['z'],r['mass'],*[(round(r[k],6) if k in r else '')for k in ['theory','raw','shift']],r['scan']] for i,r in enumerate(jobs)])
    table('hits','run status type form study_sequence modifications charge exact_seq label_ppm selected_ppm isotope_shift',
          [[h['n'],h['status'],h['kind'],h['form'],h['seq'],h['mod'],h['z'],int(h['exact']),round(h['theory'],5),round(h['raw'],5) if h['raw'] is not None else '',h['shift']]for h in rawhits])
    print('Run counts', sum(count.values(),Counter()))
    print(kinds,len(rawhits),len(hits),len(ordr),len(jobs))
if __name__=='__main__':analyze(Path(sys.argv[1]))
