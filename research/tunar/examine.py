"""Evaluate predicted and recorded fragment patterns in separate tables."""
from pathlib import Path
import sys,csv,re,gzip,base64,zlib,struct,collections
from scoring import score,aa,water,proton
work=Path(sys.argv[1])
def write(name,head,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(head.split())
        w.writerows(rows)
header='cuts possible intensity score pass_screen shuffle_tail pass_both'
T='MVITSENDEDRGGQEKESKEESVLAMLGIIGTILNLIVIIFVYIYTTL'
A='MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI'
assert len(T)==48 and len(A)==42
def norm(p):return p.replace('I','L')
def predictions():
    ev={}
    for l in (work/'PXD050991_evidence.txt').open():
        if 'A0A1B0GTB2' in l:
            x=l.split('\t')
            ev[x[3]]=(x[0],int(x[7]))
    assert len(ev)==7
    out=[]
    with (work/'model_msms.txt').open() as f:
        for l in f:
            row=l.rstrip().split('\t')
            if row[-1] not in ev:continue
            p,z=ev[row[-1]]
            assert p in T
            # For these records the field named Masses repeats the intensities.
            # Construct ideal singly charged masses from the model ion labels.
            peaks=[]
            for label,intensity,field in zip(*(s.split(';') for s in row[5:8]),strict=True):
                assert abs(float(field)-float(intensity))<.006
                assert re.fullmatch('[by][0-9]+',label)
                n=int(label[1:])
                ion=p[:n] if label.startswith('b') else p[-n:]
                mz=sum(aa[c] for c in ion)+proton+(water if label.startswith('y') else 0)
                peaks.append([mz,float(intensity)])
            out.append([row[-1],p,z,len(peaks),*score([aa[x] for x in p],z,peaks)])
            if len(out)==7: break
    assert len(out)==7
    write('model','library_id peptide charge peaks '+header,out)
def real():
    # Select all TUNAR assignments, including weak ones. Retain high-confidence
    # unmodified controls of the same length and charge in scans 1 to 45000.
    src=gzip.open(work/'mzid.gz','rb').read()
    ids=set(re.findall(rb'\|TUNAR_HUMAN" id="DBSeq(\d+)"',src))
    assert ids
    decoys=set(re.findall(rb'<PeptideEvidence [^>]*isDecoy="true" id="([^"]+)',src))
    assert decoys
    hits={}
    for m in re.finditer(rb'<SpectrumIdentificationResult spectrumID="scan=(\d+)"[^>]+>\s*<SpectrumIdentificationItem ([^>]+)>(.*?)</SpectrumIdentificationItem>',src,re.S):
        scan=int(m[1])
        refs=set(re.findall(rb'peptideEvidence_ref="PepEv_(\d+)_',m[3])).intersection(ids)
        if scan>45000 and not refs:continue
        k='TUNAR' if refs else 'control'
        q,pq=[float(re.search(b'name="MS-GF:'+i+b'" value="([^"]+)',m[3])[1]) for i in (b'QValue',b'PepQValue')]
        raw=re.search(b'peptide_ref="Pep_([^"]+)',m[2])[1].decode()
        if k!='TUNAR':
            if not raw.isalpha() or q>.01 or pq>.01 or 'C' in raw: continue
            if len(raw)!=16 or b'chargeState="2"' not in m[2]:continue
            if not set(re.findall(rb'peptideEvidence_ref="([^"]+)',m[3]))-decoys: continue
        seq=re.sub('[^A-Z]','',raw)
        if k=='TUNAR':
            assert seq in T and raw in ('[+42M+16VITSENDEDRGGQEK','M+16VITSENDEDRGGQEK')
        hits[scan]=(k,raw,seq,q,pq,float(re.search(b'experimentalMassToCharge="([^"]+)',m[2])[1]),int(re.search(b'chargeState="(\\d+)',m[2])[1]))
    assert sum(v[0]=='TUNAR' for v in hits.values())==7
    b=b''.join(next(work.glob(f'*.mzXML_{j}_{j+20000000}')).read_bytes() for j in range(0,140000000,20000000))
    out=[]
    for m in re.finditer(b'<scan num="(\\d+)"',b):
        scan=int(m[1])
        if scan not in hits:continue
        end=b.index(b'</scan>',m.end())
        block=b[m.start():end]
        k,raw,p,q,pq,mz,z=hits[scan]
        x=re.search(b'<precursorMz [^>]*precursorCharge="(\\d+)"[^>]*>([^<]+)',block)
        assert x and int(x[1])==z and abs(float(x[2])-mz)<.001
        assert b'precision="64"' in block and b'compressionType="zlib"' in block
        data=zlib.decompress(base64.b64decode(re.search(b'<peaks [^>]+>([^<]+)',block)[1]))
        peaks=[list(x) for x in struct.iter_unpack('>dd',data)]
        assert len(peaks)==int(re.search(b'peaksCount="(\\d+)',block)[1])
        a=[aa[x] for x in p]
        if '+16' in raw:a[0]+=15.994915
        if '+42' in raw:a[0]+=42.010565
        ppm=min([(mz/((sum(a)+water+iso*1.003355)/z+proton)-1)*1e6 for iso in range(3)],key=abs)
        assert abs(ppm)<25
        out.append([scan,k,raw,z,round(ppm,3),q,pq,*score(a,z,peaks)])
    assert {x[0] for x in out}==set(hits)
    assert sum(x[1]=='TUNAR' for x in out)==7
    write('observed','scan reference peptide charge ppm psm_q peptide_q '+header,out)
    print(collections.Counter((x[1],x[-1]) for x in out),max(abs(x[4]) for x in out))
if __name__=='__main__':
    if 'real' in sys.argv or len(sys.argv)==2:real()
    if 'model' in sys.argv or len(sys.argv)==2:predictions()
