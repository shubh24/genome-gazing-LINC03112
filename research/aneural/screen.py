"""Search Duffy et al. Table 2 and deposited PRIDE reference sequences."""
import csv
import hashlib
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

A="MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI"

def sheets(path):
    with ZipFile(path) as z:
        strings=["".join(t.text or "" for t in i.findall(".//{*}t")) for i in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        wb=ET.fromstring(z.read("xl/workbook.xml"))
        for i, sheet in enumerate(wb.find("{*}sheets"), 1):
            if i==1: continue
            rows=[]
            tab=ET.fromstring(z.read("xl/worksheets/sheet%d.xml"%i))
            for row in tab.find("{*}sheetData"):
                d={}
                for c in row:
                    v=c.findtext("{*}v")
                    if v is not None:
                        d[re.sub("[0-9]","",c.get("r"))]=strings[int(v)] if c.get("t")=="s" else v
                if d:rows.append(d)
            yield sheet.get("name"), rows
TUNAR='MVITSENDEDRGGQEKESKEESVLAMLGIIGTILNLIVIIFVYIYTTL'
PARTS=(A[:10],A[10:34],A[34:])
SOURCES=["prenatal_cortex","adult_cortex","NGN2"]
PRIDE="https://ftp.pride.ebi.ac.uk/pride/data/archive/2022/09/PXD035950/"
TABLE="https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-022-01164-9/MediaObjects/41593_2022_1164_MOESM3_ESM.xlsx"
KD=dict(zip("ARNDCQEGHILKMFPSTWYV",[18,-45,-35,-35,25,-35,-35,-4,-32,45,38,-39,19,28,-16,-8,-7,-9,-13,42]))

def anchor(s):
    return max(sum(KD[x] for x in s[i:i+19]) for i in range(len(s)-18))

def il(s):
    return s.replace("I","L")

def fasta(file):
    items={}
    for line in file.read_text().splitlines():
        if line.startswith(">"):
            key=line[1:].strip()
            assert key not in items
            items[key]=""
        else:
            items[key]+=line.strip().rstrip("*")
    return items

def write(name,keys,rows):
    with open(name+".csv","w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(keys.split())
        w.writerows(rows)

def compare(name,seqs):
    aa=list(seqs)
    items=list(map(il,aa))
    windows=re.compile("|".join(il(A[i:i+7]) for i in range(len(A)-6)))
    def matches(q):
        q=il(q)
        return sum(q in s for s in items)
    return [name,len(aa),len(set(aa)),sum(A in s for s in aa),matches(A),*(matches(s) for s in PARTS),
            sum(bool(windows.search(s)) for s in items),matches(TUNAR)]

def run(p):
    import json
    names={x['fileName']:x for x in json.loads((p/'list.json').read_text())}
    files=[]
    def verify(name):
        path=p/name
        data=path.read_bytes()
        if name!='stable2.xlsx':
            assert hashlib.sha1(data).hexdigest()==names[name]['checksum'],name
            assert len(data)==names[name]['fileSizeBytes']
        files.append([name, len(data),hashlib.sha256(data).hexdigest(),TABLE if name=='stable2.xlsx' else PRIDE+name])
        return path
    table=list(sheets(verify('stable2.xlsx')))
    sets=[]; summaries=[]; controls=[]; loci=[]; searches=[]; shared=[]; longer=[]
    for name,rows in table:
        assert rows[0]['P']=='Peptide_Sequence'
        entries=rows[1:]
        assert all(len(r['P'])==int(r['R']) for r in entries)
        sets.append({r['A'] for r in entries})
        summaries.append(compare(name,(r['P'] for r in entries)))
        for r in entries:
            protein=r['P']
            for i in range(len(A)-6):
                hit=il(protein).find(il(A[i:i+7]))
                if hit!=-1:
                    shared.append([name,r['B'],len(protein),i+1,A[i:i+7],hit+1,protein[hit:hit+7]])
        x=[r for r in entries if r['B'] in ('chrX','chrY')]
        overlapped=sum(min(int(r['D']),int(r['E']))<=2584154 and max(int(r['D']),int(r['E']))>=2584026 for r in x)
        loci.append([name,len(entries),len(sets[-1]),len(x),overlapped,sum(32<=len(r['P'])<=52 for r in entries)])
    for i,sample in enumerate(SOURCES):
        root=ET.parse(verify(sample+'_mqpar.xml'))
        assert 'Trypsin/P' in [k.text for k in root.iter('string')]
        ref=fasta(verify(sample+'_reference_ORFs.fa'))
        rows=table[i][1][1:]
        exact=sum(ref.get(r['A'])==r['P'] for r in rows)
        searches.append([sample,len(ref),len(rows),exact,root.findtext('minPepLen'),root.findtext('maxPeptideMass')])
        summaries.append(compare(sample+'_database',ref.values()))
        for seq in ref.values():
            pos=il(seq).find(il(TUNAR))
            if pos!=-1:
                longer.append([sample,len(seq),pos,len(seq)-pos-len(TUNAR),int(TUNAR in seq)])
        known={r['P'] for r in rows}
        short={s for s in ref.values() if 32<=len(s)<=52 and set(s)<=KD.keys()}
        scores={s:anchor(s) for s in short}
        for tag,group in (('all',short),('at_least_2',{s for s in short if scores[s]>=380}),('at_or_above_A',{s for s in short if scores[s]>=anchor(A)}),('below_A',{s for s in short if scores[s]<anchor(A)})):
            controls.append([sample,tag,len(group),len(group&known),max((scores[s] for s in group),default=''),max((scores[s] for s in group&known),default='')])
    write('short_match','source chrom protein_length A_position A_word protein_position protein_word',shared)
    write('TUNAR','source reference_length extra_before extra_after exact_string',longer)
    write('searches','source reference_ORFs table_rows exact_id_sequence_matches min_peptide_length max_peptide_mass_Da',searches)
    write('controls','source peak_KD19 distinct_32_52_residues in_table max_KDsum_database max_KDsum_in_table',controls)
    write('matches','source n unique exact_A A_IL first_IL middle_IL last_IL any7_IL TUNAR_IL',summaries)
    write('loci','source rows unique_ORF_ID X_or_Y A_overlap short32_52',loci)
    write('sources','file bytes sha256 url',files)
    print('Brain tissue unique IDs',len(sets[0]|sets[1]|sets[3]),'with NGN2',len(set.union(*sets)))
if __name__=='__main__':
    run(Path(sys.argv[1]))
