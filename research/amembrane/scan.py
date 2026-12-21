"""Read the deposited MaxQuant tables. Run in this directory."""
import csv
import gzip
import io
import re
import sys
from collections import Counter,defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

csv.field_size_limit(32*1024*1024)
p=Path(sys.argv[1])
target="MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI"
def norm(s):
    return s.replace('I','L')
def write(file,fields,rows):
    with open(file+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(rows)
def table(name):
    with ZipFile(p/'results.zip') as z,z.open('txt/'+name+'.txt') as f:
        yield from csv.DictReader(io.TextIOWrapper(f,encoding='utf-8-sig'),delimiter='\t')
def accessions(s):
    return set(re.findall(r'(?:sp|tr)\|([^|]+)\|',s))
def read_seqs():
    reference={}
    for s in gzip.open(p/'ref.gz','rt').read().lstrip('>').split('\n>'):
        header,*seq=s.splitlines()
        reference[header.split('|')[1]]=''.join(seq)
    return reference

reference=read_seqs()
meta=ET.parse(p/'mq.xml')
assert meta.findtext('.//maxQuantVersion')=='1.6.5.0'
assert meta.findtext('.//minPepLen')=='7'
assert meta.findtext('.//enzymes/string')=='Trypsin/P'
assert meta.findtext('.//matchBetweenRuns')=='True'
assert meta.findtext('.//maxPeptideMass')=='4600'
assert 'reviewed_yes' in meta.findtext('.//fastaFilePath')
controls={}
spans={}
for r in csv.DictReader((p/'short.tsv').open(),delimiter='\t'):
    if not r['Transmembrane']:continue
    a=r['Entry']
    assert len(reference[a])==int(r['Length'])<=100
    g=r['Gene Names (primary)']
    typ='respiratory' if g.startswith(('ATP5M','COX6','COX7','COX8','UQCR')) else 'membrane'
    controls[a]=(g,typ)
    spans[a]=[(int(start),int(end)) for start,end in re.findall(r'TRANSMEM (\d+)\.\.(\d+)',r['Transmembrane'])]
controls.update({'P04406':('GAPDH','soluble'),'P00338':('LDHA','soluble')})

# Search the protein table from a separate membrane-enriched brain study by gene name.
with ZipFile(p/'hig.xlsx') as z:
    strings=[''.join(v.itertext())for v in ET.fromstring(z.read('xl/sharedStrings.xml'))]
    sheet=ET.fromstring(z.read('xl/worksheets/sheet1.xml'))
    genes=Counter()
    rows=sheet.findall('.//{*}row')[3:]
    for row in rows:
        c=next((x for x in row.findall('{*}c') if x.get('r').startswith('E') and x.get('t')=='s' and re.fullmatch(r'E\d+',x.get('r'))),None)
        if c is not None:genes[strings[int(c.findtext('{*}v'))].strip()]+=1
stats=Counter(reviewed=len(reference),membrane=len(controls)-2,second_rows=len(rows),second_LINC03112=genes['LINC03112'])
accepted=set()
for r in table('proteinGroups'):
    stats['protein_groups']+=1
    if any(r[k] for k in ['Reverse','Potential contaminant','Only identified by site']):continue
    stats['clean_groups']+=1
    accepted.update(accessions(r['Protein IDs']))
    stats['named_A_groups']+=int('LINC03112' in r['Fasta headers'].upper())

# Check whole reported sequences and keep a separate record of transfer-only results.
all_units={}; candidates=defaultdict(list)
for r in table('peptides'):
    stats['peptide_rows']+=1
    if r['Reverse'] or r['Potential contaminant']:continue
    seq=r['Sequence']
    assert len(seq)>=7
    stats['clean_rows']+=1
    cols=[key for key in r if key.startswith('Identification type ') and key[-1].isdigit()]
    assert len(cols)==70
    units={k[-2:] for k in cols if r[k]=='By MS/MS'}
    if units:stats['direct_rows']+=1
    if seq in target:stats['A_exact']+=1
    if norm(seq) in norm(target):stats['A_IL']+=1
    if not units:continue
    for a in accessions(r['Proteins']) & controls.keys():
        if norm(seq) in norm(reference[a]):
            all_units[seq]=units
            candidates[a].append(seq)

frags=[target[:10],target[10:34],target[34:]]
words=set(all_units)|set(frags)|{target}
neighbors=defaultdict(set)
shortlists=defaultdict(set)
for x in words:shortlists[norm(x)[:7]].add(x)
for a,s in reference.items():
    n=norm(s)
    for i in range(len(n)-6):
        for x in shortlists.get(n[i:i+7],()):
            if n.startswith(norm(x),i):neighbors[x].add(a)
for i,x in enumerate([target,*frags]):
    stats['reference_AL'+str(i)]=len(neighbors[x])

results=[]
tm=[]
for a,(g,typ) in sorted(controls.items()):
    unique=[x for x in candidates[a] if neighbors[x]=={a}]
    units=set().union(*(all_units[x] for x in unique))
    if unique and a in spans:
        assert spans[a]
        pairs=[]
        for x in unique:
            pos=norm(reference[a]).index(norm(x))+1
            assert norm(reference[a]).count(norm(x))==1
            for lo,hi in spans[a]:
                overlap=max(0,min(pos+len(x)-1,hi)-max(pos,lo)+1)
                pairs.append((overlap,int(overlap==hi-lo+1)))
        tm.append([a,g,len(reference[a]),len(unique),max(n for n,f in pairs),max(f for n,f in pairs)])
    cnt=Counter(k[-1] for k in units)
    pool=len({k[0] for k in units if k[-1]!='7'})
    results.append([a,g,typ,len(reference[a]),int(a in accepted),len(candidates[a]),len(unique),pool,*[cnt[str(i)] for i in range(1,8)],int(bool(g) and genes[g]>0)])
write('span','accession gene length unique_direct max_overlap entire_span',tm)
write('controls','accession gene category length in_group direct_peptides unique_direct pellet_brains f1 f2 f3 f4 f5 f6 f7 second_symbol',results)
for k in ['named_A_groups','A_exact','A_IL']:stats.setdefault(k,0)
write('counts','metric n',sorted(stats.items()))
print(stats)
print('direct overlap',sum(r[-2]>0 for r in tm),sum(r[-2]>=19 for r in tm),sum(r[-1] for r in tm))
