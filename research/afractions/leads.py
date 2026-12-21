"""Summarize a limited repository search for matched neuronal fractions."""
import csv
import hashlib
import json
from pathlib import Path
import re
import sys
from urllib.parse import quote
from xml.etree import ElementTree as ET
from zipfile import ZipFile
from fetch import get
from scan import write

terms=['spatial proteomics','organelle mapping','cellular fractionation','subcellular proteomics','membrane cytosol','neuronal fractionation','membrane soluble neuron','organelle maps']
selected=['PXD014284','PXD014350','PXD063724','PXD063188','PXD045861','PXD040310','PXD022378']

def summary(p):
    rows=[]
    projects={}
    for j,term in enumerate(terms):
        url='https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects?keyword='+quote(term)+'&pageSize=100'
        file=p/f'pride{j}.json'
        get(url,file)
        data=json.load(open(file))
        rows.append((term,len(data),url))
        for v in data:projects[v['accession']]=v
    write('queries','term returned source',rows)
    broad=['neuron','neural','neuroblastoma','ipsc','brain']
    near=[i for i,v in projects.items() if any(k in (v['title']+' '+v['projectDescription']).lower() for k in broad)]
    write('study_leads','project considered_in_detail',[(i,int(i in selected))for i in sorted(near)])
    print(len(projects),'distinct projects,',len(near),'with a broad term')
    sources=[]
    for local,url in [
        ('mapping.csv','https://ftp.pride.ebi.ac.uk/pride/data/archive/2022/09/PXD022378/Sample_mapping.csv'),
        ('mousetable.xlsx','https://pmc-oa-opendata.s3.amazonaws.com/PMC5775508.1/mmc3.xlsx')]:
        file=p/local
        get(url,file)
        sources.append([local,file.stat().st_size,hashlib.sha256(file.read_bytes()).hexdigest(),url])
    write('mouse_sources','file bytes sha256 source',sources)
    keys=list(csv.DictReader(open(p/'mapping.csv')))
    assert len(keys)==22
    membrane=[r for r in keys if r['Fraction']=='MEM']
    assert len(membrane)==2 and all(r['Treatment']=='pooled' for r in membrane)
    with ZipFile(p/'mousetable.xlsx') as z:
        strings=[''.join(n.itertext()) for n in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        cells=[s for s in strings if re.fullmatch(r'Intensity MC_Map\d_\w+',s)]
        assert len(cells)==34
        for j in range(1,6):
            assert (f'Intensity MC_Map{j}_Cyt' in cells)==(j>=2)
            assert all(f'Intensity MC_Map{j}_{x}K' in cells for x in ['01','03','06','12','24','80'])
if __name__=='__main__':
    summary(Path(sys.argv[1]))
