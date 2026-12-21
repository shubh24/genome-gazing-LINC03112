#!/usr/bin/env python3
"""Check the contents of a published expression library, without a gene-name filter."""
import csv, hashlib, io, re, sys
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree

HERE=Path(__file__).resolve().parent
ARCHIVE='e59d64b78ca5f6effddd500255edf4656505af789fda1bedeb6a52fe89067e47'
SHEET='4f9f00ab52bea0b86795edf2284c130057a8c075f8c92228cce9502e50ce2da8'

def targets():
    with (HERE/'../animalstarts/sequences.csv').open() as f:
        a,=[r['prediction'].removesuffix('*') for r in csv.DictReader(f) if r['assembly']=='hg38']
    with (HERE/'../evolution/frames.csv').open() as f:
        b,=[r['predicted_if_ATG_and_stop'] for r in csv.DictReader(f) if r['assembly']=='hg38']
    assert len(a)==42 and len(b)==73
    return {'A':a,'B':b}

def library(path):
    raw=path.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==ARCHIVE
    table=ZipFile(io.BytesIO(raw)).read('Lafranchi Supplementary Table 1.xlsx')
    assert hashlib.sha256(table).hexdigest()==SHEET
    with ZipFile(io.BytesIO(table)) as z:
        strings=[''.join(c.itertext()) for c in ElementTree.fromstring(z.read('xl/sharedStrings.xml'))]
        body=ElementTree.fromstring(z.read('xl/worksheets/sheet1.xml'))
    records=[]
    for row in body.findall('.//{*}row'):
        fields={}
        for c in row.findall('{*}c'):
            col=re.sub('[0-9]','',c.get('r'))
            v=c.findtext('{*}v')
            if col in 'ABCD' and len(col)==1 and v:
                fields[col]=strings[int(v)] if c.get('t')=='s' else v
        if fields:
            assert set(fields)==set('ABCD')
            records.append(fields)
    head=records.pop(0)
    assert head['C']=='cDNA library seq' and head['D']=='Original seq'
    assert len(records)==11338
    return records

def normal(seq):
    return seq.strip().upper().removesuffix('*')

def count(seqs,query):
    return [len(seqs),len(set(seqs)),min(map(len,seqs)),max(map(len,seqs)),
            sum(len(s)==len(query) for s in seqs),sum(s==query for s in seqs),
            sum(query in s for s in seqs),sum(query[1:] in s for s in seqs)]

def results(archive):
    records=library(archive)
    for k in ['C','D']:
        seqs=[normal(r[k]) for r in records if r[k].strip()!='-']
        assert all(re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',s) for s in seqs)
        for name,q in targets().items():
            yield [name,k,len(q),*count(seqs,q)]

if __name__=='__main__':
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow('query column length rows unique_sequences shortest longest equal_length exact contained contained_without_first'.split())
    out.writerows(results(Path(sys.argv[1])))
