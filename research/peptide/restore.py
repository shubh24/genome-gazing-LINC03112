"""Restore source inputs for evidence.py and the spectrum screen."""
import hashlib,json,subprocess,sys
from pathlib import Path
from urllib.parse import quote
root=Path(__file__).resolve().parent
def download(name,url,md5=None):
 p=root/name
 if not p.exists():
  temp=p.with_suffix('.download')
  subprocess.run(['curl','-fLsS','--retry','4',url,'-o',str(temp)],check=True)
  if md5 and hashlib.file_digest(temp.open('rb'),'md5').hexdigest()!=md5:raise ValueError(name)
  temp.replace(p)
 if md5 and hashlib.file_digest(p.open('rb'),'md5').hexdigest()!=md5:raise ValueError(name)
 return p
ref=download('human.fasta.gz','https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=true&query=proteome%3AUP000005640%20AND%20reviewed%3Atrue&includeIsoform=true')
if hashlib.file_digest(ref.open('rb'),'sha256').hexdigest()!='4d15a4f2c5ed0eba1fa20b82ed4dcbcb7891510ff22bb874cbf51204311e1ece':
 print('UniProt download differs from original. The reference or compression can change.')
if '--reference-only' not in sys.argv:
 files=json.loads((root/'zen.json').read_text())['files']
 for name,start in [('gtex','GTEx_StringTie_proteins_dedup.fa.gz'),('S4','Table_S4_'),('S5','Table_S5_'),('multi','20220127peptides_more'),('other','20231210NW_pep.pepquery.other'),('multiple.EachLoc','20231210NW_pep.pepquery.multiple.EachLoc')]:
  f=next(r for r in files if r['key'].startswith(start))
  download(name+'.gz','https://zenodo.org/records/10417233/files/'+quote(f['key'])+'?download=1',f['checksum'].split(':')[1])
