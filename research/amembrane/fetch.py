"""Fetch public inputs in a temporary directory and record file hashes."""
import csv,hashlib,sys,subprocess
from pathlib import Path
from zipfile import ZipFile

p=Path(sys.argv[1])
p.mkdir(parents=True,exist_ok=True)
urls={
'results.zip':'https://ftp.pride.ebi.ac.uk/pride/data/archive/2022/05/PXD027456/txt.zip',
'mq.xml':'https://ftp.pride.ebi.ac.uk/pride/data/archive/2022/05/PXD027456/mqpar_txt.txt',
'hig.xlsx':'https://ftp.pride.ebi.ac.uk/pride/data/archive/2019/09/PXD014376/Higginbotham2019-idsum.dquan.xlsx',
'ref.gz':'https://rest.uniprot.org/uniprotkb/stream?query=%28proteome%3AUP000005640%29%20AND%20%28reviewed%3Atrue%29&format=fasta&compressed=true',
'short.tsv':'https://rest.uniprot.org/uniprotkb/stream?query=%28proteome%3AUP000005640%29%20AND%20%28reviewed%3Atrue%29%20AND%20%28length%3A%5B1%20TO%20100%5D%29&fields=accession,gene_primary,length,ft_transmem,protein_name&format=tsv'}
out=[]
for name,url in urls.items():
    f=p/name
    if not f.is_file():
        extra=['--range','6092234331-6139605238'] if name=='results.zip' else []
        subprocess.run(['curl','-fsSL','--max-filesize','47370908','--retry','3','--retry-all-errors','--max-time','240',*extra,url,'-o',f],check=True)
    b=f.read_bytes()
    if name=='results.zip':
        assert len(b)==47370908
        with ZipFile(f) as z:
            assert z.getinfo('txt/peptides.txt').header_offset==0
    if name=='hig.xlsx':
        assert hashlib.sha1(b).hexdigest()=='21dac1d13edca7ca1c2fd20591031179fd6a1085'
    out.append([name,len(b),hashlib.sha256(b).hexdigest(),url])
with open('sources.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['input','bytes','sha256','source'])
    w.writerows(out)
