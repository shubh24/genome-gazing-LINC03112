"""Fetch the two public references, gene maps and transcript checks for E105."""
import csv
import hashlib
import subprocess
import sys
from pathlib import Path

REFS={
    'lamp':('GCF_048934315.1','UKy_Petmar_22M1.pri1.0','e57a610da00c06ebf2b4f578caa56a9d','bf5680e212f04fe338f3089a8860d12d'),
    'hag':('GCF_040869285.1','UKY_Mglu_1.0','f9127faafe6c7907c9143d4d6d440f45','628053bef715a44effc45783e68eddc9'),
}
TX=('XM_068132771.1,XM_068132778.1,XM_032976988.2,XM_032976986.2,'
    'XR_012942191.1,XM_032956253.2,XM_032956692.2,XM_076053538.1')

def get(work,name,url,md5=''):
    p=work/name
    if not p.exists():
        subprocess.run(['curl','-fsSL','--max-time','900','--retry','1',url,'-o',p],check=True)
    if md5:
        with open(p,'rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==md5
    with open(p,'rb') as f:digest=hashlib.file_digest(f,'sha256').hexdigest()
    return [name,p.stat().st_size,digest,md5,url]

def main(work):
    rows=[]
    for name,(tag,build,md5seq,md5gtf) in REFS.items():
        num=tag[4:13]
        prefix=f'https://hgdownload.soe.ucsc.edu/hubs/GCF/{num[:3]}/{num[3:6]}/{num[6:]}/{tag}/'
        rows.append(get(work,name+'.2bit',prefix+tag+'.2bit',md5seq))
        rows.append(get(work,name+'.gtf.gz',prefix+'genes/'+tag+'_'+build+'.ncbiRefSeq.gtf.gz',md5gtf))
        rows.append(get(work,name+'.report',prefix+tag+'_assembly_report.txt'))
    url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore'
    rows.append(get(work,'annot.fa',url+'&id='+TX+'&rettype=fasta&retmode=text'))
    with open('sources.csv','w',newline='') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(['file','bytes','sha256','md5_UCSC','source'])
        w.writerows(rows)
if __name__=='__main__':main(Path(sys.argv[1]))
