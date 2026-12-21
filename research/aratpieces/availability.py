"""Can PRIDE retrieve the underlying Bruker records? Only probe availability."""
from pathlib import Path
from urllib.parse import quote
import json
import subprocess
import sys
from survey import write,read

def probe(w):
    table=[]
    # This uses known raw file keys. The combined scan number is not a vendor scan number.
    for ar in ('MQ_NM','MQ_MP'):
        key=next(read(w/(ar+'_summary.txt'),'\t'))['Raw file']
        for ext in ['','.d']:
            usi=f'mzspec:PXD040890:{key}{ext}:index:0'
            url='https://www.ebi.ac.uk/pride/proxi/archive/v0.1/spectra?usi='+quote(usi)+'&resultType=full'
            result=subprocess.run(['curl','-sSL','-m','25','--retry','1','-w','\\n%{http_code}',url],capture_output=True)
            body,code=result.stdout.rsplit(b'\n',1)
            print(usi,code,body[:180],flush=True)
            status='unknown'
            try:
                r=json.loads(body)
                if isinstance(r,list) and len(r):r=r[0]
                if isinstance(r,dict):status=r.get('status','unknown')
            except ValueError:pass
            table.append([ar,ext,0,code.decode(),status,result.returncode])
    write('availability','first_run extension index http status exit_code',table)

if __name__=='__main__':probe(Path(sys.argv[1]))
