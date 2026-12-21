"""Log compressed ranges and checksums for this study."""
import hashlib
from pathlib import Path
import sys
import zipfile
from timing import write

def sources(w):
    records=[]
    for key in ('tdf','MQ_NM','MQ_MP'):
        source=w/('tail' if key=='tdf' else key+'_tail')
        name='analysis.tdf' if key=='tdf' else 'accumulatedMsmsScans.txt'
        with zipfile.ZipFile(source) as z:
            for a in z.infolist():
                if a.filename.split('/')[-1] not in [name,'analysis.tdf_bin']:continue
                sha=''
                if a.filename.endswith('/'+name):
                    with (w/key).open('rb') as f:
                        sha=hashlib.file_digest(f,'sha256').hexdigest()
                records.append([key,a.filename.split('/')[-1],a.compress_type,a.compress_size,a.file_size,hex(a.CRC),sha])
    write('sources','file member method compressed_bytes uncompressed_bytes CRC32 sha256',records)
if __name__=='__main__':sources(Path(sys.argv[1]))
