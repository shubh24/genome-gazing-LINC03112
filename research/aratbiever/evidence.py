"""Recover exactly the verified evidence.txt member if the full ZIP transfer stalls."""
import struct,zlib,hashlib,sys,subprocess,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

URL='https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/01/PXD016552/MaxQuant_Output.zip'
MIRROR='https://ftp.ebi.ac.uk/pride-archive/2020/01/PXD016552/MaxQuant_Output.zip'
END=108233495
TOTAL=115663294
SIZE=4000000
def fill(root):
    def portion(args):
        offset,length,argsfile=args
        path=root/argsfile
        n=path.stat().st_size if path.exists() else 0
        for attempt in range(90):
            if n==length:return
            amount=min(length-n,500000)
            req=f'{offset+n}-{offset+n+amount-1}'
            head=root/f'head_{offset}'
            out=subprocess.run(['curl','-fsSL','--connect-timeout','8','--max-time','35','--max-filesize',str(amount),'--range',req,'-D',str(head),MIRROR if attempt%2 else URL],capture_output=True)
            if out.stdout and f'content-range: bytes {req}/{TOTAL}' in head.read_text().lower():
                assert len(out.stdout)<=amount
                with path.open('ab') as f:f.write(out.stdout)
                n+=len(out.stdout)
                print(offset,n,flush=True)
            else:time.sleep(.5)
        raise RuntimeError((offset,n))
    todo=[]
    for k in range(0,END,SIZE):
        path=root/f'block_{k}'
        if path.exists():continue
        length=min(SIZE,END-k)
        part=root/f'block_{k}.part'
        pos=part.stat().st_size if part.exists() else 0
        if min(length,pos)==length: continue
        if length==SIZE and pos<2000000:
            todo.extend([(k,2000000,part.name),(k+2000000,2000000,f'tail_{k}')])
        else:todo.append((k,length,part.name))
    with ThreadPoolExecutor(max_workers=3) as pool:list(pool.map(portion,todo))

def unpack(root):
    d=zlib.decompressobj(-15)
    crc=total=0
    h=hashlib.sha256()
    with (root/'evidence.txt').open('wb') as f:
        for k in range(0,END,SIZE):
            path=root/f'block_{k}'
            if not path.exists():path=root/f'block_{k}.part'
            data=path.read_bytes()
            if len(data)==2000000:data+=(root/f'tail_{k}').read_bytes()
            end=min(SIZE,END-k)
            assert len(data)>=end
            if k==0:
                header=struct.unpack('<4s5H3I2H',data[:30])
                assert header[0]==b'PK\x03\x04' and header[3]==8 and header[6:9]==(147135416,108233425,495874030)
                assert 30+sum(header[-2:])==70 and data[30:42]==b'evidence.txt'
            txt=d.decompress(data[70 if k==0 else 0:end])
            crc=zlib.crc32(txt,crc)
            total+=len(txt)
            f.write(txt)
            h.update(txt)
    assert d.eof and total==495874030 and crc==147135416
    print(total,crc,h.hexdigest(),flush=True)
if __name__=='__main__':
    p=Path(sys.argv[1])
    fill(p)
    unpack(p)
