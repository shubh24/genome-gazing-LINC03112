import zipfile,json,subprocess,pathlib,sys
p=pathlib.Path
total=json.load(open('record.json'))['files'][0]['size']
with zipfile.ZipFile('index.tail') as z:
 for suffix in sys.argv[1:]:
  f,=[x for x in z.infolist() if x.filename.endswith('/'+suffix)]
  start=total-p('index.tail').stat().st_size+f.header_offset
  end=min(total-1,start+f.compress_size+512)
  tmp=p(suffix+'.chunk')
  if not tmp.exists() or tmp.stat().st_size!=end-start+1:
   subprocess.run(['curl','-fsSL','--retry','2','--max-time','160','--max-filesize',str(end-start+1),'-r',f'{start}-{end}','https://zenodo.org/records/16897791/files/V47.zip','-o',str(tmp)],check=True)
  assert tmp.stat().st_size==end-start+1
  with open(suffix+'.tmp','wb') as h:
   h.seek(start);h.write(tmp.read_bytes());h.seek(total-p('index.tail').stat().st_size);h.write(p('index.tail').read_bytes())
  with zipfile.ZipFile(suffix+'.tmp') as zz,zz.open(f.filename) as src,open(suffix,'wb') as dest:
   while b:=src.read(1<<20):dest.write(b)
  tmp.unlink();p(suffix+'.tmp').unlink();print(suffix,'verified',flush=True)
