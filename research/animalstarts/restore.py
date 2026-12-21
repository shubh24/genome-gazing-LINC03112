"""Optional. Recreate the intermediate rodent files from large public archives."""
import os,sys,subprocess,shutil,csv
from pathlib import Path

folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'public_methods'))
import reproduce
job=sys.argv[1]
assert job in ('mouse_short','mouse_long','rat')
out=Path(os.environ['WORK']).resolve()/job/'research'/'analysis'
out.mkdir(parents=True,exist_ok=False)
os.environ['PYTHONHASHSEED']='0'
os.chdir(out)
if job=='rat':
 reproduce.rat()
elif job=='mouse_long':
 reproduce.mouse()
else:
 src=folder.parent.parent/'development'
 ref=folder.parent/'mouse'
 shutil.copyfile(ref/'window.txt','window.txt')
 with open('window.keys','w') as f:
  subprocess.run([sys.executable,str(ref/'keys.py')],stdout=f,check=True)
 subprocess.run(['cc','-O3',str(src/'pairscan.c'),'-o','pairscan'],check=True)
 expected={r['run']:r['pairfile_sha256'] for r in csv.DictReader((ref/'verified.csv').open())}
 rows=list(csv.DictReader((folder.parent/'archives.csv').open()))
 for r in rows:
  name=Path(r['path']).name
  if name not in expected:continue
  reproduce.fetch(r['download'],name,size=int(r['bytes']),md5=r['verified_md5'])
  with open(name+'.pairs','wb') as f,subprocess.Popen(['vdb-dump',str(out/name),'-C','READ','-f','tab'],stdout=subprocess.PIPE) as p:
   subprocess.run(['./pairscan','window.keys'],stdin=p.stdout,stdout=f,check=True)
   assert p.wait()==0
  assert reproduce.digest(name+'.pairs')==expected[name]
  Path(name).unlink()
 assert len(list(out.glob('*.pairs')))==6
print('Intermediate files in',out)
