"""Check Mascot report links, assess target recovery, and summarize results."""
from pathlib import Path
import csv,collections,json,re,sys
from scan import D,read,write,groups,published
def passed(h):
 return h['passes'] and h['tail']<=.01
def alternate(h):
 return h['alternate_passes'] and h['alternate_tail']<=.01
lookup=collections.defaultdict(set)
batches={}
bait_counts=collections.Counter()
for p in D.glob('batch*.csv'):
 for r in csv.DictReader(p.open()):
  dat=r['file'].split('.')[0]
  batch=int(p.name.split('.')[0][5:])
  lookup[(int(r['charge']),round(float(r['mass']),4))].add(dat)
  if dat in batches:assert batches[dat]==batch
  batches[dat]=batch
  bait_counts[dat,r['accession']]+=1
assert len(batches)==60
def match(run):
 p=D/(run+'.mapping.json')
 if p.exists():return json.loads(p.read_text())
 # Map each measured precursor to DAT lists using a rounded mass and charge.
 n=collections.Counter()
 for mz,z in re.findall(rb'PEPMASS=([\d.]+)[^\n]*\nCHARGE=(\d+)\+',(D/(run+'.mgf')).read_bytes()):
  n.update(lookup.get((int(z),round(float(mz),4)),()))
 (a,b),(c,d)=n.most_common(2)
 m=dict(dat=a,overlap=b,second=c,next_overlap=d,batch=batches[a])
 p.write_text(json.dumps(m));return m
checks=[];psms=[];all_hits=[]
for f in sorted(D.glob('OV*.hits.json')):
 r=json.load(f.open());hits=r.pop('hits')
 run=r['run']
 m=match(run)
 row=dict(**r,**m,FE65_reported=bait_counts[m['dat'],'O00213'],APP_reported=bait_counts[m['dat'],'P05067'])
 for g in groups:
  row[g+'_pass']=len({h['scan'] for h in hits if h['group']==g and passed(h)})
 checks.append(row)
 for p in published:
  if p['dat']!=m['dat']:continue
  these=[h for h in hits if p['seq']==h['peptide'] and int(p['charge'])==h['z'] and abs(h['mz']-float(p['mz']))<.0002]
  these.sort(key=lambda h:abs(h['mz']-float(p['mz'])))
  one=these[0] if these else None
  psms.append(dict(run=run,bait=r['bait'],dat=p['dat'],peptide=p['seq'],unique=p['unique'],reported_mz=p['mz'],nearby=len(these),
                   nearest_scan=one['scan'] if one else '',error=round(abs(one['mz']-float(p['mz'])),7) if one else '',
                   passes=passed(one) if one else False,alternate=bool(alternate(one)) if one else False))
 all_hits.extend(hits)
print('verified runs',len(checks),'spectra',sum(x['spectra'] for x in checks))
print('distinct DATs',len({x['dat'] for x in checks}),'min relative separation',min(x['overlap']/x['next_overlap'] for x in checks))
print('fraction mismatches',[(x['run'],x['fraction'],x['batch']) for x in checks if int(x['fraction'])!=x['batch']])
print('mapped SERCA2 entries',len(psms),'located',sum(bool(x['nearby']) for x in psms),
      'passed',sum(x['passes'] for x in psms),'alternate',sum(x['alternate'] for x in psms))
result=[]
for name,seqs in groups.items():
 for q in seqs:
  data=[h for h in all_hits if h['peptide']==q]
  row=dict(group=name,peptide=q,mass=len(data),screen=sum(h['passes'] for h in data),
           shuffle=sum(passed(h) for h in data),alternate_mass=sum(h['alternate_passes'] is not None for h in data),
           alternate_pass=sum(bool(alternate(h)) for h in data))
  result.append(row);print(*row.values())
if len(checks)==60:
 assert len(set(x['dat'] for x in checks))==60
 write('calibration.csv',psms);write('summary.csv',result);write('mapping.csv',checks)
