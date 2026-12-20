from pathlib import Path
import subprocess as sp, hashlib, csv, json, collections, re, tempfile
D=Path('.')
db={r['run_accession']:r for f in D.glob('*.tsv') for r in csv.DictReader(open(f),delimiter='\t')}
s=json.load(open('rn7.json'))['dna'].upper()
rat=s[s.rfind('ATGCAG'):][:129]
human=json.load(open('human.json'))['dna'].translate(str.maketrans('ACTG','TGAC'))[::-1]
aln=json.load(open('pair.json'))[0]['alignments']
assert aln[0]['seq']==human
refs={'Rattus norvegicus':rat,'Homo sapiens':human,'Macaca mulatta':aln[1]['seq']}
assert all(len(a)==129 and a.startswith('ATG') and a.endswith('TGA') for a in refs.values())
with tempfile.TemporaryDirectory() as tmp,open('runs.csv','w') as stats,open('sensitivity.csv','w') as out,open('matches.csv','w') as matches:
 exe=tmp+'/scan'
 sp.run(['cc','-O3','exact.c','-lz','-o',exe],check=True)
 w=csv.writer(stats);v=csv.writer(out);u=csv.writer(matches)
 w.writerow('run species bytes expected_bytes prefix_md5 complete_md5_match reads expected_reads matches distinct_reads positions_covering_35'.split())
 v.writerow('run filter raw_offset codon35 codons27_41 most_frequent_codons_in_window maximum_count'.split())
 u.writerow('run record read_start_zero_based reference_start_zero_based exact_length identical_read_group'.split())
 for p in sorted((Path.home()/'Downloads').glob('SRR959629[79].fastq.gz')):
  id=p.name.split('.')[0]
  if id not in db or p.stat().st_size!=int(db[id]['fastq_bytes']):continue
  r=db[id];species=r['scientific_name'];ref=refs[species];size=p.stat().st_size
  with p.open('rb') as f:
   md5=hashlib.file_digest(f,'md5').hexdigest();f.seek(0)
   res=sp.run([exe,ref],stdin=f,capture_output=True,text=True)
  assert p.stat().st_size==size
  assert 'zlib -5' in res.stderr or 'zlib 0' in res.stderr,res.stderr
  reads=int(res.stderr.split()[1]);a=[];uniq={};cover=0
  for row in res.stdout.splitlines():
   n,x,y,m,s=row.split();x,y,m=map(int,(x,y,m))
   assert s[x:x+m]==ref[y:y+m] and m>=21
   a.append(y-x);uniq.setdefault(s,(len(uniq)+1,y-x));cover+=y<=102 and y+m>=105
   u.writerow([id,n,x,y,m,uniq[s][0]])
  z=[id,species,size,r['fastq_bytes'],md5,md5==r['fastq_md5'],reads,r['read_count'],len(a),len(uniq),cover]
  print(*z,flush=True);w.writerow(z)
  if species!='Rattus norvegicus':continue
  for mode,arr in [('all',a),('distinct',[x[1] for x in uniq.values()])]:
   for offset in range(13,20):
    c=collections.Counter((pos+offset)//3+1 for pos in arr);window=range(27,42)
    mx=max(c[i] for i in window)
    v.writerow([id,mode,offset,c[35],sum(c[i] for i in window),' '.join(str(i) for i in window if c[i]==mx) if mx else '',mx])
