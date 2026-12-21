"""Compare public mRNA and expressed sequence tag alignments with A."""
from dna import *
out=[]; retained={}
for r in csv.DictReader(open('sequences.csv')):
 db,ch=r['assembly'],r['chr']
 if db in ('hg38','OZ077248.1'):continue
 a,b=int(r['first'])-1,int(r['last'])
 for track in ['all_mrna','all_est']:
  query=f'https://api.genome.ucsc.edu/getData/track?genome={db};track={track};chrom={ch};start={a};end={b}'
  data=get('t_'+db+'_'+ch+'_'+track,query)
  assert data.get('itemsReturned',0)==len(data[track])
  if not data[track]:
   out.append([db,ch,track,'none','.',0,0,0])
  for q in data[track]:
   blocks=list(zip(map(int,q['tStarts'].rstrip(',').split(',')),map(int,q['blockSizes'].rstrip(',').split(','))))
   overlap=sum(max(0,min(b,x+n)-max(a,x)) for x,n in blocks)
   if q['qName']=='BX950546':
    chick=next(x for x in getrefs(db) if x[1]=='XM_015277734.2')
    starts=list(map(int,chick[9].rstrip(',').split(',')))[1:]
    ends=list(map(int,chick[10].rstrip(',').split(',')))[1:]
    assert [x for x,n in blocks][-6:]==starts
    assert all(x+n==y for (x,n),y in zip(blocks[-6:-1],ends[:-1]))
    assert blocks[-1][0]+blocks[-1][1]<ends[-1]
   if overlap:
    retained[q['qName']]=(db,ch,a,q)
   out.append([db,ch,track,q['qName'],q['strand'],len(blocks),overlap,int(any(x<=a and x+n>=b for x,n in blocks))])
write('alignments','assembly chr track accession orientation blocks overlap_in_blocks spans_in_one_block',out)
ids=','.join(sorted(retained))
path=root/'all_rnas.gb'
if not path.exists():
 subprocess.run(['curl','-fsSL','--retry','2','--max-time','30',f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={ids}&rettype=gb&retmode=text','-o',path],check=True)
obs=[]
for gb in path.read_text().split('//\n'):
 if 'ORIGIN' not in gb:continue
 name=re.search(r'ACCESSION\s+(\w+)',gb)[1]
 ver=re.search(r'VERSION\s+([.\w]+)',gb)[1]
 seq=re.sub('[^a-zA-Z]','',gb.split('ORIGIN')[1]).upper()
 db,ch,k,q=retained[name]
 assert len(seq)==q['qSize']
 inter=next(t for t in intervals if t[0]==db and t[1]==ch and t[2]<=k<t[3])
 x=k-inter[2]
 a=dna(*inter)[x:x+129]
 oriented=rc(seq) if q['strand']=='-' else seq
 i=oriented.find(a)
 obs.append([ver,re.search(r'/clone="([^"]+)"',gb)[1],db,ch,q['strand'],len(seq),i+1 if i>=0 else '',int(i>=0 and i==oriented.find('ATG')),hashlib.sha256(seq.encode()).hexdigest()])
assert len(obs)==len(retained)==8
write('clones','accession clone assembly chr orientation length A_first_base_oriented first_ATG_is_A sequence_sha256',obs)
