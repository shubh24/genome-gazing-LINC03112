import csv,glob,re,collections
from pathlib import Path
mapping={'SRP048825':'H1','SRP071232':'SA001','SRP071235':'SA001','SRP109126':'WIBR3','SRP328685':'H9','SRP524765':'H1'}
counts=collections.Counter()
with open('human_runs.csv','w') as out:
 w=csv.writer(out)
 w.writerow(['study','line_as_listed_by_Anthropic','run','biosample_not_donor','sample_title','sample_alias','archive','A_count','B_count','donor_id'])
 for f in sorted(glob.glob('SRP*.tsv')):
  study=Path(f).stem
  for row in csv.DictReader(open(f),delimiter='\t'):
   if not re.search('ribo|_rp_',row['sample_title'],re.I):continue
   counts[study]+=1
   w.writerow([study,mapping[study],row['run_accession'],row['sample_accession'],row['sample_title'],row['sample_alias'],'https://www.ebi.ac.uk/ena/browser/view/'+row['run_accession'],'','',''])
print(counts,sum(counts.values()))
