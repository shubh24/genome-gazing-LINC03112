import collections,csv
matches=list(csv.DictReader(open('matches.csv')))
for r in csv.DictReader(open('runs.csv')):
 a=[m for m in matches if m['run']==r['run']]
 assert len(a)==int(r['matches'])
 assert len(set(m['identical_read_group'] for m in a))==int(r['distinct_reads'])
 assert sum(int(m['reference_start_zero_based'])<=102 and int(m['reference_start_zero_based'])+int(m['exact_length'])>=105 for m in a)==int(r['positions_covering_35'])
for r in csv.DictReader(open('sensitivity.csv')):
 a=[m for m in matches if m['run']==r['run']]
 if r['filter']=='distinct': a=list({m['identical_read_group']:m for m in a}.values())
 c=collections.Counter((int(m['reference_start_zero_based'])-int(m['read_start_zero_based'])+int(r['raw_offset']))//3+1 for m in a)
 assert c[35]==int(r['codon35']) and sum(c[i] for i in range(27,42))==int(r['codons27_41'])
print('Checked all counts')
