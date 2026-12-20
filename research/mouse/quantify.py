from splice import *
meta={x['run_accession']:x for x in csv.DictReader(open('../../development/mouse.tsv'),delimiter='\t')}
with open('mouse_summary.csv','w') as o,open('mouse_joins.csv','w') as jo:
 w=csv.writer(o);w.writerow('run sample pairs A30 late30 A_over_late A_join downstream_join both_A_and_A_join alt_to_same_site'.split())
 jw=csv.writer(jo);jw.writerow('run first_exon_end second_exon_start raw distinct both_A30'.split())
 for f in sorted(Path('.').glob('*.pairs')):
  joins=defaultdict(list);a=set();late=set();b=set();c=set();alt=set()
  for line in f.open():
   r,flag,s=line.split();h=len(s)//2;x,y=rc(s[:h]),s[h:]
   for t in [x,y]:
    for j in range(h-29):
     if t[j:j+30] in g[3000:3129]:a.add(r)
     if t[j:j+30] in g[4100:4229]:late.add(r)
   for k in set(split(x))|set(split(y)):
    joins[k].append((r,s))
    if k in [(172,776),(172,772)]:b.add(r)
    if k==(895,1078):c.add(r)
    if k[0]!=172 and k[1] in [772,776]:alt.add(r)
  for (l,u),rows in sorted(joins.items()):
   jw.writerow([f.stem,l+492540,u+492541,len(rows),len({s for r,s in rows}),sum(r in a for r,s in rows)])
  m=meta[f.stem]
  row=[f.stem,m['sample_title'],m['read_count'],len(a),len(late),round(len(a)/len(late),3) if late else '',len(b),len(c),len(a&b),len(alt)]
  w.writerow(row);print(*row)
