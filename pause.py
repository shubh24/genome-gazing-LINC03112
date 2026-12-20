import pyBigWig,glob,csv,math
with open('pause.csv','w') as out:
 w=csv.writer(out)
 w.writerow(['GWIPS_hg38_table','chrom','codon','start_1based','end_1based','signal_sum','bases_with_values'])
 for name in sorted(glob.glob('/tmp/linc-*.bw')):
  with pyBigWig.open(name) as bw:
   for chrom in ['chrX','chrY']:
    if chrom not in bw.chroms():continue
    v=bw.values(chrom,2584025,2584154)[::-1]
    assert len(v)==129
    x=[]
    for i in range(43):
     a=[t for t in v[3*i:3*i+3] if math.isfinite(t)]
     w.writerow([name[10:-3],chrom,i+1,2584152-i*3,2584154-i*3,sum(a) if a else '',len(a)])
     if sum(a):x.append((i+1,round(sum(a),3)))
    print(name,chrom,bw.chroms(chrom),x[:20], 'near', [t for t in x if 33<=t[0]<=37])
for name in sorted(glob.glob('/tmp/linc-*.bw')):
 with pyBigWig.open(name) as bw:
  for chrom,s,e in [('chrX',2500000,2600000),('chrX',0,2781479),('chrX',3000000,5781479),('chr7',5527000,5531000)]:
   print(name[10:17],chrom,s,e,len(bw.intervals(chrom,s,e) or []))
