import csv, collections
controls={(r['sample'],r['adapter_index']):[int(r['control'+str(i)]) for i in range(3)] for r in csv.DictReader(open('controls.csv'))}
groups=collections.defaultdict(list)
for row in csv.DictReader(open('targets.csv')):groups[row['sample']].append(row)
for threshold in [0.5,0.55,0.60,0.65,0.7]:
 for name,items in groups.items():
  frames=collections.Counter()
  for r in items:
   control=controls.get((name,r['adapter_index']),[0]*3)
   if sum(control)<100 or max(control)<threshold*sum(control):continue
   frame=(int(r['target_phase'])-control.index(max(control)))%3
   frames[['A','other','B'][frame]]+=1
  print(threshold,name,frames['A'],frames['B'],frames['other'])
