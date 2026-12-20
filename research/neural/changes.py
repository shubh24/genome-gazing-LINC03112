import csv,statistics as st,math
D={(r['study'],r['unit'],r['stage']):r for r in csv.DictReader(open('coverage_units.csv'))}
with open('changes.csv','w') as f:
 w=csv.writer(f);w.writerow(['study','group','stage1','stage2','recipe_fold','shared_fold','relative_fold','relative_fold_600'])
 for s,t in [('SRP056822','iPSC'),('SRP056822','NPC'),('SRP124299','NPC')]:
  v=[]
  for (p,d,u),x in D.items():
   if p!=s or u!=t:continue
   n=D[s,d,'Neuron'];c=[float(n[key])/float(x[key]) for key in ['recipe','shared','ratio','ratio_600']]
   assert math.isclose(c[0]/c[1],c[2],rel_tol=.001)
   w.writerow([s,d,t,'Neuron',*[round(z,4) for z in c]])
   v.append(c)
  assert len(v)==(12 if s=='SRP056822' else 18)
  w.writerow([s,'median',t,'Neuron',*[round(st.median(a),4) for a in zip(*v)]])
