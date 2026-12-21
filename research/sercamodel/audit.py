from prep import *
from mdtraj.formats import XTCTrajectoryFile
from build import seq,atomlines
from scipy.spatial.distance import cdist
import csv
aa=atomlines('pump2/pumpCG.pdb')
mapping=dict(zip('ABCDEF',ranges))
pr=np.array([mapping[l[21]][0]+int(l[22:26])-1 for l in aa])
site=np.isin(pr,ids)
assert len(aa)==837 and len(set(pr))==358 and len(set(pr[site]))==18
cols=['run','ps','min_dist_nm','min_site_dist_nm','site_n_05','site_n_06','site_n_07','site_n_08','any_n_06','site_ids_06']
runs=['pt0','pt180','scr0','scr180','li0','li180','lscr0','lscr180']
def analyze(d):
 path=Path(d)
 typ=d.rstrip('018')
 p=atomlines(d+'/pepCG.pdb')
 assert sum(l[12:16].strip()=='BB' for l in p)==21
 m=(path/'minim.out').read_text()
 assert 'converged to Fmax' in m
 assert 'Finished mdrun' in (path/'eq.log').read_text() and 'Finished mdrun' in (path/'md.log').read_text()
 assert all('LINCS WARNING' not in (path/f).read_text() for f in ['eq.log','md.log'])
 with XTCTrajectoryFile(d+'/md.xtc','r') as tr:x,t,steps,box=tr.read()
 assert x.shape==(101,837+len(p),3) and np.isfinite(x).all() and np.array_equal(steps,np.arange(101)*500)
 data=[]
 for pos,time,b in zip(x,t,box):
  delta=pos[:len(aa),None,:]-pos[None,len(aa):,:]
  size=b.diagonal(); delta-=size*np.rint(delta/size)
  r=np.linalg.norm(delta,axis=-1).min(1)
  assert np.allclose(cdist(pos[:len(aa)],pos[len(aa):]).min(1)<.8,r<.8)
  hits=sorted(set(pr[(r<.60)&site]))
  data.append([d,time,r.min(),r[site].min(),*[len(set(pr[(r<q)&site])) for q in [.5,.6,.7,.8]],len(set(pr[r<.6])),' '.join(map(str,hits))])
 v=np.array([r[3:9] for r in data],float)
 hdr=(path/'md.log').read_text().split('A V E R A G E S')[-1].split('Constr. rmsd')[1].splitlines()[1]
 temp=float(hdr.split()[2])
 out=[d,seq[typ],len(x),m.count('LINCS WARNING'),temp,*v.mean(0),v[50:,2].mean(),(v[:,0]<.60).mean()]
 return data,out
with open('contacts.csv','w') as f,open('summary.csv','w') as g:
 w=csv.writer(f);w.writerow(cols)
 z=csv.writer(g);z.writerow(['run','helix','frames','min_LINCS_warnings','mean_K','mean_min_site_dist_nm','mean_site_n_05','mean_site_n_06','mean_site_n_07','mean_site_n_08','mean_any_n_06','last_half_site_n_06','site_fraction_06'])
 for d in runs:
  data,out=analyze(d)
  w.writerows(data);z.writerow(out);print(d,out[3],out[4],np.round(out[5:],3))
