"""Read the 4H1W GROMACS simulation files. Create quality tables only in the current directory."""
from pathlib import Path
import argparse,csv,collections
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.spatial.distance import cdist
from mdtraj.formats import XTCTrajectoryFile
from Bio.SeqUtils import seq1

def pdb(p):
    return [l for l in p.read_text().splitlines() if l.startswith('ATOM')]
def coords(l):
    return np.array([float(l[i:i+8]) for i in (30,38,46)])/10
def unit(x):
    return x/np.linalg.norm(x)
def rms(v):
    return np.sqrt((v*v).sum(axis=1).mean())
def rotn(a,b):
    """Rotation that maps centred a to centred b. Use conventional column vectors."""
    return Rotation.align_vectors(b-b.mean(0),a-a.mean(0))[0]
def axis(x):
    return unit(x[-4:].mean(0)-x[:4].mean(0))
def phase(a,b):
    """Twist of the best rotation from a to b about a's helical axis, in degrees."""
    q=rotn(a,b).as_quat()
    return (np.degrees(2*np.arctan2(np.dot(q[:3],axis(a)),q[3]))+180)%360-180
def gro(file,n):
    v=file.read_text().splitlines()
    box=np.array(v[-1].split(),float)
    assert not np.any(box[3:])
    assert len(v)==int(v[1])+3
    return np.array([l[20:44].split() for l in v[2:2+n]],float),box[:3],v[2:2+n]
def xtc(file,n):
    with XTCTrajectoryFile(str(file),'r') as fp:
        pos,t,steps,b=fp.read()
    assert pos.shape==(n,nb,3) and np.isfinite(pos).all()
    assert np.allclose(t,np.linspace(0,100 if n==41 else 1000,n))
    assert np.allclose(steps,np.arange(n)*500)
    for xc,tc,bc in zip(pos,t,b):
        assert np.allclose(bc,np.diag(np.diag(bc)))
        yield float(tc),xc.astype(float),np.diag(bc).astype(float)
def bindref(ref):
    prot={(l[21],int(l[22:26])):coords(l) for l in pdb(ref) if l[12:16].strip()=='CA'}
    p1=np.array([prot['A',i] for i in ids])
    p2=np.array([prot['B',i] for i in range(7,28)])
    return p1,p2
def topology(path,pump=True):
    rows=collections.defaultdict(list)
    section=None
    for line in path.read_text().splitlines():
        l=line.split(';')[0].strip()
        if l.startswith('['):section=l[1:-1].strip()
        elif l and l[0].isdigit():rows[section].append(l.split())
    bb=[r[0] for r in rows['atoms'] if r[4]=='BB']
    restrained=[r[0] for r in rows['position_restraints']]
    assert restrained==(bb if pump else [])
    return len(bb),sum(float(r[6]) for r in rows['atoms'])
def composition(d):
    counts=collections.Counter()
    for line in (d/'sys.top').read_text().split('[ molecules ]')[-1].splitlines():
        if not line.strip():continue
        k,v=line.split()
        counts[k]+=int(v)
    for k in ['Pep_0']+['Pump_'+str(i) for i in range(6)]:assert counts[k]==1
    assert topology(d/'Pep_0.itp',False)==(21,0)
    assert pump_charge+counts['NA']-counts['CL']==0
    return {k:counts[k] for k in ['POPC','W','NA','CL']}
def wcsv(name,rows):
    assert len(rows)
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k:f'{v:.6f}' if isinstance(v,(np.floating,float)) else v for k,v in row.items()})
def contacts(p,q):
    return int((np.linalg.norm(p[ii]-q[jj+1],axis=1)<=0.8).sum())
def checkframe(stage,t,x,box):
    delta=x-x0
    delta-=box*np.rint(delta/box)
    aligned=x0+delta
    pump,pep=aligned[ia],aligned[ib]
    # Align the pump to its experimental coordinates. All motion then uses that frame.
    r=rotn(pump,A)
    pc,lc=[r.apply(y-pump.mean(0))+A.mean(0) for y in (pump,pep)]
    gaps=x[ia[ii]]-x[ib[jj+1]]
    gaps-=box*np.rint(gaps/box)
    assert np.max(np.abs(np.linalg.norm(gaps,axis=1)-np.linalg.norm(pc[ii]-lc[jj+1],axis=1)))<1.e-4
    count=contacts(pc,lc)
    return dict(run=run,stage=stage,ps=t,matched=count,recall=count/len(ii),
            receptor_rms_nm=rms(pc-A),centre_offset_nm=np.linalg.norm(lc.mean(0)-B.mean(0)),
            peptide_rms_nm=rms(lc-B),twist_deg=phase(B,lc),
            tilt_deg=np.degrees(np.arccos(np.clip(np.dot(axis(B),axis(lc)),-1,1))),
            drift_nm=np.linalg.norm(lc.mean(0)-start.mean(0)))
def summary(v):
    a=np.mean([np.exp(1j*np.radians(r['twist_deg'])) for r in v])
    return dict(last_recall=np.mean([r['recall'] for r in v]),last_offset_nm=np.mean([r['centre_offset_nm'] for r in v]),
                last_twist_deg=np.degrees(np.angle(a)),last_twist_consistency=abs(a),last_abs_twist_deg=np.mean([abs(r['twist_deg']) for r in v]),
                last_tilt_deg=np.mean([r['tilt_deg'] for r in v]),last_drift_nm=np.mean([r['drift_nm'] for r in v]))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('directory',type=Path)
    parser.add_argument('--boxes',action='store_true')
    opts=parser.parse_args()
    root=opts.directory
    segments=[(52,79),(86,116),(251,320),(746,816),(830,859),(893,991)]
    ids=[i for l,h in segments for i in range(l,h+1)]
    topologies=[topology(root/'pump2'/('Pump_'+str(i)+'.itp')) for i in range(6)]
    assert [n for n,q in topologies]==[h-l+1 for l,h in segments]
    pump_charge=sum(q for n,q in topologies)
    for part in ['min','eq','md']:
        assert 'define=-DPOSRES' in (root/(part+'.mdp')).read_text()
    P=pdb(root/'pump2/pumpCG.pdb')
    ia=np.array([i for i,l in enumerate(P) if l[12:16].strip()=='BB'])
    assert len(ia)==len(ids)
    checks=[l for l in pdb(root/'4h1w.pdb') if l[12:16].strip()=='CA']
    prot={(l[21],int(l[22:26])):l[17:20] for l in checks}
    assert [P[i][17:20] for i in ia]==[prot['A',i] for i in ids]
    true_seq=''.join(seq1(prot['B',i]) for i in range(7,28))
    assert true_seq=='ELCLNFTVVLITVILIWLLVR'
    A,B=bindref(root/'4h1w.pdb')
    ii,jj=np.where(cdist(A,B[1:-1])<=.8)
    pairs={(ids[i],j+8) for i,j in zip(ii,jj)}
    ca={int(l[22:26]):coords(l) for l in checks if l[21]=='A'}
    allpairs={(i,j) for (ch,i),a in prot.items() if ch=='A' for j in range(8,27)
              if np.linalg.norm(ca[i]-B[j-7])<=.8}
    assert pairs==allpairs
    print('Reference',len(ii),'pairs',len(set(ii)),'pump positions')
    placements=[]
    rows=[]
    frames=[]
    for tp in ['sln','scr']:
        for ang in [0,90,180,270]:
            run=tp+str(ang)
            d=root/run
            lig=pdb(d/'pepCG.pdb')
            nb=len(P)+len(lig)
            ib=np.array([len(P)+i for i,l in enumerate(lig) if l[12:16].strip()=='BB'])
            assert len(ib)==21
            x0,b0,labels=gro(d/'box.gro',nb)
            assert all(labels[i][10:15].strip()=='BB' for i in np.r_[ia,ib])
            assert [labels[i][5:10].strip() for i in ia]==[prot['A',i] for i in ids]
            seq=''.join(seq1(labels[i][5:10].strip()) for i in ib)
            assert collections.Counter(seq)==collections.Counter(true_seq)
            assert (seq==true_seq)==(tp=='sln')
            if ang==0:ref_seq=seq
            assert seq==ref_seq
            pump,pep=x0[ia],x0[ib]
            start=rotn(pump,A).apply(pep-pump.mean(0))+A.mean(0)
            if run=='sln0':zero=start
            baseline=checkframe('box',0,x0,b0)
            placement=dict(run=run,sequence=seq,offset_nm=baseline['centre_offset_nm'],angle_degrees=baseline['twist_deg'],
                           error_degrees=(baseline['twist_deg']-ang+180)%360-180,
                           centre_difference_from_sln0_nm=np.linalg.norm(start.mean(0)-zero.mean(0)),
                           min_separation_nm=cdist(x0[:len(P)],x0[len(P):]).min(),initial_pairs=baseline['matched'],receptor_rms_nm=baseline['receptor_rms_nm'])
            # Diagnostic only. Move the starting helix to the crystal centre without relaxing it.
            # This rigid placement ignores clashes and cannot estimate binding.
            receptor=rotn(pump,A).apply(pump-pump.mean(0))+A.mean(0)
            placement['recentered_pairs']=contacts(receptor,start-start.mean(0)+B.mean(0))
            assert abs(placement['error_degrees'])<.2
            assert placement['centre_difference_from_sln0_nm']<.001
            assert placement['min_separation_nm']>.44
            assert placement['initial_pairs']==0
            assert seq[0]==true_seq[0] and seq[-1]==true_seq[-1]
            placement.update(composition(d))
            all_beads=np.array([l[20:44].split() for l in (d/'box.gro').read_text().splitlines()[2:-1]],float)
            env=all_beads[len(P):nb,None,:]-all_beads[None,nb:,:]
            env-=b0*np.rint(env/b0)
            placement['closest_environment_nm']=np.linalg.norm(env,axis=2).min()
            placements.append(placement)
            print(run,seq,*[round(float(v),4) for v in list(placement.values())[2:]])
            if opts.boxes: continue
            frames.append(baseline)
            mx,mb,_=gro(d/'min.gro',nb)
            frames.append(checkframe('min',0,mx,mb))
            eq=[checkframe('eq',t,x,b) for t,x,b in xtc(d/'eq.xtc',41)]
            md=[checkframe('md',t,x,b) for t,x,b in xtc(d/'md.xtc',101)]
            frames.extend(eq+md)
            assert eq[-1]['matched']==md[0]['matched']
            minlog=(d/'minim.out').read_text()
            assert 'converged to Fmax' in minlog
            for stage in ['eq','md']:
                log=(d/(stage+'.log')).read_text()
                assert 'Finished mdrun' in log and 'LINCS WARNING' not in log
            temp=float(log.split('A V E R A G E S')[-1].split('Constr. rmsd')[1].splitlines()[1].split()[2])
            assert 300<=temp<=320
            rows.append(dict(run=run,min_warnings=minlog.count('LINCS WARNING'),mean_K=temp,
                after_preparation_recall=md[0]['recall'],after_preparation_twist_deg=md[0]['twist_deg'],
                **summary(md[50:]),max_pump_rms_nm=max(r['receptor_rms_nm'] for r in md)))
    wcsv('placements',placements)
    if not opts.boxes:
        assert len(frames)==8*(2+41+101)
        wcsv('quality_frames',frames)
        wcsv('quality_runs',rows)
        for s,t in zip(rows[:4],rows[4:]):
            a=s['last_recall']
            b=t['last_recall']
            print(s['run'],round(a,5),round(b,5),round(a-b,5),a>=.5 and a-b>=.10)
