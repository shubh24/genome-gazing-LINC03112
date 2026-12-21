"""Review the raw run files. This check does not score the known contacts."""
from pathlib import Path
import numpy as np
import csv,hashlib
from mdtraj.formats import XTCTrajectoryFile
def verify(d):
    m=(d/'minim.out').read_text()
    assert 'converged to Fmax < 200' in m
    w=m.count('LINCS WARNING')
    counts=[]
    for kind,n,dt in [('eq',41,2.5),('md',101,10.)]:
        log=(d/(kind+'.log')).read_text()
        assert 'Finished mdrun' in log and 'LINCS WARNING' not in log
        with XTCTrajectoryFile(str(d/(kind+'.xtc')),'r') as tr:
            x,t,steps,b=tr.read()
        assert x.shape==(n,815,3) and np.isfinite(x).all()
        assert np.array_equal(steps,np.arange(n)*500)
        assert np.allclose(t,np.arange(n)*dt) and np.isfinite(b).all()
        counts.append(len(x))
    section=log.split('A V E R A G E S')[-1].split('Constr. rmsd')[1].splitlines()[1]
    temperature,pressure=map(float,section.split()[2:4])
    return [d.name,w,*counts,temperature,pressure]
if __name__=='__main__':
    dirs=[Path(p['run']) for p in csv.DictReader(open('placement.csv'))]
    assert len(dirs)==8
    rows=[verify(d) for d in dirs]
    with open('run_checks.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['run','minimization_warnings','eq_frames','md_frames','mean_md_temperature_K','mean_md_pressure_bar'])
        w.writerows(rows)
    selected=['4h1w.pdb','opm4h1w.pdb','METHODS.md','build.out','build.py','placement.csv','prep.log','prep.py','pump.pdb','python-packages.txt','runall.log','runall.py','runner.sh','setup_inputs.py','sources.csv','ss','tools.sh','verify_runs.py','run_checks.csv','md.mdp','eq.mdp','min.mdp']
    files=[Path(s) for s in selected]+list(Path('.').glob('martini*.itp'))
    for d in dirs+[Path('pump2')]:
        files.extend(p for p in d.iterdir() if p.is_file() and not p.name.startswith('.'))
    with open('SHA256SUMS','w') as out:
        for p in sorted(files):
            print(hashlib.sha256(p.read_bytes()).hexdigest(),p,sep='  ',file=out)
    print(len(files),'files',sum(p.stat().st_size for p in files),'bytes')
