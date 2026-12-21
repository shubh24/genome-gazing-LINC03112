"""Verify the saved contact and pose tables. No trajectory software is needed."""
import csv
from pathlib import Path
from statistics import mean

def rows(name):
    with Path(name+'.csv').open() as f:
        return list(csv.DictReader(f))

def by(name, key):
    table = rows(name)
    out = {r[key]: r for r in table}
    assert len(out) == len(table)
    return out

assert __debug__
ref = rows('native_pairs')
assert len(ref) == len({(r['pump'], r['peptide']) for r in ref}) == 28
assert len({r['pump'] for r in ref}) == 18 and len({r['peptide'] for r in ref}) == 11
assert all(8 <= int(r['peptide']) <= 26 and float(r['ca_distance_nm']) <= .8 for r in ref)
angles = ['0', '90', '180', '270']
summaries = by('pair_summary', 'run')
assert set(summaries) == {s+a for s in ['sln', 'scr'] for a in angles}
placement = by('pair_placement', 'case')
assert int(placement['oriented_reference']['recovered_pairs']) == 28
assert len(placement) == 17
occupancy, frames = rows('pair_occupancy'), rows('pair_frames')
assert len(occupancy) == 8*28 and len(frames) == 8*144
for name, summary in summaries.items():
    assert placement[name+'_start']['recovered_pairs'] == '0'
    a = int(name[3:])
    assert abs(float(placement[name+'_start']['turn_error_degrees'])-min(a, 360-a)) < 1
    seq = summary['sequence']
    assert seq == summaries[name[:3]+'0']['sequence']
    assert sorted(seq) == sorted('ELCLNFTVVLITVILIWLLVR')
    assert (seq == 'ELCLNFTVVLITVILIWLLVR') == name.startswith('sln')
    traj = [r for r in frames if r['run'] == name]
    assert [r['stage'] for r in traj] == ['box', 'min'] + ['eq']*41 + ['md']*101
    assert [float(r['ps']) for r in traj[2:43]] == [2.5*i for i in range(41)]
    assert [float(r['ps']) for r in traj[43:]] == [10*i for i in range(101)]
    assert all(0 <= int(r['recovered_pairs']) <= 28 for r in traj)
    late = traj[-51:]
    assert float(late[0]['ps']) == 500 and float(late[-1]['ps']) == 1000
    pairs = [r for r in occupancy if r['run'] == name]
    assert [(r['pump'],r['peptide_position']) for r in pairs] == [(r['pump'],r['peptide']) for r in ref]
    assert all(seq[int(r['peptide_position'])-7] == r['test_aa'] and 0 <= int(r['frames_hit']) <= int(r['frames']) == 51 for r in pairs)
    n = sum(int(r['recovered_pairs']) for r in late)
    assert sum(int(r['frames_hit']) for r in pairs) == n == int(summary['recovered'])
    assert int(summary['opportunities']) == 1428
    assert abs(float(summary['fraction'])-n/1428) < 1e-8
    for col in ['site_rmsd_nm','peptide_rmsd_nm','center_offset_nm','axis_error_degrees','turn_error_degrees']:
        assert abs(mean(float(r[col]) for r in late)-float(summary[col])) < 1.1e-6
gate = by('pair_gate', 'angle')
assert set(gate) == set(angles)
passed = []
for a in angles:
    s, c = (int(summaries[p+a]['recovered']) for p in ['sln','scr'])
    for k, v in zip(['sarcolipin','shuffle','difference'], [s,c,s-c]):
        assert abs(float(gate[a][k])-v/1428) < 1e-8
    ok = 2*s >= 1428 and 10*(s-c) >= 1428
    assert str(int(ok)) == gate[a]['pass']
    if ok:
        passed.append(a)
print('Angles meeting both criteria:', passed)
print('Overall:', 'pass' if len(passed)>=3 and len(set(passed)-{'0'})>=2 else 'fail')
lipids = rows('lipids')
assert len(lipids) == 32
for name in summaries:
    records = [r for r in lipids if r['run']==name]
    assert [r['stage'] for r in records]==['box','min','eq','md']
    for r in records:
        a,b,c = (int(r['positions_'+k]) for k in ('03','04','05'))
        assert 0<=a<=b<=c<=19
        positions = set(map(int,r['B_residues_04'].split()))
        assert len(positions)==b and positions<=set(range(8,27))
print('Lipid check passed')
