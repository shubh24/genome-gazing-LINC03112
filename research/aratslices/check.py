"""Offline checks. Use the saved records here and the E119 results."""
from timing import ROOT,PREV,read

def table(name):
    return read(ROOT/(name+'.csv'))

def check():
    source=table('sources')
    assert len(source)==4
    assert all(x['method']=='8' for x in source)
    assert sum(int(x['compressed_bytes']) for x in source if x['sha256'])==132407191
    assert next(x['sha256'] for x in source if x['member']=='analysis.tdf')=='a96ca81729aaec426d7eec3975384e70a8d45b4d965215e28b0a0af3d9f62e2a'
    for x in source:
        if x['file'].startswith('MQ'):
            assert x['sha256']==next(y['sha256'] for y in read(PREV/'sources.csv') if y['file']==x['file']+'_accumulatedMsmsScans.txt')
    prior={(x['source'],x['run'],x['index']):x for x in read(PREV/'slice_masses.csv')}
    rows=table('times')
    assert len(rows)==len(prior)==317
    for x in rows:
        y=prior[x['set'],x['run'],x['scan']]
        assert (x['form'],x['z'],x['assigned'])==(y['form'],y['z'],y['suggestion'])
        assert abs(float(x['mass_Da'])-float(y['mass_Da']))<1e-6
    assert sum(not x['assigned'] for x in rows)==158
    assert sum(not x['assigned'] and x['precursor_count']=='1' for x in rows)==100
    nearest=table('nearest')
    for x in table('counts'):
        if x['set']!='all':continue
        comp=[r for r in nearest if (r['comparison'],r['ppm'])==(x['comparison'],x['ppm'])]
        ok=[r for r in comp if r['delta_s']]
        near=[r for r in ok if float(r['delta_s'])<=int(x['seconds'])]
        assert (len(comp),len(ok),len(near))==(int(x['scans']),int(x['eligible']),int(x['close']))
    extended=table('extended')
    for ppm,n,c in [(5,122,0),(10,133,1)]:
        allowed=[x for x in extended if float(x['delta_ppm'])<=ppm]
        assert len({(x['set'],x['run'],x['unassigned_scan']) for x in allowed})==n
        assert sum(float(x['delta_s'])<=5 for x in allowed)==c
    ct={x['sequences']:(int(x['pairs']),int(x['within5s'])) for x in table('controls') if x['set']=='all' and x['ppm']=='5'}
    assert ct=={'same':(11194,3638),'different':(59778,212)}
    idx=table('index')
    assert len(idx)==26 and len({x['scan'] for x in idx})==10
    assert len([x for x in idx if not x['known']])==7
    for x in idx:
        assert sum(int(x[k]) for k in ['prior_survey','prior_ms2','rank'])==int(x['index'])
        assert x['z']==x['combined_z'] and abs(float(x['delta_ppm']))<=10
    spectra=table('spectra')
    assert {x['index'] for x in idx}=={x['index'] for x in spectra}
    req={x['index'] for x in table('requests')}
    assert req=={x['index'] for x in spectra if x['status']!='no_test'}
    verified={x['index'] for x in spectra if x['status']=='verified'}
    assert verified=={'24264','24312','42052'}
    assert all(float(r['delta_mz'])==float(r['delta_s'])==0 for r in spectra if r['status']=='verified')
    scores=table('scores')
    assert len(scores)==10 and not any(int(s['pass']) for s in scores)
    assert all(int(s['cuts'])==0 for s in scores if s['kind']=='A')
    assert sorted(int(s['cuts']) for s in scores if s['kind']=='control' and s['top']=='100')==[6,7]
    print('E123 records agree.')
if __name__=='__main__':check()
