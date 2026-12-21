"""Re-bin prior per-sample, calibrated P-site estimates beyond the A stop."""
from rna import table, write
from collections import defaultdict,Counter

def calculate():
    runs={r['run']:r['arm'] for r in table('../initiation/files')}
    offsets={(r['run'],int(r['length'])):r['phase_offset'] for r in table('../initiation/calibration')}
    fixed={r['run']:int(r['phase_offset']) if int(r['phase_pass']) else None for r in table('../initiation/audit/offsets') if r['length']=='24' and r['count']=='reads'}
    root=table('../initiation/positions')
    beginning=table('../initiation/audit/beginnings')
    detail=[];counts=[]
    for method,lo,hi,source in [('main',27,30,root),('wide',24,35,root),('first24',24,24,beginning)]:
        for run,arm in runs.items():
            points=[];skipped=0
            for r in source:
                length=int(r['length'])
                if r['run']!=run or not lo<=length<=hi:continue
                left,n=int(r['left']),int(r['reads'])
                if source is root:
                    offset=offsets[run,length]
                    if offset:assert left+int(offset)==int(r['phase_corrected_site'])
                    else:assert not r['phase_corrected_site']
                else:offset=fixed[run]
                if not offset:
                    if left>=110:skipped+=n
                    continue
                q=left+int(offset)
                points.append((q,left,n))
                if q>=117:detail.append([method,arm,run,left,length,n,offset,q,q%3])
            for shift in [-3,0,3]:
                early=Counter()
                late=Counter()
                sites=set();stop=0
                for pos,left,n in points:
                    q=pos+shift
                    if q==126:stop+=n
                    if 129<=q<180:
                        early[q%3]+=n
                        if q%3==0:sites.add(q)
                    elif 180<=q<309:late[q%3]+=n
                counts.append([method,arm,run,shift,int(source is root or bool(fixed[run])),skipped,stop,early[0],early[1],early[2],len(sites),' '.join(map(str,sorted(sites))),late[0],late[1],late[2]])
    return detail,counts
if __name__=='__main__':
    detail,counts=calculate()
    write('sites','method arm run left length reads offset site frame',detail)
    write('frames','method arm run shift calibrated excluded_left110 at_stop early_A early_1 early_2 early_distinct_A early_sites late_A late_1 late_2',counts)
