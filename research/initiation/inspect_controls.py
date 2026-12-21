from helpers import *
idx,stats=indexes()
print(stats)
for code in samples():
    c=Counter();cnt=Counter();z=defaultdict(Counter);phase=defaultdict(Counter)
    for row in (root/(code+'.hits')).open():
        if row[0]!='C':continue
        s=row.split()[2]
        reason,loc=parse(s,idx)
        c[reason]+=1
        if not loc:continue
        g,p,n=loc
        cnt[n]+=1
        if -20<=p<=-5: z[n][p]+=1
        if 32<=p<171:phase[n][p%3]+=1
    print(code,c,cnt.most_common(10))
    for n in range(24,35):print(n,z[n].most_common(4),phase[n].most_common(), round(max(phase[n].values(),default=0)/max(sum(phase[n].values()),1),2))
