"""Compare the proposed adapter rule with a correction for repeated full reads."""
from collections import Counter
from reference import save

def infer(sample):
    words=[]
    for name,reads in [('all',sample),('distinct',sorted(set(sample)))]:
        counts=Counter(s[i:i+12] for s in reads for i in range(27,33) if len(s)>=i+12)
        for rank,(word,n) in enumerate(counts.most_common(6),1):
            before={s[:i] for s in reads for i in range(27,33) if s[i:i+12]==word}
            words.append([name,len(reads),rank,word,n,len(before)])
    save('adapter_modes','sample records rank word matches distinct_prefixes',words)
    assert words[0][3]=='CGGGACCGGGGC' and words[6][3]=='CTGTAGGCACCA'
