"""Find strong candidate positions independently of both possible start codons."""
import sys
sys.path.append('../../rna-pairs')
from fields import sub,rc
tar=rc(sub(2584026,2584154))
def scan(s):
    found=set()
    for start in [12,36,60,84,106]:
        for strand in '-+':
            motif=tar[start:start+14];m=motif if strand=='+' else rc(motif)
            orig=0
            while True:
                pos=s.find(m,orig)
                if pos<0:break
                orig=pos+1
                i=pos-(start if strand=='+' else 129-start-14)
                if (strand,i) in found or i<1100 or len(s)-i<1100:continue
                found.add((strand,i))
                seq=s[i-800:i+929]
                r=seq if strand=='+' else rc(seq)
                errors=sum(a!=b for a,b in zip(tar[7:],r[807:929]))
                if errors<=18:yield strand,i,r,errors
