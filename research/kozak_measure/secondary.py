"""Check if the later FACS-seq study has independent values for AUG."""
from pathlib import Path
from zipfile import ZipFile
from collections import Counter
from scores import write
import sys,hashlib

p=Path(sys.argv[1])/'gkx1114_supp.zip'
assert hashlib.sha256(p.read_bytes()).hexdigest()=='9c07a09082722c802d1d3b80fbdce6b0c6e41cded0a0e44d59b7543e8bdc06b5'
with ZipFile(p) as z:
    table=z.read('nar-01911-h-2017-File009.txt').decode().splitlines()[1:]
seqs=[line.split('\t')[0] for line in table]
assert all(len(s)==8 and set(s)<=set('ACGU') for s in seqs)
counts=Counter(s[4:7] for s in seqs)
assert len(seqs)==len(set(seqs))==9216
assert len(counts)==9 and counts['AUG']==0 and set(counts.values())=={1024}
write('second_study','total_contexts start_types AUG_contexts',[[len(seqs),len(counts),counts['AUG']]])
