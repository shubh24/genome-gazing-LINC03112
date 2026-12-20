from pathlib import Path
s = Path('window.txt').read_text().strip()
assert set(s) <= set('ACGT')
for strand in (s,s.translate(str.maketrans('ACGT','TGCA'))[::-1]):
    for j in range(len(s)-20):
        word = strand[j:j+21]
        if len(set(word)) >= 3:
            print(1,word)
