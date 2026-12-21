"""Plot the specified rat substitutions and the three comparisons in E122."""
import csv
from pathlib import Path
import sys
from xml.sax.saxutils import escape

HERE = Path(__file__).resolve().parent


def rows(name):
    with (HERE / (name + '.csv')).open() as f:
        return list(csv.DictReader(f))


def data():
    human = next(r['prediction'][:-1] for r in rows('../animalstarts/sequences')
                 if r['assembly'] == 'hg38')
    rat = rows('../aratintact/reference')[0]['protein']
    assert len(rat) == len(human) == 42
    changes = [i for i, (a, b) in enumerate(zip(human, rat), 1) if a != b]
    assert changes == [3, 5, 12, 18, 36, 42]
    calls = {int(r['codon']): r for r in rows('codons')}
    for i in changes:
        r = calls[i]
        assert r['rat_aa'] == rat[i-1] and r['human_aa'] == human[i-1]
        assert int(r['rat_types']) == int(r['full_read_types']) >= 5
    pieces = {r['piece']: r['sequence'] for r in rows('../aratpieces/masses')}
    assert [pieces[k] for k in ['start','middle','end']] == [rat[:10],rat[10:34],rat[34:]]
    windows = {(r['offsets'], r['subset']): r for r in rows('windows')
               if r['method'] == 'legacy' and r['counts'] == 'distinct'
               and (r['first'],r['last']) == ('2','34')}
    comparison = []
    for key in [('E008','prefix'), ('E008','full'), ('refit','full')]:
        r = windows[key]
        counts = tuple(int(r[k]) for k in ['frame_A','frame1','frame2'])
        assert sum(counts) == int(r['n'])
        comparison.append(counts)
    assert comparison == [(11,4,7),(18,6,12),(7,2,11)]
    return human, rat, changes, comparison


def plot():
    human, rat, changes, comparison = data()
    ink = '#15314A'
    sub = '#475F74'
    green = '#006D64'
    orange = '#A8440C'
    out = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1160 680" width="1160" height="680" role="img" aria-labelledby="title desc">',
           '<title id="title">Rat A and the ribosome measurements in rat hippocampus</title>',
           '<desc id="desc">Rat A differs at positions 3, 5, 12, 18, 36 and 42. In the first part of the file 11 of 22 different reads fit A. In the full file 18 of 36 fit A. The second calibration kept 20 reads. Seven of those fit A.</desc>']

    def box(x,y,w,h,color,r=0):
        out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{color}"/>')

    def text(x,y,label,size=19,color=ink,bold=False,anchor='start'):
        out.append(f'<text x="{x}" y="{y}" font-family="Arial, Helvetica, sans-serif" font-size="{size}" font-weight="{700 if bold else 400}" text-anchor="{anchor}" fill="{color}">{escape(str(label))}</text>')

    box(0,0,1160,680,'#F3F6F9')
    text(34,44,'What does the rat RNA tell us about A?',33,ink,True)
    text(34,77,'Hippocampus  /  One sample  /  Three checks of the same file  /  SRR9596299',20,sub)
    box(26,98,1108,217,'white',14)
    text(50,133,'The predicted chains differ at six positions',24,ink,True)
    text(50,162,'Each letter represents one amino acid. The numbers mark differences that the rat RNA supports.',19,sub)
    for lo,hi in [(1,10),(11,34),(35,42)]:
        x = 146 + 23 * (lo-1)
        right = 146 + 23 * hi
        box(x+1,271,right-x-4,30,'#DCE7EF',5)
        text((x+right)//2,292,f'Piece {lo}–{hi}',17,ink,True,'middle')
    for i,(h,r) in enumerate(zip(human,rat),1):
        x = 157 + 23 * (i-1)
        diff = i in changes
        if diff:
            box(x-11,199,22,65,'#FFE8D5',4)
            text(x,193,i,17,orange,True,'middle')
        for y,letter in [(224,h),(254,r)]:
            text(x,y,letter,21,orange if diff else ink,diff,'middle')
    text(50,224,'Human',19,ink,True)
    text(50,254,'Rat',19,ink,True)
    box(26,330,1108,286,'white',14)
    text(50,367,'Which grouping of three RNA letters fits the ribosome positions?',24,ink,True)
    text(50,397,'Each bar counts different read sequences for codons 2–34. The last check uses only two fragment lengths.',19,sub)
    colors = [green, '#396399', '#695587']
    for x,c,label in zip([366,590,817],colors,['Recipe A','Shift by 1 letter','Shift by 2 letters']):
        box(x,418,17,17,c,3)
        text(x+25,433,label,17,c,True)
    labels = ['First part, original rule','Full file, original rule','Full file, second check']
    for i,(label,cts) in enumerate(zip(labels,comparison)):
        y = 449+54*i
        text(50,y+25,label,20,ink,True)
        x = 337
        for n,c in zip(cts,colors):
            width = n*17
            box(x,y,width-2,35,c,3)
            text(x+(width-2)//2,y+25,n,20,'white',True,'middle')
            x += width
        text(1107,y+25,f'{cts[0]} of {sum(cts)} fit A',19,green,True,'end')
    text(34,654,'The RNA supports the rat sequence. These data cannot show that a cell released the complete peptide.',21,ink,True)
    return '\n'.join(out+['</svg>',''])


if __name__ == '__main__':
    target = HERE / 'rat_reading.svg'
    if sys.argv[1:] == ['--check']:
        assert target.read_text() == plot()
    elif len(sys.argv) == 1:
        target.write_text(plot())
    else:
        raise SystemExit('Usage: python3 rat_reading.py [--check]')
