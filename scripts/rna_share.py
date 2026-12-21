"""Return a small accessible chart from the original pooled RNA assignments."""
from pathlib import Path
import csv
from html import escape


def chart(root: Path) -> str:
    with (root / 'research/longreads/groups.csv').open() as stream:
        data = {r['stage']: r for r in csv.DictReader(stream) if r['line'] == 'pooled'}
    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 940 254" width="940" height="254" role="img" aria-labelledby="title desc">',
        '<title id="title">Share assigned to the RNA version with the 129 letters</title>',
        '<desc id="desc">One donor, three cell stocks. All counts are read assignments to two RNA models.</desc>',
        '<rect width="940" height="254" fill="#102638" rx="14"/>',
        '<g font-family="system-ui, sans-serif" fill="#f3f8ff">',
        '<text x="28" y="38" font-size="22" font-weight="600">RNA with the 129 letters</text>',
        '<text x="912" y="37" font-size="17" fill="#c6d6e5" text-anchor="end">1 donor · 3 cell stocks</text>'
    ]
    stages = [('iPSC','Day 0 · Stem cells'), ('NPC','Day 4 · Intermediate'), ('CN','Day 30 · Cortical neurons')]
    for i, (stage, label) in enumerate(stages):
        row = data[stage]
        a, b = int(row['with_recipe']), int(row['without_recipe'])
        share = a / (a+b)
        y = 82 + i*50
        lines += [
            f'<text x="28" y="{y+6}" font-size="18">{escape(label)}</text>',
            f'<rect x="283" y="{y-11}" rx="4" width="386" height="22" fill="#334d62"/>',
            f'<rect x="283" y="{y-11}" rx="4" width="{386*share:.2f}" height="22" fill="#5ae1c5"/>',
            f'<text x="762" y="{y+6}" text-anchor="end" font-size="21" font-weight="700" fill="#79edd5">{share:.2%}</text>',
            f'<text x="912" y="{y+6}" text-anchor="end" font-size="18">{a} of {a+b}</text>'
        ]
    lines += ['<text x="28" y="232" font-size="16" fill="#c6d6e5">Share of reads assigned to the two RNA versions in one human study</text>', '</g></svg>']
    return '\n'.join(lines)+'\n'
