"""Write paired aggregate estimates. No participant or clone codes in output."""
from collections import Counter, defaultdict
from statistics import median
from xml.etree import ElementTree as ET
import csv, re, zipfile


def workbook(path):
    with zipfile.ZipFile(path) as archive:
        strings = [''.join(x.itertext()) for x in ET.fromstring(archive.read('xl/sharedStrings.xml'))]
        sheet = ET.fromstring(archive.read('xl/worksheets/sheet1.xml'))
    for row in sheet.findall('.//{*}row')[1:]:
        item = {}
        for cell in row.findall('{*}c'):
            v = cell.findtext('{*}v', '')
            item[re.sub(r'\d+', '', cell.get('r'))] = strings[int(v)] if cell.get('t') == 's' else v
        yield item


def analyze(rows, book, path):
    labels = list(workbook(book))
    assert len(labels) == 94 and all(x['A'] == 'NSB' + x['Y'].split('-')[0] for x in labels)
    d = {x['B']: x for x in labels}
    assert len(d) == 94 and sum(x['I'] == 'yes' for x in labels) == 18
    grouped = defaultdict(lambda: defaultdict(Counter))
    clones = []
    seen = set()
    def add(group, donor, stage, counts):
        grouped[group, donor][stage].update(counts)
    for study, title, attrs, counts in rows:
        if study == 'SRP124299':
            assert title not in seen
            seen.add(title)
            x = d[title]
            if x['I']:
                continue
            donor = x['K'].split('_')[0]
            stage = 'NPC' if x['E'] == 'NPC' else 'Neuron'
            add('QC', donor, stage, counts)
            if not title.endswith('R'):
                add('QC_noR', donor, stage, counts)
        elif study == 'SRP056822':
            fields = dict(v.split(';;', 1) for v in attrs.split('|') if ';;' in v)
            clones.append((fields['patient id'], fields['iPSc clone'], title.split('_')[0], title, counts))
    assert len(seen) == 93 and len(clones) == 83
    for donor, clone, stage, title, counts in clones:
        add('patients', donor, stage, counts)
        if len({r[2] for r in clones if r[0]==donor and r[1]==clone}) == 3 and not title.endswith('Replicate2'):
            add('matched_clones', donor, stage, counts)
    with open(path,'w',newline='') as out:
        w = csv.writer(out)
        w.writerow('study filter comparison denominator minimum pairs higher equal lower median_initial median_neuron'.split())
        for group in ('QC','QC_noR','patients','matched_clones'):
            project = 'SRP124299' if group.startswith('QC') else 'SRP056822'
            for initial in (['NPC'] if project=='SRP124299' else ['NPC','iPSC']):
                for denominator in ('all','two'):
                    for threshold in (1,5,10):
                        a = []
                        for (key,_), stages in sorted(grouped.items()):
                            if key != group:
                                continue
                            x,y = stages[initial],stages['Neuron']
                            if min(x[denominator],y[denominator]) >= threshold:
                                a.append((x['marker']/x[denominator],y['marker']/y[denominator]))
                        w.writerow([project,group,initial,denominator,threshold,len(a),
                            sum(x<y for x,y in a), sum(x==y for x,y in a), sum(x>y for x,y in a),
                            *[round(median(v),5) for v in zip(*a)]])
