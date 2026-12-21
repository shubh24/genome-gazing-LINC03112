"""Check FANTOM5 start positions. Save derived summaries without personal labels."""
import csv, hashlib, json, re, sys
from collections import Counter
from pathlib import Path
from statistics import median

root = Path(sys.argv[1])
def read(name):
    return json.loads((root/(name+'.json')).read_text())

def save(name, cols, rows):
    with open(name+'.csv','w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(cols.split())
        w.writerows(rows)

atlas = read('list')['hg38']
peaks = {}
for suffix in ['','alt']:
    for ch in 'XY':
        for row in read('robustPeaks'+ch+suffix)['robustPeaks']:
            if row['strand'] == '-':
                assert ch == 'X'
                peaks[row['name']] = row
windows = {}
published = {}
for number,label in enumerate(['near','long','other'],198296):
    p = peaks[f'hg_{number}.1']
    windows[label] = (p['chromStart'],p['chromEnd'])
    scores = {}
    for entry in p['sourceScores'].split('<TR>'):
        if 'differentiation to neuron' in entry:
            fields = re.sub('<[^>]*>',' ',entry).split()
            code = re.search(r'CNhs[0-9]+',entry)[0]
            scores[code] = float(next(v for v in fields if re.fullmatch(r'\d+\.\d+',v)))
    published[label] = scores
assert len(peaks) == 3
assert list(windows.values()) == [(2584322,2584334),(2584605,2584616),(2609155,2609183)]
windows.update(between=(2584153,2584259),short_site=(2584186,2584187))
def amount(data,key):
    a,b = windows[key]
    return sum(r['value']*max(0,min(b,r['end'])-max(a,r['start'])) for r in data)

save('peaks','label id from_base to_base marked_base',
     [[lab,p['name'],p['chromStart']+1,p['chromEnd'],p['thickStart']+1]
      for lab,p in zip(['near','long','other'],[peaks[k] for k in sorted(peaks)])])
save('atlas_totals','label X_tags Y_tags',
     [[lab]+[amount(read('TotalCounts_Rev'+ch)['TotalCounts_Rev'],lab) for ch in 'XY']
      for lab in ['near','long','between','short_site']])

pads = (0,10,25,50,100)
core = list(windows)
for pad in pads:
    for lab in ['long','other']:
        a,b = windows[lab]
        windows[lab+str(pad)] = a-pad,b+pad

observations = {}
checks = Counter()
fingerprints = []
for k,v in atlas['TSS_activity_TPM'].items():
    if not isinstance(v,dict) or 'differentiation to neuron' not in v['longLabel'].lower() or not k.endswith('_rev'):
        continue
    group = re.search('category=Human_iPS_to_neuron_(\\S+)',v['subGroups'])[1]
    # These are cell line categories from FANTOM, not counts of independent people.
    group = {'wt_1':'L1','wt_2':'L2','Downs_syndrome_1':'L3','Downs_syndrome_2':'L4'}[group]
    day,rep,code = re.search(r'day(\d+), rep(\d+)_(CNhs\d+)',v['longLabel']).groups()
    idx = group,int(day),int(rep)
    assert idx not in observations
    values = observations[idx] = Counter()
    for ch in 'XY':
        for prefix,typ in [('', 'tpm'),('reads','tags')]:
            record = read(prefix+code+ch)
            name = k.replace('_tpm_rev','_ctss_rev') if prefix else k
            missing = 'error' in record
            if missing:
                assert ch=='Y' and record['error'].startswith('can not find specified chrom=chrY in bigWig')
                data = []
            else:
                assert record['genome']=='hg38' and record['chrom']=='chr'+ch and record['track']==name
                assert (record['start'],record['end'])==(2583000,2609900)
                data = record[name]
                assert len(data)==record.get('itemsReturned',0)
            digest = hashlib.sha256(json.dumps(data,sort_keys=True,separators=(',',':')).encode()).hexdigest()
            fingerprints.append([*idx,ch,typ,'no_chrom' if missing else len(data),digest])
            for lab in windows:
                value = amount(data,lab)
                if typ=='tpm' and ch=='X' and lab in published:
                    assert abs(value-published[lab].get(code,0))<.00501
                    checks[lab] += int(code in published[lab])
                if typ=='tags':
                    assert value==int(value)
                values[typ,lab] += value
                if lab in published:
                    values[ch,typ] += value
    for lab in windows:
        assert (values['tags',lab]>0) == (values['tpm',lab]>0)
assert len(observations)==48 and checks=={'near':8,'long':12,'other':10}
save('cage_inputs','line day repeat chrom units intervals sha256',sorted(fingerprints))
save('cage','line day repeat X_peak_tags Y_peak_tags '+' '.join(k+'_'+t for t in ['tags','tpm'] for k in core),
     [[*i,v['X','tags'],v['Y','tags']]+[round(v[t,k],6) for t in ['tags','tpm'] for k in core]
      for i,v in sorted(observations.items())])
rows=[]
for line,day in sorted(set(i[:2] for i in observations)):
    vs=[observations[line,day,r] for r in [1,2,3]]
    tags=[sum(v['tags',k] for v in vs) for k in core]
    tpm=[round(median(v['tpm',k] for v in vs),4) for k in core]
    rows.append([line,day,*tags,*tpm])
save('days','line day '+' '.join(k+'_'+t for t in ['tags','median_tpm'] for k in core),rows)
print('Matched',sum(checks.values()),'published peak values. Checked',len(observations),'samples.')

# Repeat the day 6 vs day 12 comparison while changing the edges of each peak.
rows=[]
for line in ['L1','L2','L3','L4']:
    for rep in (1,2,3):
        for pad in pads:
            x,y,u,v = [observations[line,d,rep]['tags',k+str(pad)]
                       for d in [6,12] for k in ['long','other']]
            fold = round(u*y/(v*x),4) if min(x,y,u,v)>0 else ''
            rows.append([line,rep,pad,x,y,u,v,fold])
save('widths','line repeat extra_each_side long_d6 other_d6 long_d12 other_d12 ratio_fold',rows)
