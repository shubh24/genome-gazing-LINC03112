import csv,subprocess as sp
from pathlib import Path
for script in ['test_long.py','longsummary.py','independent.py','linked_check.py']:sp.run(['python3',script],check=True)
a=list(csv.DictReader(open('longsummary.csv')))
b=list(csv.DictReader(open('linked.csv')))
j=[r for r in b if 'A ' in r['feature_set'] and 'join1' in r['feature_set'] and 'join2' in r['feature_set'] and int(r['chain_start'])<=10 and int(r['chain_end'])>=370 and float(r['chain_identity'])>=.85 and int(r['chain_score'])>int(r['genomic_score'])]
assert len(j)==sum(int(r['A_both']) for r in a)
p=['# Mouse RNA molecules that link the recipe and two expected joins','',
f"Across {len(a)} pooled samples and {sum(int(r['reads']) for r in a):,} long reads, {len(j)} reads support the recipe region and both joins. Of these, {sum(int(r['Aspan_both']) for r in a)} align across all 129 reference positions. These reads support the structure of the RNA. A sequence alignment can include errors and gaps. It cannot show an exact intact recipe on every molecule or prove translation.",'',
'| Stage | Run | Reads | Recipe region | Recipe and both joins | All 129 positions and both joins |','|---|---|---:|---:|---:|---:|']
for r in sorted(a,key=lambda r:['TGS_E15.5','TGS_E17.5','TGS_P1.5','TGS_P8','TGS_Adult'].index(r['stage'])):
 p.append(f"| {r['stage'][4:]} | {r['run']} | {int(r['reads']):,} | {r['A100']} | {r['A_both']} | {r['Aspan_both']} |")
p+=['','## Read checks','','| Run | Record | Reference positions covered | Identity over recipe alignment | Identity over combined alignment |','|---|---:|---|---:|---:|']
for r in j:p.append(f"| {r['run']} | {r['record']} | {1+int(r['recipe_start'])} to {r['recipe_end']} | {float(r['recipe_identity']):.1%} | {float(r['chain_identity']):.1%} |")
p+=['','## Data and method','',
'The [study](https://www.nature.com/articles/s41597-022-01165-0) pooled cDNA from mouse neural stem cells for each stage. We searched [SRP321063](https://www.ebi.ac.uk/ena/browser/view/SRP321063) directly. Each run contains amplified cDNA. Two reads can come from the same RNA molecule. A reverse alignment can reflect the sequenced DNA strand. Counts are too small to compare stage abundance. A zero means that no read passed these filters.','',
'We verified SRA archive size and MD5 against NCBI. Read and base totals agreed with ENA. Each record number is a one-based row in vdb-dump READ output. The sequence comes from the [mouse chromosome 7 assembly](https://www.ncbi.nlm.nih.gov/nuccore/OZ077248.1?from=492541&to=493890). We compared both directions. The first screen required one exact 13-letter match to the recipe or 12 matching 13-letter windows in the 8,000-letter region. A second screen used a 10-letter seed every four positions and local alignment with 2 points per match and a penalty of 3 per mismatch or gap letter. An error can prevent a seed match.','',
'The recipe and downstream control require at least 100 of 129 reference positions at 85% identity or higher. Each candidate join requires at least 30 positions on each side at 85% identity across the alignment. We tested the join after 492712 to 493313 or 493317 and the join after 493435 to 493619. The first two options count as one event. For linkage we also require one continuous spliced alignment starting within the first 11 reference positions and extending through at least 370 positions, at least 85% identity, and a higher score than the genomic sequence. We checked a similar region on chromosome 15. The tests do not check the full genome for other alignments. The thresholds are exploratory.','',
'## Files','',
'Use the retained candidate files to repeat the checks. Compile long.c with cc -O3 long.c -o long and longalign.c with cc -O3 -dynamiclib longalign.c -o longalign.dylib on macOS. Run python3 align.py followed by the run IDs as arguments. Run python3 longreport.py. The control test checks both directions, both expected joins, the unspliced sequence, the chromosome 15 region and a negative control. The files linked.csv and anchors.csv give record-level evidence, including exact matching stretches in each region. These stretches are from the same reads.']
cross=list(csv.DictReader(open("crosscheck.csv")))
strict={(r["run"],r["record"]) for r in j}
full=[r for r in cross if (r['run'],r['record']) in strict]
assert len(full)==len(j)
p.extend(['','## Additional checks','',f"{sum(int(r['perfect_129']) for r in full)} of the {len(j)} strict reads contain a perfect match to all 129 letters. The best score favored the acceptor at 493317 in {sum(r['best_first_acceptor']=='493317' for r in j)} strict reads. The candidate acceptors differ by only four letters. Sequencing errors can affect this comparison. The first join has at least ten exact letters on each side in {sum(int(r['exact_across_join1'])>=10 for r in full)} strict reads. For the second join the count is {sum(int(r['exact_across_join2'])>=10 for r in full)}. See crosscheck.csv for all candidate reads before the continuous alignment filter."])
Path('mouse_long.md').write_text('\n'.join(p)+'\n')
