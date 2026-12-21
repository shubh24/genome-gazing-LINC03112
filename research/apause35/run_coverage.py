"""Subset ENA read-run metadata to the matched Biever files and six untreated Glock labels."""
import csv, json, sys
from pathlib import Path
from extract import HERE, RUNS, FULL, read, save

def reduce(metadata):
    inputs=json.loads((HERE.parent/'public_methods/inputs.json').read_text())['rat']
    source={r['run']:r for r in read(HERE.parents[1]/'rawcheck/runs.csv')}
    out=[]
    for study in ['SRP264878','SRP211959']:
        with open(metadata/(study+'.tsv')) as f:
            for row in csv.DictReader(f,delimiter='\t'):
                run=row['run_accession']
                if study=='SRP264878':
                    if row['sample_alias']!='Hippocampal_Neurons_control_0s':
                        continue
                elif run not in RUNS:
                    continue
                r=source.get(run)
                if run in inputs:
                    assert r['reads']==inputs[run]['reads'] and row['read_count']==r['expected_reads']
                    assert inputs[run]['prefix_md5']==r['prefix_md5']
                else:
                    assert r is None
                out.append([study, run, row['sample_alias'], row['read_count'], row['fastq_md5'],
                            inputs[run]['reads'] if run in inputs else 0,
                            row['read_count'] if run==FULL else r['reads'] if r else 0])
    save(HERE,'coverage','study run sample reads md5 prefix_reads total_examined',sorted(out,reverse=False))

if __name__=='__main__':
    reduce(Path(sys.argv[1]))
