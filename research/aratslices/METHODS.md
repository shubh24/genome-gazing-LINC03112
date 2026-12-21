# E123 reproduction

Use Python 3.11 or later, curl and an empty temporary directory. Run these commands here. The scripts use the [PRIDE study inventory](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD040890/files?pageSize=100&page=0). The public instrument file has NM07 in its name. The other two files are MQ_NM.zip and MQ_MP.zip.

```sh
w=$(mktemp -d)
python3 -B download.py "$w"
python3 -B sources.py "$w"
python3 -B timing.py "$w"
python3 -B controls.py "$w"
python3 -B indexing.py "$w"
python3 -B peaks.py "$w" 8 0 55 > "$w/front.log"
python3 -B peaks.py "$w" 2 0 125 > "$w/retry.log"
python3 -B peaks.py "$w" 2 2 72 > "$w/early.log"
python3 -B peaks.py "$w" 1 3 72 > "$w/target.log"
python3 -B peaks.py "$w" 5 4 12 >> "$w/target.log"
python3 -B assess.py "$w"
```

The requests can return different results at a later date. We used up to two connections at a time. The ZIP file ranges contained about 132.6 MB in total. Each spectrum request had a 150,000 byte limit. The scripts check byte ranges, ZIP checksums and E119 scan table hashes. Use [requests.csv](requests.csv) for the actual completed requests. Curl code 28 means a timeout and 56 means a receive error.

The instrument index gives the precursor mass, charge, frame time and position within each frame. Sort by frame and starting scan position. Count each survey frame and each fragmentation row from zero. Match the public spectrum identifier, level, charge, time and mass with the [predeclared limits](PLAN.md). Match each measurement to MaxQuant by the precursor number in the same run. Check the mass within ten parts per million. Retention times in MaxQuant use minutes. The instrument uses seconds.

Use the [E119 forms](../aratpieces/survey.py) and [fragment test](../afractions/score.py) for each frame separately. Use the 50 and 100 strongest peaks. Check b and y ions within 20 parts per million. Require at least five cut positions, at least 60% of the possible cuts and at least 15% of the selected intensity. Single frames can give weaker signals than a combined spectrum. A control has to pass before we can interpret a negative result.

Run `python3 -B check.py` offline on the saved records. The checks test this run. They do not expect additional public responses. Remove the temporary source files after verification.
