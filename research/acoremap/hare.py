"""Follow up the one species with core changes in the test panel."""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from collections import Counter
from source import HERE, PANEL, REF, PROTEIN, read, write, restore, changes, sha, CODE, rc

PREFIX = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/055/471/105/GCA_055471105.1_ASM5547110v1/GCA_055471105.1_ASM5547110v1"
URLS = {
    "assembly_report.txt":PREFIX+"_assembly_report.txt",
    "hare.fna.gz":PREFIX+"_genomic.fna.gz",
    "old.fa":"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=PVJM010122560.1&rettype=fasta&retmode=text",
    "harelist.json":"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/48086/dataset_report",
}
MD5 = "a0d7ab3f98f73f3ec11c0dc734792f86"


def scan(folder,name,ref,human=REF):
    seqs, hits = {}, []
    logfile=folder/(name+".tsv")
    with logfile.open("w") as out:
        subprocess.run([folder/"hare",folder/name,ref,human],check=True,stdout=out)
    for line in logfile.read_text().splitlines():
        cols=line.split("\t")
        if cols[0]=="S":
            assert cols[1] not in seqs
            seqs[cols[1]]=int(cols[2]),int(cols[3])
        else:
            assert cols[0]=="H"
            hits.append(cols[1:])
    assert sum(v[1] for v in seqs.values())==len(hits)
    return seqs,hits


def controls(folder,old):
    altered = list(old)
    for j in range(7):
        k=j*15
        altered[k]="ACGT"[("ACGT".index(old[k])+1)%4]
    change="".join(altered)
    inputs={"direct":old, "reverse":rc(old), "seven":change,
            "other":rc(REF), "empty":"N"*129}
    with (folder/"test.fa").open("w") as dst:
        for name,dna in inputs.items():
            dst.write(">"+name+"\n"+"N"*20+dna+"N"*15+"\n")
    _,hits=scan(folder,"test.fa",old)
    assert len(hits)==4
    assert {(h[0],h[1],h[2],h[3]) for h in hits if h[0]!="other"}=={
        ("direct","21","+","0"),("reverse","21","-","0"),("seven","21","+","7")}
    assert any(h[:3]==["other","21","-"] and h[4]=="0" for h in hits)
    write(HERE,"hare_controls","control start strand differences_2019 differences_human",
          [h[:5] for h in hits]+[["empty","","","",""]])


def digest(path,algo):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,algo).hexdigest()


def run(folder):
    files=[]
    for k,url in URLS.items():
        p=folder/k
        if not p.is_file():
            subprocess.run(["curl","-fsSL","--retry","1","--max-time","900",url,"-o",p],check=True)
        if k=="hare.fna.gz":
            assert digest(p,"md5")==MD5
        files.append([k,p.stat().st_size,digest(p,"sha256"),MD5 if k=="hare.fna.gz" else "",url])
    write(HERE,"hare_sources","file bytes sha256 md5_NCBI source",files)
    reports={r["accession"]:r for r in json.loads((folder/"harelist.json").read_bytes())["reports"]}
    checks=[("GCA_004026855.1","SAMN07678042"),("GCA_055471105.1","SAMN50926889")]
    for acc,sample in checks:
        assert reports[acc]["assembly_info"]["biosample"]["accession"]==sample
    oldlines=(folder/"old.fa").read_text().splitlines()
    assert oldlines[0].startswith(">PVJM010122560.1 ")
    oldseq="".join(oldlines[1:]).upper()
    start=2526
    old=oldseq[start:start+129]
    row,=[r for r in read(HERE/"records.csv") if r["species"]=="Lepus_americanus" and r["chosen"]=="1"]
    assert old==restore(row["triplet_changes"])
    ver,=[r for r in read(PANEL/"intervals.csv") if r["assembly"]=="HLlepAme1"]
    assert sha(oldseq[start-129:start+129].encode())==ver["sha256"]
    controls(folder,old)
    chrom={}
    for line in (folder/"assembly_report.txt").read_text().splitlines():
        if line and not line.startswith("#"):
            z=line.split("\t")
            chrom[z[4]]=(z[0],int(z[8]))
    info,hits=scan(folder,"hare.fna.gz",old)
    assert {k:v[0] for k,v in info.items()}=={k:v[1] for k,v in chrom.items()}
    total=sum(v[0] for v in info.values())
    assert total==int(reports["GCA_055471105.1"]["assembly_stats"]["total_sequence_length"])
    hist=Counter(min(int(h[3]),int(h[4])) for h in hits)
    print("Hare hits",total,len(info),len(hits),sorted(hist.items())[:5])
    write(HERE,"hare_counts","scaffolds total_bases possible_oriented_windows seed_hits mismatches_nearest count",
          [[len(info),total,2*sum(max(v[0]-128,0) for v in info.values()),len(hits),d,n] for d,n in sorted(hist.items())])
    records=[]
    for hit in hits:
        if len(hit)<8:
            continue
        chromid,pos,strand,old_d,human_d,prev,x,nxt=hit
        assert len(x)==129 and sum(a!=b for a,b in zip(old,x))==int(old_d)
        assert sum(a!=b for a,b in zip(REF,x))==int(human_d)
        n1=min(start,len(prev))
        n2=min(len(oldseq)-start-129,len(nxt))
        v1=sum(a==b for a,b in zip(prev[-n1:],oldseq[start-n1:start])) if n1 else 0
        v2=sum(a==b for a,b in zip(nxt,oldseq[start+129:start+129+n2]))
        pep="".join(CODE.get(x[k:k+3],"?") for k in range(0,126,3))
        assert any(x[j:j+15]==t[j:j+15] for t in (old,REF) for j in range(0,120,15))
        records.append([chromid,chrom[chromid][0],pos,int(pos)+128,strand,old_d,human_d,
                        x[:3],x[-3:],changes(REF,x,3),changes(PROTEIN,pep),v1,n1,v2,n2,sha(x.encode())])
    print("Hare site count",len(records))
    write(HERE,"hare_sites","accession sequence left1 right1 strand differences_2019 differences_human start stop triplet_changes aa_changes exact_before length_before exact_after length_after sha256",records)


if __name__=="__main__":
    run(Path(sys.argv[1]))
