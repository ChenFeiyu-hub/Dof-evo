"""Optional upstream workflow, using existing sorted BAMs or original paired FASTQs."""
import argparse
import csv
import gzip
from pathlib import Path
import re
import subprocess

def command(argv,log):
    with log.open("wb") as handle:
        subprocess.run(list(map(str,argv)),check=True,stdout=handle,stderr=subprocess.STDOUT)

def bam_reference(bam, reference):
    subprocess.run(["samtools","quickcheck","-v",str(bam)],check=True)
    lines=subprocess.check_output(["samtools","view","-H",str(bam)],text=True).splitlines()
    lengths={}
    for line in lines:
        if line.startswith("@SQ\t"):
            fields=dict(field.split(":",1) for field in line.split("\t")[1:])
            lengths[fields["SN"]]=int(fields["LN"])
    if lengths!=reference:raise ValueError(f"Reference sequence dictionary mismatch: {bam.name}")

def align(r1,r2,sid,index,threads,work):
    bam=work/(sid+".bam")
    args=["hisat2","--dta","-p",str(threads),"-x",str(index),"--rg-id",sid,"--rg","SM:"+sid,"-1",str(r1),"-2",str(r2)]
    with (work/(sid+".hisat2.log")).open("wb") as a, (work/(sid+".sort.log")).open("wb") as b:
        with subprocess.Popen(args,stdout=subprocess.PIPE,stderr=a) as mapper:
            try:
                sort=subprocess.run(["samtools","sort","-@",str(min(4,threads)),"-o",str(bam),"-"],stdin=mapper.stdout,stderr=b)
            finally:
                mapper.stdout.close()
            rc=mapper.wait()
            if rc or sort.returncode:raise RuntimeError(f"Alignment/sort failed for {sid}; check the two logs")
    subprocess.run(["samtools","index",str(bam)],check=True)
    return bam

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--libraries",required=True,type=Path,help="TSV columns project,sample,bam,r1,r2; paths relative to this TSV")
    ap.add_argument("--design",type=Path,default=Path(__file__).resolve().parent/"config/samples.tsv")
    ap.add_argument("--gtf",required=True,type=Path,help="v6.1 exon GTF, gene_id attribute")
    ap.add_argument("--fai",required=True,type=Path,help="Corresponding v6.0 reference FASTA index")
    ap.add_argument("--index",type=Path,help="HISAT2 index prefix when reads require alignment")
    ap.add_argument("--threads",type=int,default=8)
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    if args.threads<1:ap.error("threads must be positive")
    source=args.libraries.resolve(strict=True)
    with source.open(encoding="utf-8-sig",newline="") as f:
        libraries=csv.DictReader(f,delimiter="\t")
        missing={"project","sample","bam","r1","r2"}-set(libraries.fieldnames or [])
        if missing:ap.error("Missing library manifest columns: "+", ".join(sorted(missing)))
        rows=list(libraries)
    with args.design.open(encoding="utf-8-sig",newline="") as f:design=list(csv.DictReader(f,delimiter="\t"))
    keys=[(r["project"],r["sample"]) for r in rows]
    if len(set(keys))!=len(keys) or set(keys)!={(r["project"],r["sample"]) for r in design}:
        ap.error("Library manifest must match every unique project/sample in the design")
    if any(not re.fullmatch(r"[\w.-]+",r["sample"]) or r["project"] not in ("dof","psr1") for r in rows):ap.error("Invalid sample or experiment ID")
    with args.fai.open(encoding="utf-8") as f:ref={k:int(n) for k,n,*_ in (l.rstrip().split("\t") for l in f)}
    if not ref:ap.error("Empty reference index")
    gtf=args.gtf.resolve(strict=True)
    index=args.index.resolve() if args.index else None
    out=args.out.resolve()
    if out.exists():ap.error("Use a new output directory for a raw-data run")
    planned=[]
    seen_inputs={}
    for r in rows:
        bam,r1,r2=(source.parent/Path(r[k]).expanduser() if r.get(k) else None for k in ("bam","r1","r2"))
        if bool(r1)!=bool(r2) or not (bam or r1) or (not bam and not index):
            ap.error(f"{r['sample']}: provide an existing BAM or both mates and an index")
        for p in (bam,r1,r2):
            if p and not p.is_file():raise FileNotFoundError(p)
            if p:
                key=p.resolve()
                if key in seen_inputs:
                    ap.error(f"Input file used twice: {p.name} ({seen_inputs[key]} and {r['sample']})")
                seen_inputs[key]=r["sample"]
        planned.append((r,bam,r1,r2))
    out.mkdir(parents=True)
    for project in ("dof","psr1"):
        dest=out/project;dest.mkdir()
        bams=[];names=[]
        for r,bam,r1,r2 in planned:
            if r["project"]!=project:continue
            sid=r["sample"];work=dest/sid;work.mkdir()
            if r1:
                command(["fastqc","--threads","2","--outdir",work,r1,r2],work/"fastqc.log")
                command(["fastp","-i",r1,"-I",r2,"-w",min(args.threads,16),"--disable_adapter_trimming",
                         "--disable_quality_filtering","--disable_length_filtering","--disable_trim_poly_g",
                         "-j",work/"fastp.json","-h",work/"fastp.html"],work/"fastp.log")
            if bam is None:bam=align(r1,r2,sid,index,args.threads,work)
            bam_reference(bam,ref)
            for name,flags in (("primary",["-F","2304"]),("mapped_primary",["-F","2308"])):
                command(["samtools","view","-c",*flags,bam],work/(name+".txt"))
            bams.append(bam.resolve());names.append(sid)
        native=dest/"featureCounts.tsv"
        command(["featureCounts","-T",args.threads,"-p","--countReadPairs","-s","0","-t","exon","-g","gene_id","-a",gtf,"-o",native,*bams],dest/"featureCounts.log")
        with native.open(encoding="utf-8",newline="") as f, gzip.open(dest/"fragments.tsv.gz","wt",encoding="utf-8",newline="") as g:
            reader=csv.reader((l for l in f if not l.startswith("#")),delimiter="\t")
            header=next(reader)
            if header[:6]!=["Geneid","Chr","Start","End","Strand","Length"] or list(map(Path,header[6:]))!=bams:
                raise ValueError("Unexpected featureCounts metadata or changed BAM order")
            writer=csv.writer(g,delimiter="\t",lineterminator="\n")
            writer.writerow(["gene",*names])
            for row in reader:writer.writerow([row[0],*row[6:]])
        print(dest/"fragments.tsv.gz",flush=True)

if __name__=="__main__":main()

