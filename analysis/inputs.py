"""Validate the two experiments and import fragment counts without silent rounding."""
import csv
import gzip
import json
import re
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

PROJECTS = {"dof": ("WT", "dof"), "psr1": ("C30", "psr1")}
HOURS = (0, 3, 6, 12, 24)
VARIANTS = {"dof": "dof_fragments", "psr1": "psr1_source"}
REPO = Path(__file__).resolve().parents[1]

def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", low_memory=False, **kwargs)

def write(frame, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False, na_rep="NA")

def config_file(cfg, value):
    return (cfg.parent / Path(value).expanduser()).resolve(strict=True)

def read_samples(path):
    frame = read(path, dtype={"sample":str, "count_column":str},keep_default_na=False)
    required = {"project","sample","genotype","hour","replicate","header_source","count_column"}
    if not required <= set(frame):
        raise ValueError(f"Missing sample columns: {sorted(required-set(frame))}")
    if set(frame.project) != set(PROJECTS) or frame['sample'].duplicated().any():
        raise ValueError("Expected both projects and globally unique sample IDs")
    for name, genotypes in PROJECTS.items():
        part = frame.loc[frame.project == name]
        expected = {(g,t) for g in genotypes for t in HOURS}
        cells = part.groupby(["genotype","hour"])
        if set(cells.groups) != expected or not cells.size().eq(3).all() or not cells.replicate.nunique().eq(3).all():
            raise ValueError(f"{name}: expected three distinct replicate labels in each of ten cells")
        if name == "psr1" and (set(part.header_source) != {"E_ID","Illumina_ID"} or not cells.header_source.nunique().eq(2).all()):
            raise ValueError("PSR1 requires the recorded FASTQ provenance classes in every biological cell")
    return frame

def read_counts(path, samples):
    # Check the raw header because DataFrame readers may auto-rename duplicates.
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path,"rt",encoding="utf-8-sig",newline="") as handle:
        header = next(csv.reader((line for line in handle if not line.startswith("#")), delimiter="\t"))
    if len(header) != len(set(header)) or header[0] not in ("Geneid","gene"):
        raise ValueError(f"{path.name}: duplicate columns or missing Geneid/gene header")
    table = read(path,comment="#",dtype={header[0]:str})
    gene = table.iloc[:,0].str.replace(r"_4532(?:\..*)?$","",regex=True)
    if gene.isna().any() or gene.str.strip().eq("").any() or gene.duplicated().any():
        raise ValueError(f"{path.name}: missing or duplicate loci after normalization")
    source = []
    for name in samples.count_column:
        exact = [col for col in header[1:] if col == name]
        possible = exact or [col for col in header[1:] if re.sub(r"(?:\.sort|\.sorted)?\.bam$","",col.replace("\\","/").split("/")[-1]) == name]
        if len(possible)!=1:
            raise ValueError(f"{path.name}: count_column {name!r} has {len(possible)} matches")
        source.append(possible[0])
    if len(set(source)) != len(source):
        raise ValueError("Each library must map to its own count column")
    values=table[source].to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values<0).any() or (values!=np.floor(values)).any() or values.max()>np.iinfo(np.int32).max:
        raise ValueError(f"{path.name}: fragment counts must be nonnegative 32-bit integers")
    out=pd.DataFrame(values.astype(np.int32),columns=list(samples['sample']))
    out.insert(0,"gene",gene)
    return out

def prepare(cfg, run, workers=1):
    settings=json.loads(cfg.read_text(encoding="utf-8-sig"))
    samples=read_samples(config_file(cfg,settings["samples"]))
    for project in PROJECTS:
        group=samples.loc[samples.project==project].copy()
        counts=read_counts(config_file(cfg,settings["counts"][project]),group)
        group["experiment"]={"dof":"E1","psr1":"E2"}[project]
        group["cell"]=group.genotype+"__"+group.hour.astype(str)
        write(group[["sample","genotype","hour","replicate","cell","experiment","header_source"]],run/"metadata"/f"{project}_samples.tsv")
        write(counts,run/"counts"/f"{project}_fragments.tsv.gz")
    parameters=run/"parameters";parameters.mkdir(exist_ok=True)
    ann=config_file(cfg,settings["annotations"])
    for name in ("phosphate.tsv","phosphate_labels.tsv","prior_labels.tsv","gene_identities.tsv.gz","gene_folds.tsv.gz","module_label_centers.tsv","culture_subsets.tsv","go_display_terms.tsv"):
        shutil.copyfile(ann/name,parameters/name)
    for name in ("mash.json","network.json"):
        shutil.copyfile(REPO/"config"/name,parameters/name)
    model=json.loads((REPO/"config/deseq2.json").read_text())
    model["model_workers"]=workers
    (run/"config.resolved.json").write_text(json.dumps(model,indent=2)+"\n", encoding="utf-8")

