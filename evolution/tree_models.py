"""Audit protein-tree model provenance separately from Mk character models."""
import argparse
from collections import Counter
import csv
from io import StringIO
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from Bio import Phylo

from trees import read_tree, split_records

DATA = Path(__file__).resolve().parent/"data/trees"


def parse_report(text):
    patterns = (
        r"Best-fit model according to (BIC|AICc|AIC)\s*:\s*(\S+)",
        r"Best-fit model\s*:\s*(\S+)\s+chosen according to (BIC|AICc|AIC)\b",
    )
    selected = re.search(patterns[0],text,re.I)
    if selected:
        criterion,model = selected.groups()
    else:
        selected = re.search(patterns[1],text,re.I)
        if not selected:
            raise ValueError("No explicit ModelFinder selection and information criterion in the report")
        model,criterion = selected.groups()
    used = re.search(r"^\s*Model of substitution\s*:\s*(\S+)",text,re.I|re.M)
    shape = re.search(r"Input data:\s*(\d+) sequences with (\d+) amino[- ]acid sites",text,re.I)
    if not shape:
        shape = re.search(r"Alignment has\s+(\d+) sequences with\s+(\d+) columns",text,re.I)
    version = re.search(r"\bIQ-TREE(?:\s+multicore)?(?:\s+version)?\s+(\d+\.\d+(?:\.\d+)?)",text,re.I)
    support = re.search(r"ultrafast bootstrap\s*\((\d+) replicates\)",text,re.I)
    return dict(criterion=criterion,selected_model=model,used_model=used[1] if used else "",
                report_sequences=int(shape[1]) if shape else "",report_sites=int(shape[2]) if shape else "",
                iqtree_version=version[1] if version else "",ufboot_replicates=int(support[1]) if support else "")


def in_archive(path, suffix):
    with ZipFile(path) as z:
        names = [n for n in z.namelist() if n.endswith("/"+suffix) or n==suffix]
        if len(names)!=1:
            raise ValueError(f"Expected one archive member for {suffix}, found {len(names)}")
        return z.read(names[0]).decode("utf-8-sig")


def tabwrite(path, rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=rows[0],delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def split_data(tree_path):
    root,nodes = read_tree(tree_path)
    records = split_records(root,nodes)
    return {key:(sum(v[0] for v in items),frozenset(v[1] for v in items if v[1])) for key,items in records.items()}


def display_check():
    a,b = [split_data(DATA/n) for n in ("dof_632_domain.nwk","dof_632_domain_display.nwk")]
    if a.keys()!=b.keys() or any(a[k][1]!=b[k][1] for k in a):
        raise ValueError("Display tree topology or split supports differ from the analytical tree")
    changed = [key for key in a if a[key][0]!=b[key][0]]
    if len(changed)!=1 or tuple(changed[0])!=("Arath_AT4G21030.1",):
        raise ValueError("Unexpected display branch edit")
    k = changed[0]
    return dict(tip=next(iter(k)),analytical_length=str(a[k][0]),display_length=str(b[k][0]),shared_splits=len(a),
                other_length_differences=0,support_differences=0)


def audit(out, archive=None, reports=None):
    with (DATA/"catalog.tsv").open(encoding="utf-8",newline="") as f:
        catalog = list(csv.DictReader(f,delimiter="\t"))
    reports = reports or {}
    unknown = set(reports)-{r["id"] for r in catalog}
    if unknown:
        raise ValueError(f"Unknown tree IDs: {sorted(unknown)}")
    rows,counts = [],[]
    for entry in catalog:
        key = entry["id"]
        path = DATA/entry["tree_file"]
        tips = [t.name for t in Phylo.read(path,"newick").get_terminals()]
        if len(tips)!=len(set(tips)):
            raise ValueError(f"Duplicated tip labels: {key}")
        species = Counter(t.split("_",1)[0] for t in tips)
        counts.extend(dict(tree=key,species_code=s,tips=count) for s,count in sorted(species.items()))
        record = {k: "" for k in ("criterion","selected_model","used_model","report_sequences","report_sites","iqtree_version","ufboot_replicates")}
        evidence = "correspondence_only" if entry["correspondence_model"] else "tree_only"
        text = None
        if key in reports:
            text = Path(reports[key]).read_text(encoding="utf-8-sig",errors="replace")
            evidence = "user_assigned_native_report"
        elif archive and entry["archive_report"]:
            text = in_archive(archive,"provenance/"+entry["archive_report"])
            original = "full_length" if key=="dof_632_full" else "domain"
            submitted = in_archive(archive,f"inputs/phylogeny/{original}.treefile")
            if submitted.strip()!=path.read_text(encoding="utf-8-sig").strip():
                raise ValueError(f"{key}: the archived analytical Newick differs")
            evidence = "archived_native_report_and_tree"
        elif entry["report_excerpt"]:
            text = (DATA/entry["report_excerpt"]).read_text(encoding="utf-8")
            evidence = "archived_native_report_excerpt"
        if text is not None:
            record = parse_report(text)
            if record["report_sequences"] and record["report_sequences"]!=len(tips):
                raise ValueError(f"{key}: report sequence count {record['report_sequences']} differs from tree tip count {len(tips)}")
            if evidence=="user_assigned_native_report":
                # Both 632-tip trees use identical protein names but different alignments.
                if entry["report_excerpt"] and record["report_sites"]:
                    saved = (DATA / entry["report_excerpt"]).read_text(encoding="utf-8")
                    expected_sites = parse_report(saved)["report_sites"]
                    if record["report_sites"] != expected_sites:
                        raise ValueError(
                            f"{key}: report alignment length {record['report_sites']} "
                            f"differs from the archived {expected_sites} sites"
                        )
                # Exact tip names in the ML tree can corroborate the user's report-to-tree linkage.
                candidates = [s.strip() for s in text.splitlines() if s.lstrip().startswith("(") and s.rstrip().endswith(";")]
                if candidates:
                    reported_tips = [{t.name for t in Phylo.read(StringIO(s),"newick").get_terminals()} for s in candidates]
                    if set(tips) in reported_tips:
                        evidence = "user_assigned_report_matching_tip_set"
                    elif not any(v and v<set(tips) for v in reported_tips):
                        raise ValueError(f"{key}: Newick labels in report disagree with the supplied tree")
        rows.append(dict(tree=key,figure=entry["figure"],tips=len(tips),species_codes=len(species),
                         S3_total=entry["S3_total"],file_tag_count=entry["file_tag_count"],
                         correspondence_model=entry["correspondence_model"],evidence=evidence,**record))
    tabwrite(out/"tree_model_register.tsv",rows)
    tabwrite(out/"tree_tip_counts_by_species.tsv",counts)
    tabwrite(out/"domain_display_branch.tsv",[display_check()])
    return rows


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--author-archive",type=Path,help="Optionally verify both 632-tip models against the original author ZIP")
    parser.add_argument("--report",action="append",default=[],metavar="TREE_ID=FILE",help="Additional native .iqtree report or selection log, assign explicitly")
    args = parser.parse_args()
    reports = {}
    for item in args.report:
        key,sep,report = item.partition("=")
        if not sep or not report or key in reports:
            parser.error("--report requires one TREE_ID=FILE per tree")
        reports[key]=report
    out = args.out.resolve()
    if out.exists() or out.is_relative_to(DATA):
        parser.error("Choose a new directory outside the input trees")
    out.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        dest = Path(tmp)/"results"
        dest.mkdir()
        rows = audit(dest,args.author_archive,reports)
        dest.rename(out)
    for row in rows:
        print(row["tree"],row["tips"],row["selected_model"] or row["correspondence_model"] or "unassigned",row["evidence"],sep="\t")
