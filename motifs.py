"""Exact bilateral motif scans and MEME Suite FIMO at annotated gene boundaries."""
import argparse
import importlib
import json
import os
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parent

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["promoter","extended"])
    parser.add_argument("action",choices=["prepare","preflight","compute","summarize","all"])
    parser.add_argument("--genome",type=Path,required=True)
    parser.add_argument("--gff",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--fimo",default="fimo")
    parser.add_argument("--workers",type=int,default=2)
    args=parser.parse_args()
    if args.workers<1:parser.error("workers must be positive")
    package="promoter_fimo" if args.mode=="promoter" else "p1bs_context"
    package_root=ROOT/"motifs"/package
    sys.path.insert(0,str(package_root))
    pipeline=importlib.import_module(package+".pipeline")
    out=args.out.resolve()
    if out==ROOT or ROOT.is_relative_to(out) or any(out.is_relative_to(ROOT/k) for k in ("motifs","data","config","analysis","figures","evolution","docs","tests")):
        parser.error("Choose a separate results directory")
    out.mkdir(parents=True,exist_ok=True)
    cfg=dict(genome=str(args.genome.expanduser().resolve(strict=True)),gff=str(args.gff.expanduser().resolve(strict=True)),
             prior=str(package_root/"inputs/prior_current_registry.tsv"),fimo=args.fimo,workers=args.workers,synthetic_smoothing=.01)
    if args.mode=="promoter":
        cfg.update(schema=1,version="0.1.0",upstream=1500,downstream=200,motif_db=None,motif_ids=[],
                   consensus_reporting_p=.05,empirical_reporting_p=1e-4,max_stored_scores=2000000,
                   anchor="annotated_gene_5prime_boundary",primary_sequence_rule="raw",
                   sensitivity_sequence_rule="all_annotated_CDS_masked",counts_or_expression_refit=False)
    else:
        cfg.update(schema=2,version="0.2.0",upstream=5000,downstream=3000,motif="P1BS",consensus="GNATATNC",
                   reporting_p=.05,coordinate_anchor="annotated_gene5_and_gene3_boundaries",
                   scan_scope="unique_union_of_all_available_prior_gene_contexts",
                   background="all_nuclear_gene_context_union_order0_symmetric",secondary_background="uniform",complete_gene_bodies=True)
    steps=["preflight","prepare","compute","summarize"] if args.action=="all" else [args.action]
    lock=out/".writer"
    with lock.open("x",encoding="ascii") as f:f.write(str(os.getpid()))
    try:
        conf=out/"scan_config.json"
        if conf.exists() and json.loads(conf.read_text())!=cfg:raise ValueError("Different motif settings; use a fresh directory")
        conf.write_text(json.dumps(cfg,indent=2)+"\n",encoding="utf-8")
        cfg=pipeline.resolve_config(conf)
        for step in steps:getattr(pipeline,step)(cfg,out)
        if args.mode=="extended" and "summarize" in steps:pipeline.validate_results(out)
    finally:
        lock.unlink(missing_ok=True)

if __name__=="__main__":main()

