"""Rebuild manuscript Figure 2 source tables from Table S4 and the five-species protein tree."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio import Phylo, __version__ as biopython_version
import numpy as np
import pandas as pd
import scipy

from stress_traits import STRESSES, breadth, load_observations, load_tree, patristic_matrix, summarize, tipped

ASSETS = Path(__file__).resolve().parent/"data"


def compute(args, out):
    obs = load_observations(args.observations)
    states = summarize(obs)
    tree = load_tree(args.tree,args.nodes)
    tips = tipped(tree,states)
    original = patristic_matrix(tree.original)
    rooted = patristic_matrix(tree.rooted).reindex_like(original)
    np.testing.assert_allclose(rooted,original,atol=1e-11,rtol=1e-12)
    states.to_csv(out/"gene_stress_from_original_excel.csv",index=False)
    tips.to_csv(out/"tip_state_matrix.csv",index=False)
    anomalies = obs[obs.log2FoldChange.eq(0)&obs.padj.eq(0)&obs.Stress.notna()]
    anomalies.to_csv(out/"input_anomalies.csv",index=False)
    # Preserve branch-length precision and leave unsupported edges unlabelled.
    Phylo.write(tree.rooted,out/"Cr_midpoint_rooted_tree.nwk","newick",
                format_branch_length="%0.12g",format_confidence="%g")
    if args.stage in ("all","breadth"):
        breadth(tips,obs,out,args.breadth_draws,args.seed)
    if args.stage in ("all","asr"):
        import stress_mk
        stress_mk.run(tree,tips,out)
    if args.stage in ("all","distance"):
        import stress_distance
        stress_distance.run(tree,original,obs,states,out,args.permutations,args.time_draws,args.seed,args.reference_distances)
    n = len(original)
    audit = dict(stage=args.stage,tree_tips=n,internal_nodes=len(tree.nodes)-n,rooting="midpoint of the Chlamydomonas pendant edge",
        outgroup=tree.cr_tip,source_rows=len(obs),outside_six_stresses=int(obs.Stress.isna().sum()),
        tested_gene_stress_pairs=len(states),covered_tips=int(tips[["state_"+s for s in STRESSES]].notna().any(axis=1).sum()),
        eligible_tips_by_trait={s:int(tips["state_"+s].count()) for s in STRESSES},qc_anomalies=len(anomalies),
        root_checked_pairs=n*(n-1)//2,max_reroot_distance_error=float(np.abs(rooted-original).to_numpy().max()),
        species_complete6=tips.assign(complete=tips[["state_"+s for s in STRESSES]].notna().all(axis=1)).groupby("Species").complete.sum().to_dict(),
        software=dict(numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,biopython=biopython_version))
    if args.stage in ("all","distance"):
        audit.update(permutations=args.permutations,timepoint_draws=args.time_draws,seed=args.seed,
            distance_test="two-sided, empirical null centered; whole-gene labels permuted within each species and selected clade")
    if args.stage in ("all","breadth"):
        audit.update(breadth_draws=args.breadth_draws,seed=args.seed)
    if args.stage in ("all","asr"):
        audit.update(models=["ER","ARD"],criterion="AICc",primary_root_prior=[.5,.5])
    (out/"run_summary.json").write_text(json.dumps(audit,indent=2)+"\n",encoding="utf-8")
    return audit


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stage",choices=("all","states","breadth","asr","distance"))
    ap.add_argument("--observations",type=Path,default=ASSETS/"stress/observations.csv")
    ap.add_argument("--tree",type=Path,default=ASSETS/"trees/dof_5sp.nwk")
    ap.add_argument("--nodes",type=Path,default=ASSETS/"stress/node_registry.tsv",help="Manuscript node IDs keyed by their descendant tips")
    ap.add_argument("--out",type=Path,required=True,help="New results directory")
    ap.add_argument("--permutations",type=int,default=9999,help="Manuscript setting 9999; use 4999 for the contributor script")
    ap.add_argument("--breadth-draws",type=int,default=3000)
    ap.add_argument("--time-draws",type=int,default=400)
    ap.add_argument("--seed",type=int,default=20261113)
    ap.add_argument("--reference-distances",type=Path,help="Optional historical species/metric table for checking observed correlations")
    args = ap.parse_args()
    if min(args.permutations,args.breadth_draws,args.time_draws)<1 or args.seed<0:
        ap.error("Sampling counts must be positive and the seed nonnegative")
    dest = args.out.expanduser().resolve()
    if dest.exists() or dest.is_relative_to(ASSETS):
        ap.error("Use a new results directory outside the public inputs")
    dest.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=dest.parent) as scratch:
        results = Path(scratch)/"results"
        results.mkdir()
        info = compute(args,results)
        results.rename(dest)
    print(f"{args.stage}: {info['tree_tips']} tips, {info['tested_gene_stress_pairs']} evaluable gene–stress pairs. Results in {dest}")


if __name__=="__main__":
    main()
