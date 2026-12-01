"""Check a fresh main-figure refit against the manuscript at the gene/edge level."""
import argparse
from pathlib import Path
import sys
import numpy as np
import pandas as pd

repo = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(repo/"analysis"))
from inputs import read


def compare(left, right, keys, fields, tol=3e-5):
    def ordered(frame):
        d = frame.set_index(keys).sort_index()
        if not d.index.is_unique:
            raise ValueError(f"Duplicate keys {keys}")
        return d[fields]
    a, b = ordered(left), ordered(right)
    pd.testing.assert_index_equal(a.index,b.index,exact=False)
    for f in fields:
        if pd.api.types.is_numeric_dtype(a[f]) and a[f].dtype!=bool:
            np.testing.assert_allclose(a[f].to_numpy(dtype=float, na_value=np.nan),
                                       b[f].to_numpy(dtype=float, na_value=np.nan),
                                       atol=tol,rtol=tol,equal_nan=True,err_msg=f)
        else:
            pd.testing.assert_series_equal(a[f],b[f],check_dtype=False)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run",required=True,type=Path)
    ap.add_argument("--promoter",type=Path,help="Optional motifs.py promoter scan output")
    ap.add_argument("--extended",type=Path,help="Optional motifs.py extended scan output")
    ap.add_argument("--supplements",action="store_true",help="Also compare modules, control and sensitivity tables from the all stage")
    args=ap.parse_args()
    out=args.run.resolve(strict=True)
    frozen=repo/"data/figures"
    actual=out/"figures"
    cases=[
        ("figure1/data/fate/centroid_trajectories.tsv",["subcluster","hour"],["WT_parent","dof_center","fate"]),
        ("figure1/data/fate_label_audit/module_audit_summary.tsv",["module"],
         ["n_core","conserved_high","conserved_low","nonconserved_high","nonconserved_low"]),
        ("figure1/data/go/main_terms.tsv",["module","GO_acc"],["queryitem","FDR","term_type"]),
        ("figure1/data/model/module_medians.tsv",["hard_module","contrast"],["posterior_mean"]),
        ("figure1/data/model/module_support.tsv",["module"],["n_model","n_core","negative","positive"]),
        ("figure1/data/phosphate/plot_rows.tsv",["gene"],["display_label","display_module","core","max_membership"]),
        ("figure1/data/phosphate/plot_expression.tsv.gz",["gene","genotype","hour"],["shared_z"]),
        ("figure2/data/Figure2C_all_C9_quadrant_counts.tsv",["contrast","direction_class","module"],["n_total","n_core","n_noncore"]),
        ("figure2/data/Figure2A_labeled_plot_data.tsv",["group","contrast"],["n_common","dof_negative","psr1_negative","dof_positive","psr1_positive"]),
        ("figure2/data/late_I_complete_cohort.tsv",["gene"],["core","direction_class","display_module"]),
        ("figure2/data/four_anchor_effects.tsv",["gene","contrast"],["log2FoldChange_dof","log2FoldChange_psr1"]),
        ("figure3/data/network/display_edges.tsv.gz",["source","target"],["layer","display_reason"]),
        ("figure3/data/network/display_nodes.tsv",["gene"],["display_degree","is_focal"]),
        ("figure3/data/model/prior_posteriors.tsv",["gene","entity","variant","contrast"],["posterior_mean","p_negative","available"]),
        ("figure3/inputs/prior_response_edges.tsv",["source","target","contrast"],["effect","q"]),
    ]
    if args.supplements:
        cases.extend([
            ("supp/data/tf/plot_rows.tsv",["gene"],["tf_family","hard_module","core","max_membership","display_module"]),
            ("supp/data/control_context/within_cell_correlations.tsv",["sample1","sample2"],["r_all","r_top2000","pair_source"]),
            ("supp/data/control_context/WT_C30_window_summary.tsv",["window"],["n_common","rho","outside_plot"]),
            ("supp/data/cross_project/S11_within_genotype_time.tsv",["window","entity"],["n_common","n_negative","n_positive"]),
            ("supp/data/cross_project/S11_three_fit_common.tsv",["contrast","model"],["n","primary_detected","sensitivity_detected","rho"]),
            ("supp/data/cross_project/S12_concordance_13.tsv",["contrast"],["n_common","joint_detected","same_sign","opposite_sign","rho_all_common"]),
            ("supp/data/time_modules/S13_module_timepoint_counts.tsv",["genotype","contrast","module"],["N_fixed","n_common","negative","positive"]),
            ("supp/data/time_modules/S13_joint_module_counts.tsv",["contrast","group"],["n_common","joint_n","both_negative","both_positive"]),
        ])
    for name,keys,fields in cases:
        compare(read(frozen/name),read(actual/name),keys,fields)
        print("PASS",name)
    assignments="C9_assignments.tsv.gz"
    compare(read(frozen/"supp/data"/assignments),read(out/"clusters"/assignments),["gene"],
            ["hard_module","core","max_membership"])
    scope=read(out/"reference/gene_universe.tsv.gz")
    if int(scope.any_direct_DEG.sum())!=5426 or int(scope.new_status.eq("MO").sum())!=1558:
        raise ValueError("Unexpected discovery scope")
    if args.promoter:
        scan=read(args.promoter/"prepared/exact_sites.tsv")
        old=read(frozen/"figure3/inputs/promoter_exact_sites.tsv")
        compare(old,scan,["gene","sequence_rule","motif_id","start1","stop1","strand_relative_to_gene"],
                ["matched_sequence","genomic_start0","genomic_end0"])
    if args.extended:
        scan=read(args.extended/"prepared/exact_gene_contexts.tsv")
        visible=scan[scan.main_scope.eq(True)]
        old=read(frozen/"s17/data/S17_46_gene_site_records.tsv")
        compare(old,visible,["gene","locus_id"],["region","genomic_start0","genomic_end0"])
    print("PASS manuscript module assignments, discovery scope and requested sequence comparisons")


if __name__=="__main__":
    main()

