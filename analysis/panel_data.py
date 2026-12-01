"""Generate the three main-figure source directories from the new analysis run."""
import shutil
import numpy as np
import pandas as pd
from inputs import HOURS, REPO, VARIANTS, read, write
from derive import bgi, memberships

def transfer(source,dest):
    dest.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(source,dest)

def export(run, sites=None):
    out=run/"figures"
    f1=out/"figure1/data"
    base=run/"models"/VARIANTS["dof"]
    pca=read(base/"pca.tsv.gz").query("view == 'raw_blind_VST'").drop(columns=["bam"],errors="ignore")
    pv=read(base/"pca_variance.tsv").query("view == 'raw_blind_VST'").rename(columns={"fraction":"variance_fraction"})
    write(pca,f1/"reference/E1_pca.tsv.gz");write(pv,f1/"reference/E1_pca_variance.tsv")
    for original,display in [("centroid_trajectories.tsv","centroid_trajectories.tsv"),("subcluster_summary.tsv","subcluster_summary_with_stability.tsv")]:
        transfer(run/"fate"/original,f1/"fate"/display)
    fates=read(run/"fate/gene_fates.tsv.gz")
    fate_summaries=[]
    for mod, group in fates.groupby("module"):
        evaluable=group.fate.ne("Not_evaluable")
        conserved=group.fate.eq("Conserved")
        low=group.dof_membership.lt(0.5);high=group.dof_membership.ge(0.5)
        fate_summaries.append(dict(module=mod.removeprefix("WT_"),n_core=len(group),
            conserved_high=(conserved&high).sum(),conserved_low=(conserved&low).sum(),
            nonconserved_high=(evaluable&~conserved&high).sum(),nonconserved_low=(evaluable&~conserved&low).sum(),
            not_evaluable=(~evaluable).sum()))
    write(pd.DataFrame(fate_summaries),f1/"fate_label_audit/module_audit_summary.tsv")
    transfer(run/"go/main_terms.tsv",f1/"go/main_terms.tsv")
    reg=memberships(run)
    core=reg[reg.core]
    pm=pd.concat([read(run/"mash_single"/n) for n in ("regular_dof_only.tsv.gz","regular_dof_only_late_exact.tsv.gz")],ignore_index=True)
    post=pm.merge(core[["gene","hard_module"]],on="gene",validate="many_to_one")
    if post.duplicated(["gene","contrast"]).any():raise ValueError("Duplicated posterior contrast")
    write(post.groupby(["hard_module","contrast"]).posterior_mean.median().reset_index(),f1/"model/module_medians.tsv")
    late=post[post.contrast.eq("I_WINDOW_late")]
    metrics=[]
    for m,g in core.groupby("hard_module"):
        d=late[late.hard_module==m]
        metrics.append(dict(module=m,n_core=len(g),n_model=len(d),negative=d.p_negative.ge(.95).sum(),
                            positive=d.p_positive.ge(.95).sum(),median=d.posterior_mean.median()))
    write(pd.DataFrame(metrics),f1/"model/module_support.tsv")
    labels=read(run/"parameters/phosphate_labels.tsv")
    rows=labels.merge(reg[reg.any_direct_DEG],on="gene",validate="one_to_one")
    rows["module_class"]=rows.hard_module.fillna("MO")
    write(rows,f1/"phosphate/plot_rows.tsv")
    expr=read(base/"normalized_counts.tsv.gz").set_index("gene").reindex(rows.gene)
    sm=read(base/"samples.tsv")
    values=[]
    for (gt,h),s in sm.groupby(["genotype","hour"]):
        x=np.log2(expr[s["sample"]]+1).mean(axis=1)
        values.append(x.rename("mean_log2_count_plus1").reset_index().assign(genotype=gt,hour=h))
    expr=pd.concat(values);values=expr.groupby("gene").mean_log2_count_plus1
    expr["shared_z"]=(expr.mean_log2_count_plus1-values.transform("mean"))/values.transform("std")
    write(expr,f1/"phosphate/plot_expression.tsv.gz")
    effects=bgi(run,"dof")
    write(effects[effects.gene.isin(rows.gene)].assign(display_lfc=lambda d:d.log2FoldChange),f1/"phosphate/plot_effects.tsv.gz")
    for name in ("Figure2A_labeled_plot_data.tsv","Figure2C_all_C9_quadrant_counts.tsv","Figure2C_quadrant_totals.tsv","late_I_complete_cohort.tsv","late_I_complete_effects.tsv.gz","four_anchor_effects.tsv"):
        transfer(run/"joint/data"/name,out/"figure2/data"/name)
    f3=out/"figure3"
    reg=read(run/"joint/data/prior_registry.tsv")
    reg=reg.merge(read(run/"parameters/prior_labels.tsv")[["gene","reference_status"]],on="gene",validate="one_to_one")
    write(reg,f3/"inputs/prior_current_registry.tsv")
    focal={v:i for i,v in enumerate(["CrPTC1","CrPTB7","CrPTB2","CrPHO1"])}
    visible=reg[reg.any_direct_DEG.eq(True)].copy()
    visible["focal"]=visible.label.isin(focal);visible["focal_order"]=visible.label.map(focal).fillna(99)
    write(visible.sort_values(["focal_order","module","label"]),f3/"data/figure_rows.tsv")
    paired=read(run/"joint/inputs/paired_effects.tsv.gz")
    write(paired[paired.gene.isin(reg.gene)],f3/"inputs/prior_effects.tsv.gz")
    transfer(run/"joint/data/prior_response_edges.tsv",f3/"inputs/prior_response_edges.tsv")
    transfer(run/"joint/data/gene_module_annotations.tsv.gz",f3/"inputs/current_gene_modules.tsv.gz")
    for name in ("display_nodes.tsv","display_edges.tsv.gz"):
        transfer(run/"network"/name,f3/"data/network"/name)
    for name in ("prior_posteriors.tsv","prior_joint_probabilities.tsv"):
        transfer(run/"mash_window"/name,f3/"data/model"/name)
    # This sequence-only layer can also be regenerated using motifs.py.
    if sites is None:
        sites=REPO/"data/figures/figure3/inputs/promoter_exact_sites.tsv"
    transfer(sites,f3/"inputs/promoter_exact_sites.tsv")
    print("Main figure sources:",out)

