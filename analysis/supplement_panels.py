"""Build supplemental figure source tables from the manuscript refit."""
from itertools import product
import json
from statistics import NormalDist

import numpy as np
import pandas as pd

from inputs import VARIANTS, read, write
from derive import bgi, memberships
from panel_data import transfer
from network_diagnostics import networks, phosphate

PROJECTS = ("dof", "psr1")
FOCALS = ("CrPTC1","CrPTB7","CrPTB2","CrPHO1")


def module_diagnostics(run, dest):
    cl=run/"clusters"
    mb=run/"membership"
    for src, out in [
        (cl/"C_selection_diagnostics.tsv","C_selection_diagnostics.tsv"),
        (cl/"C9_assignments.tsv.gz","C9_assignments.tsv.gz"),
        (cl/"centers.tsv","C9_centers.tsv"),
        (cl/"culture_module_stability.tsv","WT_conditional_module_stability.tsv"),
        (run/"reference/WT_standardized_input.tsv.gz","WT_standardized.tsv.gz"),
        (run/"fate/c_selection.tsv","fate_local_k_selection.tsv"),
        (run/"go/all_returned_terms.tsv","go/all_returned_terms.tsv"),
        (run/"mash_validation/filtered_cross_validation.tsv","model_validation/filtered_cross_validation.tsv"),
        (run/"mash_single/windows/window_module_summary.tsv","model/window_module_summary.tsv"),
        (run/"figures/figure1/data/model/module_support.tsv","module_summary.tsv"),
    ]:
        transfer(src,dest/out)
    for file in ("core_coverage_and_stability","WT_module_stability","membership_band_stability","module_posterior_sensitivity","fate_threshold_sensitivity"):
        transfer(mb/"summary"/(file+".tsv"),dest/"sensitivity"/(file+".tsv"))
    for file in ("ddtw_grid.tsv.gz","ddtw_paths.tsv.gz","ddtw_example_local_costs.tsv.gz"):
        transfer(run/"ddtw_diagnostics"/file,dest/file)
    transfer(run/"ddtw_diagnostics/ddtw_reconstruction.json",dest.parent/"metadata/ddtw_reconstruction.json")
    overlap=read(cl/"C6_C9_gene_comparison.tsv.gz").groupby(["C6_module","C9_module"]).size()
    write(overlap.rename("n").reset_index(),dest/"C6_C9_overlap_counts.tsv")
    for source, target in (("fate_curves.tsv","fate_centroid_curves_mu04.tsv"),("fate_subclusters.tsv","fate_subclusters_mu04.tsv")):
        write(read(mb/source).query("threshold == 0.4"),dest/target)
    resamples=read(mb/"fate_resamples.tsv.gz").query("threshold == 0.4")
    repeat=resamples.groupby(["module","resample"],as_index=False).agg(exact_agreement=("exact_agreement","mean"),
        binary_agreement=("binary_agreement","mean"),evaluable_fraction=("evaluable","mean"),n=("gene","size"))
    write(repeat,dest/"fate_culture_agreement_replicates.tsv")
    priors = run/"mash_single"
    adaptive=read(priors/"regular_dof_only_late_exact.tsv.gz")
    fixed=read(priors/"regular_dof_only_fixed_late_exact.tsv.gz")
    pairs=adaptive.merge(fixed,on="gene",suffixes=("_adaptive","_fixed"),validate="one_to_one")
    core=read(cl/"C9_assignments.tsv.gz").query("core")[["gene","hard_module"]]
    write(pairs.merge(core,on="gene",validate="one_to_one"),dest/"model/adaptive_fixed_late_comparison.tsv.gz")


def expression_evidence(run,dest):
    ledger=memberships(run)
    identifiers=read(run/"parameters/gene_identities.tsv.gz")
    sample=read(run/"models/dof_fragments/samples.tsv")
    norm=read(run/"models/dof_fragments/normalized_counts.tsv.gz").set_index("gene")
    effects=bgi(run,"dof")
    prior=read(run/"parameters/phosphate.tsv").sort_values(["family_order","sort_symbol","gene"])
    # Apply the same direct-DEG union to the full TF registry as to the prior genes.
    tf=identifiers.loc[identifiers.is_tf].merge(ledger.loc[ledger.any_direct_DEG],on="gene",validate="one_to_one")
    tf=tf.merge(prior[["gene","family"]],on="gene",how="left",validate="one_to_one")
    tf["phosphate_prior"]=tf.gene.isin(prior.gene)
    tf["module_class"]=tf.hard_module.fillna("MO")
    tf["group"]=tf.module_class
    tf["row_type"]="gene"
    tf["display_label"]=tf.symbol.fillna(tf.gene)
    write(tf,dest/"tf/plot_rows.tsv")
    names=prior.rename(columns={"prior_symbol":"Symbol"}).merge(ledger,on="gene",how="left",validate="one_to_one")
    names["Cr_symbol"]="Cr"+names.Symbol
    names["Gene"]=names.gene+"_4532.v6.1"
    names["in_Figure1F"]=names.any_direct_DEG.eq(True)
    names["in_fragment_model"]=names.gene.isin(norm.index)
    names["module_on_page"]=names.display_module.where(names.in_Figure1F,"-")
    names["row_status"]=np.select([~names.in_fragment_model,~names.in_Figure1F,names.new_status.eq("MO"),names.core.eq(True)],
        ["ID_absent_from_model","no_matched_time_DEG","MO","core"],default="noncore")
    write(names,dest/"phosphate_all/genes.tsv")
    for folder, ids in (("tf",tf.gene),("phosphate_all",names.gene)):
        expr=norm.reindex(ids)
        cells=[]
        for (genotype,hour),group in sample.groupby(["genotype","hour"]):
            mean=np.log2(1+expr[group["sample"]]).mean(axis=1)
            cells.append(mean.rename("mean_log2_count_plus1").reset_index().assign(genotype=genotype,hour=hour))
        expression=pd.concat(cells,ignore_index=True)
        grouped=expression.groupby("gene").mean_log2_count_plus1
        expression["shared_z"]=(expression.mean_log2_count_plus1-grouped.transform("mean"))/grouped.transform("std").replace(0,np.nan)
        write(expression,dest/folder/("plot_expression.tsv.gz" if folder=="tf" else "expression.tsv.gz"))
        contrasts=effects[["kind","time","contrast"]].drop_duplicates()
        index=pd.DataFrame({"gene":ids}).merge(contrasts,how="cross")
        hits=index.merge(effects,on=["gene","kind","time","contrast"],how="left",validate="one_to_one")
        hits["testable"]=hits.testable.eq(True)
        hits["detected"]=hits.detected.eq(True)
        hits["plot_effect"]=hits.log2FoldChange.where(hits.testable)
        hits["display_lfc"]=hits.plot_effect
        write(hits,dest/folder/("plot_effects.tsv.gz" if folder=="tf" else "effects.tsv.gz"))


def candidate_intervals(run,dest):
    p=read(run/"mash_window/four_candidate_posteriors.tsv")
    observed=read(run/"joint/data/four_anchor_effects.tsv")
    keys={"B":"B_0","GL":"G_WINDOW_late","IL":"I_WINDOW_late"}
    values=[]
    z=NormalDist().inv_cdf(.975)
    for row in p.itertuples(index=False):
        ref=observed[(observed.label==row.label)&(observed.contrast==keys[row.contrast])].iloc[0]
        g=row.entity
        b,s=ref["log2FoldChange_"+g],ref["lfcSE_"+g]
        focus=("B" if row.label in FOCALS[:2] else "IL")==row.contrast
        values.append({**row._asdict(),"project":g,"unshrunk_log2":b,"lfcSE":s,"wald_lo":b-z*s,"wald_hi":b+z*s,
                       "q_family":ref["q_family_"+g],"detected":ref["detected_"+g],"focus":focus})
    rows=pd.DataFrame(values)
    write(rows[rows.focus & rows.variant.eq("adaptive")],dest/"S16A_selected_intervals.tsv")
    joined=read(run/"mash_window/prior_joint_probabilities.tsv")
    cells=[]
    for gene,variant,criterion in product(FOCALS[2:],("canonical","adaptive"),("Sign","Size")):
        sel=rows[(rows.label==gene)&(rows.variant==variant)&(rows.contrast=="IL")].set_index("project")
        key="negative" if criterion=="Sign" else "negative_margin"
        d,s=sel.loc["dof","p_"+key],sel.loc["psr1","p_"+key]
        row=joined[(joined.label==gene)&(joined.variant==variant)&(joined.contrast=="IL")].iloc[0]
        joint=row["both_"+key]
        np.testing.assert_allclose(d*s,joint,atol=1e-12)
        cells.append(dict(gene=row.gene,label=gene,contrast="IL",variant=variant,criterion=criterion,
            threshold=0 if criterion=="Sign" else -np.log2(1.5),marginal_dof=d,marginal_psr1=s,joint_probability=joint))
    write(pd.DataFrame(cells),dest/"S16B_joint_probabilities.tsv")


def export(run):
    from cross_project_diagnostics import cross_project, controls, time_modules
    dest=run/"figures/supp/data"
    dest.mkdir(parents=True,exist_ok=True)
    module_diagnostics(run,dest)
    expression_evidence(run,dest)
    paired=read(run/"joint/inputs/paired_effects.tsv.gz")
    write(paired[["gene","contrast","comparable","log2FoldChange_dof","log2FoldChange_psr1"]],dest.parent/"inputs/cross_project/paired_effects.tsv.gz")
    wald={}
    for project in PROJECTS:
        wald[project]=read(run/"models"/VARIANTS[project]/"wald.tsv.gz",
            usecols=["gene","kind","time","entity","log2FoldChange","lfcSE","q_family","detected","testable"])
    controls(run,dest/"control_context",wald)
    cross_project(run,dest/"cross_project",paired,wald)
    time_modules(run,dest/"time_modules",paired)
    ndir=run/"figures/s14_s15/data";ndir.mkdir(parents=True,exist_ok=True)
    result={"network":networks(run,ndir),"prior":phosphate(run,ndir)}
    (ndir/"analysis_scopes.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    candidate_intervals(run,run/"figures/s16/data")
    # S17 depends on the external sequence scans. It has a separate entry point.
    print("Exported refitted supplemental figure tables for S1–S16.")

