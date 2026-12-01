"""Translate Wald output to the discovery, comparison and empirical-Bayes inputs."""
from pathlib import Path
import numpy as np
import pandas as pd
from inputs import HOURS, PROJECTS, VARIANTS, read, write

BIO = {"B","G","I","G_WINDOW","I_WINDOW"}

def bgi(run,project):
    base=run/"models"/VARIANTS[project]
    fields=["gene","entity","kind","time","log2FoldChange","coefficient_lfc","lfcSE","q_family","testable","detected","any_active_cell_zero","all_active_cells_zero"]
    data=read(base/"wald.tsv.gz", usecols=fields, dtype={"time":str})
    data=data.loc[data.entity.eq(project)&data.kind.isin(BIO)].copy()
    data["contrast"]=data.kind+"_"+data.time
    if data.duplicated(["gene","contrast"]).any():raise ValueError("Duplicate locus/contrast")
    return data

def cluster_input(run):
    z=bgi(run,"dof")
    selected=set(z.loc[z.kind.isin(["B","G"]) & z.detected,"gene"])
    audit=read(run/"reference/selection_audit.tsv.gz")
    # The WT reference model can filter genes before fitting. Preserve every mutant DEG in MO.
    complete=pd.DataFrame({"gene":read(run/"counts/dof_fragments.tsv.gz",usecols=["gene"]).gene})
    audit=complete.merge(audit,how="left",on="gene",validate="one_to_one")
    audit["any_direct_DEG"]=audit.gene.isin(selected)
    dynamic=audit.retained.eq(True)
    audit["new_status"]=np.select([audit.any_direct_DEG & dynamic,audit.any_direct_DEG],["Mfuzz_input","MO"],default="not_in_DEG_scope")
    write(audit,run/"reference/gene_universe.tsv.gz")
    wt=read(run/"reference/WTstandardized_all.tsv.gz")
    use=audit.loc[audit.new_status.eq("Mfuzz_input"),"gene"]
    matrix=wt[wt.gene.isin(use)]
    if len(matrix)!=len(use):raise ValueError("Missing WT standardized profiles")
    write(matrix,run/"reference/WT_standardized_input.tsv.gz")

def memberships(run):
    reg=read(run/"reference/gene_universe.tsv.gz",usecols=["gene","any_direct_DEG","new_status"])
    fit=read(run/"clusters/C9_assignments.tsv.gz")
    reg=reg.merge(fit,on="gene",how="left",validate="one_to_one")
    reg["core"]=reg.core.eq(True)
    reg.loc[reg.new_status=="MO","display_module"]="MO"
    reg.loc[reg.new_status=="not_in_DEG_scope","display_module"]="Outside"
    return reg

def paired(run):
    keys=["gene","contrast"]
    frames=[]
    for project in PROJECTS:
        d=bgi(run,project)
        d["state"]=np.select([~d.testable,~d.detected,d.log2FoldChange>0],["NA","ND","UP"],default="DOWN")
        cols=["log2FoldChange","lfcSE","q_family","testable","detected","state","all_active_cells_zero","any_active_cell_zero"]
        frames.append(d[keys+cols].rename(columns={col:f"{col}_{project}" for col in cols}))
    out=frames[0].merge(frames[1],how="outer",on=keys,validate="one_to_one")
    for e in PROJECTS:
        for c in ("testable","detected"):
            out[c+"_"+e]=out[c+"_"+e].eq(True)
        out["state_"+e]=out["state_"+e].fillna("NA")
    out["comparable"]=out.testable_dof & out.testable_psr1
    return out

def prepare_joint(run):
    import shutil
    reg=memberships(run)
    dest=run/"joint/inputs"
    write(reg,dest/"C9_gene_registry.tsv.gz")
    write(paired(run),dest/"paired_effects.tsv.gz")
    shutil.copyfile(run/"parameters/phosphate_labels.tsv",dest/"phosphate_labels.tsv")
    for name in ("metadata","data","gene_lists"):
        (run/"joint"/name).mkdir(exist_ok=True)
    for module,group in reg.loc[reg.core].groupby("hard_module"):
        target=run/"go_foregrounds"/(module+".txt")
        target.parent.mkdir(exist_ok=True)
        target.write_text("".join(g+"\n" for g in sorted(group.gene)),encoding="utf-8")

def signed_network(run):
    registry=read(run/"parameters/phosphate.tsv").rename(columns={"prior_symbol":"symbol"})
    ann=read(run/"joint/data/gene_module_annotations.tsv.gz")
    registry=registry[["gene","symbol"]].merge(ann.drop(columns="label"),on="gene",how="left",validate="one_to_one")
    registry["label"]="Cr"+registry.symbol
    # Choose the displayed targets solely by the DOF matched-time gate.
    targets=registry.loc[registry.any_direct_DEG.eq(True),"gene"]
    data=read(run/"joint/inputs/paired_effects.tsv.gz")
    data=data[data.gene.isin(targets)&data.contrast.isin(["B_0","G_WINDOW_late","I_WINDOW_late"])]
    edges=[]
    for project in PROJECTS:
        d=data[data["detected_"+project]].copy()
        d=d.rename(columns={"gene":"target","q_family_"+project:"q","log2FoldChange_"+project:"effect"})
        d["source"]=project
        d["edge_type"]="mutation_associated_expression_effect"
        edges.append(d[["source","target","contrast","effect","q","edge_type"]])
    write(pd.concat(edges,ignore_index=True),run/"joint/data/prior_response_edges.tsv")
    write(registry,run/"joint/data/prior_registry.tsv")

def model_inputs(run):
    dest=run/"mash_inputs"
    for project,variant in VARIANTS.items():
        d=bgi(run,project)
        base=run/"models"/variant
        sm=read(base/"samples.tsv")
        norm=read(base/"normalized_counts.tsv.gz").set_index("gene")
        if project=="dof":
            direct=d[d.kind.isin(["B","G"])]
            wide=direct.pivot(index="gene",columns="time",values=["coefficient_lfc","lfcSE"])
            p=pd.DataFrame(index=wide.index)
            for h in HOURS:
                p[f"b_{h}"]=wide["coefficient_lfc"][str(h)]
                p[f"se_{h}"]=wide["lfcSE"][str(h)]
            s=p.filter(like="se_"); p["eligible"]=np.isfinite(p).all(axis=1)&s.gt(0).all(axis=1)
            cv=read(run/"parameters/gene_folds.tsv.gz").set_index("gene")
            p=p.join(cv,how="left",validate="one_to_one")
            if p.loc[p.eligible,"fold"].isna().any():raise ValueError("Missing preassigned homology block/fold")
            write(p.reset_index(),dest/"dof_effects.tsv.gz")
            nonzero=pd.concat([norm[g["sample"]].sum(axis=1)>0 for _,g in sm.groupby(["genotype","hour"])],axis=1)
            reg=pd.DataFrame({"all_zero_cells":(~nonzero).sum(axis=1),"gaussian_sensitivity_eligible":nonzero.all(axis=1)&p.eligible})
            write(reg.rename_axis("gene").reset_index(),dest/"count_regularity.tsv.gz")
        keys={"B_0":"B","G_WINDOW_late":"GL","I_WINDOW_late":"IL"}
        w=d.loc[d.contrast.isin(keys)].copy()
        w["component"]=w.contrast.map(keys)
        cols=["log2FoldChange","lfcSE","q_family","testable"]
        t=w.pivot(index="gene",columns="component",values=cols)
        t.columns=["_".join(c) for c in t.columns]
        for col in t:
            if not col.startswith("testable_"):t[col]=pd.to_numeric(t[col])
        cells=pd.concat([norm[g["sample"]].sum(axis=1) for _,g in sm.loc[sm.hour.isin([0,12,24])].groupby(["genotype","hour"])],axis=1)
        t["any_window_cell_zero"]=cells.eq(0).any(axis=1)
        t["minimum_window_cell_total"]=cells.min(axis=1)
        t["beta_converged"]=read(base/"gene_diagnostics.tsv.gz").set_index("gene").betaConv
        t["sampling_cov_B_GL"]=(t.lfcSE_B**2+t.lfcSE_GL**2-t.lfcSE_IL**2)/2
        t["sampling_cor_B_GL"]=t.sampling_cov_B_GL/(t.lfcSE_B*t.lfcSE_GL)
        t["coefficient_identity_error"]=(t.log2FoldChange_GL-t.log2FoldChange_B-t.log2FoldChange_IL).abs()
        se=t.filter(like="lfcSE_")
        t["eligible"]=(np.isfinite(t.filter(like="log2FoldChange_")).all(axis=1)&np.isfinite(se).all(axis=1)&se.gt(0).all(axis=1)&t.filter(like="testable_").eq(True).all(axis=1)&~t.any_window_cell_zero&t.beta_converged.eq(True)&t.sampling_cor_B_GL.abs().lt(1-1e-9)&t.coefficient_identity_error.lt(1e-7))
        t.loc[t.index.isin(["Cre12.g521150","Cre12.g495100"]),"eligible"]=False
        write(t.reset_index(),dest/f"{project}_window_effects.tsv.gz")

