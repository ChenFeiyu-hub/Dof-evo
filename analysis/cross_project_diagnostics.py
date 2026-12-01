"""Rebuild wild-type QC, fit sensitivity and module counts for S10–S13."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from derive import memberships
from inputs import REPO, read, write

PROJECTS = {"dof": "Crdof", "psr1": "Crpsr1"}
WINDOWS = ["B_0", "G_WINDOW_early", "G_WINDOW_late", "I_WINDOW_early", "I_WINDOW_late"]
TIMEPOINTS = [f"{kind}_{hour}" for kind in ("G", "I") for hour in (3, 6, 12, 24)]
MODULES = [f"M{n:02d}" for n in range(1, 10)]


def percent(k, n):
    return 100 * k / n if n else np.nan


def controls(run, dest, wald):
    directory = run / "controls_QC"
    pca = read(directory / "PCA_same_axes.tsv")
    write(pca.loc[pca["view"].eq("raw_common_VST"), ["sample","project","hour","replicate","PC1","PC2"]], dest / "PCA_coordinates.tsv")
    write(read(directory / "pca_variance.tsv"), dest / "PCA_variance.tsv")
    groups = []
    for project, wt in (("dof", "WT"), ("psr1", "C30")):
        fit = wald[project]
        part = fit.loc[fit.entity.eq(wt) & fit.kind.eq("T_WINDOW") & fit.testable, ["gene","time","log2FoldChange","lfcSE"]]
        groups.append(part.rename(columns={field:field+"_"+wt for field in ("log2FoldChange","lfcSE")}))
    effects = groups[0].merge(groups[1], on=["gene","time"], validate="one_to_one")
    write(effects, dest / "WT_C30_window_effects.tsv.gz")
    summary = []
    for window, group in effects.groupby("time"):
        a, b = group.log2FoldChange_WT, group.log2FoldChange_C30
        summary.append(dict(window=window,n_common=len(group),rho=spearmanr(a,b).statistic,
            WT_median_abs=a.abs().median(),C30_median_abs=b.abs().median(),
            WT_median_SE=group.lfcSE_WT.median(),C30_median_SE=group.lfcSE_C30.median(),
            outside_plot=(a.abs().gt(6)|b.abs().gt(6)).sum()))
    write(pd.DataFrame(summary), dest / "WT_C30_window_summary.tsv")
    model = run / "models/psr1_source"
    samples = read(model / "samples.tsv").set_index("sample").sort_index()
    qc = read(REPO / "data/figures/supp/data/control_context/library_QC.tsv").set_index("sample").sort_index()
    pd.testing.assert_frame_equal(samples[["genotype","hour","header_source"]],qc[["genotype","hour","header_source"]])
    write(qc.reset_index(), dest / "library_QC.tsv")
    pairs = read(model / "replicate_correlations.tsv").query("view == 'raw_blind_VST'").copy()
    first, second = (pairs[col].map(samples.header_source) for col in ("sample1","sample2"))
    pairs["pair_source"] = np.where(first.eq(second),"same source","different sources")
    pairs["genotype"] = pairs.sample1.map(samples.genotype)
    pairs["hour"] = pairs.sample1.map(samples.hour)
    write(pairs, dest / "within_cell_correlations.tsv")


def fit_sensitivity(run, primary):
    cols = ["gene","kind","time","entity","testable","log2FoldChange","lfcSE","q_family"]
    fits = {"source":primary}
    for name, directory in (("no_header","psr1_unadjusted"),("E_only","psr1_E_only")):
        fits[name] = read(run / "models" / directory / "wald.tsv.gz", usecols=cols)
    for name, frame in fits.items():
        part = frame.loc[frame.entity.eq("psr1") & frame.testable].copy()
        part["contrast"] = part.kind + "_" + part.time.astype(str)
        fits[name] = part.loc[part.contrast.isin(WINDOWS)].set_index(["contrast","gene"]).sort_index()
    common = fits["source"].index
    for frame in fits.values():
        common = common.intersection(frame.index)
    fits = {name:frame.loc[common] for name,frame in fits.items()}
    records = []
    for contrast in WINDOWS:
        base = fits["source"].loc[contrast]
        for name, frame in fits.items():
            other = frame.loc[contrast]
            a, b = base.q_family.lt(.05), other.q_family.lt(.05)
            same = np.sign(base.log2FoldChange).eq(np.sign(other.log2FoldChange))
            records.append(dict(contrast=contrast,model=name,n=len(base),primary_detected=a.sum(),sensitivity_detected=b.sum(),
                retained_same_direction=(a&b&same).sum(),both_significant_opposite=(a&b&~same).sum(),
                newly_detected=(b&~a).sum(),rho=spearmanr(base.log2FoldChange,other.log2FoldChange).statistic,
                median_SE_ratio=(other.lfcSE/base.lfcSE).median()))
    return pd.DataFrame(records)


def cross_project(run, dest, paired, wald):
    ann = memberships(run)
    in_c9 = set(ann.loc[ann.new_status.eq("Mfuzz_input"),"gene"])
    core = set(ann.loc[ann.core,"gene"])
    metrics, precision, selection = [], [], []
    for contrast, group in paired.loc[paired.comparable].groupby("contrast"):
        x,y = group.log2FoldChange_dof,group.log2FoldChange_psr1
        a,b = group.detected_dof,group.detected_psr1
        joint = a&b
        nz = x.ne(0)&y.ne(0)
        concord = np.sign(x).eq(np.sign(y))
        pp,nn,pn,npp = [(joint&s1&s2).sum() for s1,s2 in ((x.gt(0),y.gt(0)),(x.lt(0),y.lt(0)),(x.gt(0),y.lt(0)),(x.lt(0),y.gt(0)))]
        metrics.append(dict(contrast=contrast,n_common=len(group),dof_detected=a.sum(),psr1_detected=b.sum(),
            joint_detected=joint.sum(),both_positive=pp,both_negative=nn,dof_pos_psr_neg=pn,dof_neg_psr_pos=npp,
            same_sign=pp+nn,opposite_sign=pn+npp,rho_all_common=spearmanr(x,y).statistic,
            outside_display_axes=(x.abs().gt(6)|y.abs().gt(6)).sum(),all_nonzero_pairs=nz.sum(),
            same_direction_all_nonzero=(nz&concord).sum(),same_pct_joint=percent(pp+nn,joint.sum())))
        for project in PROJECTS:
            beta,se,det = (group[prefix+"_"+project] for prefix in ("log2FoldChange","lfcSE","detected"))
            precision.append(dict(contrast=contrast,entity=project,n_common=len(group),median_absolute_LFC=beta.abs().median(),
                median_SE=se.median(),median_abs_z=(beta.abs()/se).median(),negative=(det&beta.lt(0)).sum(),
                positive=(det&beta.gt(0)).sum(),detected=det.sum(),pct_detected=100*det.mean()))
            if contrast in WINDOWS:
                for name, genes in (("All common",set(group.gene)),("C9 input",in_c9),("C9 core",core),("Outside C9",set(group.gene)-in_c9)):
                    mask = group.gene.isin(genes)
                    selection.append(dict(contrast=contrast,scope=name,entity=project,n=mask.sum(),detected=det[mask].sum(),
                        detected_pct=100*det[mask].mean(),median_abs_effect=beta[mask].abs().median()))
    write(pd.DataFrame(metrics),dest/"S12_concordance_13.tsv")
    write(pd.DataFrame(precision),dest/"S11_effect_precision.tsv")
    write(pd.DataFrame(selection),dest/"S11_selection_context.tsv")
    write(fit_sensitivity(run,wald["psr1"]),dest/"S11_three_fit_common.tsv")
    own = pd.concat([frame.loc[frame.kind.eq("T_WINDOW") & frame.testable] for frame in wald.values()])
    own = own.loc[own.groupby(["gene","time"]).entity.transform("nunique").eq(4)]
    rows = []
    for (window,entity), group in own.groupby(["time","entity"]):
        calls = group.log2FoldChange.where(group.detected,0)
        rows.append(dict(window=window,contrast="T_WINDOW_"+window,entity=("crdof" if entity=="dof" else entity),
            n_common=len(group),n_negative=calls.lt(0).sum(),n_positive=calls.gt(0).sum(),
            detected=calls.ne(0).sum(),pct_detected=100*calls.ne(0).mean()))
    write(pd.DataFrame(rows),dest/"S11_within_genotype_time.tsv")


def time_modules(run, dest, paired):
    ledger = memberships(run)
    ledger["module_bin"] = ledger.display_module.mask(ledger.new_status.eq("Mfuzz_input") & ~ledger.core,"Noncore")
    sizes = ledger.module_bin.value_counts()
    point = paired.loc[paired.contrast.isin(TIMEPOINTS)].merge(ledger[["gene","module_bin"]],how="left",on="gene",validate="many_to_one")
    if point.module_bin.isna().any():
        raise ValueError("Time-point comparisons contain an unregistered locus")
    margins, joints = [], []
    for contrast, group in point.groupby("contrast"):
        kind,hour = contrast.split("_")
        all_joint = (group.comparable & group.detected_dof & group.detected_psr1).sum()
        for name in MODULES+["MO","Noncore","Outside"]:
            before = group.loc[group.module_bin.eq(name)]
            usable = before.loc[before.comparable]
            shared = usable.loc[usable.detected_dof & usable.detected_psr1]
            down, up = shared.state_dof.eq("DOWN"), shared.state_psr1.eq("UP")
            joint = dict(contrast=contrast,kind=kind,hour=int(hour),group=name,n_common=len(usable),joint_n=len(shared),
                both_negative=(down&~up).sum(),both_positive=(~down&up).sum(),dof_negative_psr1_positive=(down&up).sum(),
                dof_positive_psr1_negative=(~down&~up).sum(),all_joint=all_joint,
                pct_of_joint=percent(len(shared),all_joint),pct_of_bin=percent(len(shared),len(usable)))
            joints.append(joint)
            if name in MODULES or name=="MO":
                for project,label in PROJECTS.items():
                    state = usable["state_"+project]
                    nneg,npos = state.eq("DOWN").sum(),state.eq("UP").sum()
                    margins.append(dict(module=name,kind=kind,hour=int(hour),contrast=contrast,genotype=label,N_fixed=sizes[name],
                        n_testable_project=before["testable_"+project].sum(),n_common=len(usable),n_not_common=sizes[name]-len(usable),
                        negative=nneg,positive=npos,not_detected=state.eq("ND").sum(),negative_pct=percent(nneg,len(usable)),
                        positive_pct=percent(npos,len(usable)),detected_pct=percent(nneg+npos,len(usable))))
    write(pd.DataFrame(margins),dest/"S13_module_timepoint_counts.tsv")
    write(pd.DataFrame(joints),dest/"S13_joint_module_counts.tsv")

