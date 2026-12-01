"""Within-species associations between patristic and six-stress response distances."""
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, rankdata, spearmanr
from stress_traits import DISPLAY_ORDER, summarize, tip_key

LINEAGES = ("At","Os")
CLADE_NODES = {"A":"N003","B":"N030"}


@dataclass
class Profiles:
    peaks: pd.DataFrame
    calls: pd.DataFrame

    @classmethod
    def complete(cls, summary, species):
        sub = summary[summary.Species.eq(species)]
        peaks = sub.pivot(index="GeneKey",columns="Stress",values="signed_max_abs_LFC").reindex(columns=DISPLAY_ORDER).dropna().sort_index()
        calls = sub.pivot(index="GeneKey",columns="Stress",values="state").reindex(index=peaks.index,columns=DISPLAY_ORDER)
        if calls.isna().any().any():
            raise ValueError("Complete effects and complete call matrices differ")
        return cls(peaks,calls)

    def distances(self, genes, metric="continuous", stresses=DISPLAY_ORDER, winsor=None, draw=None):
        if metric=="binary":
            x = self.calls.loc[genes,list(stresses)].to_numpy()
            return np.mean(x[:,None,:]!=x[None,:,:],axis=2)
        reference = (self.peaks if draw is None else draw).loc[:,list(stresses)].copy()
        if metric=="significant_effect":
            reference = reference.where(self.calls.eq(1),0.)
        if winsor is not None:
            reference = reference.clip(-winsor,winsor)
        # All complete genes of the species determine the scale, including for clade and leave-one-gene analyses.
        sd = reference.std(axis=0,ddof=1)
        scaled = (reference-reference.mean(axis=0))/sd.where(sd.gt(1e-9),1.)
        x = scaled.loc[genes].to_numpy()
        return np.sqrt(np.mean((x[:,None,:]-x[None,:,:])**2,axis=2))


def rho(phy, fun):
    i,j = np.triu_indices(len(phy),1)
    if len(i)<3 or np.ptp(phy[i,j])==0 or np.ptp(fun[i,j])==0:
        return np.nan
    return float(spearmanr(phy[i,j],fun[i,j]).statistic)


class RankedPairs:
    """A gene permutation reorders the same multiset of pair distances, including ties."""
    def __init__(self, phy, fun):
        self.n = len(phy)
        self.i,self.j = np.triu_indices(self.n,1)
        self.observed = rho(phy,fun)
        self.x = rankdata(phy[self.i,self.j])
        self.x -= self.x.mean()
        self.x /= np.linalg.norm(self.x)+1e-30
        ranks = rankdata(fun[self.i,self.j])
        ranks -= ranks.mean()
        ranks /= np.linalg.norm(ranks)+1e-30
        self.functional = np.zeros_like(fun,dtype=float)
        self.functional[self.i,self.j] = self.functional[self.j,self.i] = ranks

    def draw(self, rng):
        perm = rng.permutation(self.n)
        return self.x @ self.functional[perm[self.i],perm[self.j]]


def test(pairs, repeats, seed):
    observed = np.mean([p.observed for p in pairs])
    if not np.isfinite(observed):
        return dict(Spearman_rho=np.nan,Permutation_P_two_sided=np.nan,Null_center=np.nan,Null_q025=np.nan,Null_q975=np.nan),[]
    rng = np.random.default_rng(seed)
    null = np.array([sum(p.draw(rng) for p in pairs)/len(pairs) for _ in range(repeats)])
    center = null.mean()
    # The author's two-sided test measures distance from the empirical null mean.
    pvalue = (1+np.count_nonzero(abs(null-center)>=abs(observed-center)))/(repeats+1)
    return dict(Spearman_rho=observed,Permutation_P_two_sided=pvalue,Null_center=center,
                Null_q025=np.quantile(null,.025),Null_q975=np.quantile(null,.975)),null


def run(tree, distances, data, summary, out, repeats, draws, seed, previous=None):
    original = distances.rename(index=tip_key,columns=tip_key)
    sets = {s:Profiles.complete(summary,s) for s in LINEAGES}
    anomaly = data.log2FoldChange.eq(0) & data.padj.eq(0)
    alternate = summarize(data.loc[~anomaly]) if anomaly.any() else summary
    qc_profiles = {s:Profiles.complete(alternate,s) for s in LINEAGES}
    clades = {group:tree.members(uid) for group,uid in CLADE_NODES.items()}
    def select(profiles,clade):
        return [k for k in profiles.peaks.index if clade=="All" or k in clades[clade]]
    def dphy(genes):
        return original.loc[genes,genes].to_numpy()
    membership = []
    tested = summary.groupby("GeneKey").size()
    for tip in tree.original.get_terminals():
        key = tip_key(tip.name)
        group = next((n for n,genes in clades.items() if key in genes),"outgroup")
        membership.append(dict(GeneKey=key,Species=key.split(":")[0],TipName=tip.name,Clade=group,
                               Complete6=int(tested.get(key,0)==6),N_tested_stresses=tested.get(key,0)))
    rows,scatter,nullrows,cache = [],[],[],{}
    for species,profiles in sets.items():
        for clade in ("All","A","B"):
            keys = select(profiles,clade)
            phy = dphy(keys)
            for metric in ("continuous","binary"):
                fun = profiles.distances(keys,metric)
                scope = species+"."+clade
                pairs = RankedPairs(phy,fun)
                metrics,null = test([pairs],repeats,seed+len(rows)*13)
                idx = np.triu_indices(len(keys),1)
                rows.append(dict(Scope=scope,Species=species,Clade=clade,Metric=metric,N_genes=len(keys),
                    N_pairs=len(idx[0]),**metrics,Permutations=repeats))
                cache[species,clade,metric] = pairs
                nullrows.append(pd.DataFrame(dict(Scope=scope,Metric=metric,Null_rho=null)))
                scatter.extend(dict(Scope=scope,Metric=metric,Gene_1=keys[i],Gene_2=keys[j],Phylo_distance=phy[i,j],
                                    Functional_distance=fun[i,j]) for i,j in zip(*idx))
    combined = []
    for clade in ("A","B"):
        for metric in ("continuous","binary"):
            scope = "Clade "+clade+" (species-balanced)"
            pairs = [cache[sp,clade,metric] for sp in LINEAGES]
            metrics,null = test(pairs,repeats,seed+int(clade=="B")*11+int(metric=="binary"))
            combined.append(dict(Scope=scope,Species="At+Os",Clade=clade,Metric=metric,N_genes=sum(p.n for p in pairs),
                N_pairs=sum(len(p.i) for p in pairs),**metrics,Permutations=repeats))
            nullrows.append(pd.DataFrame(dict(Scope=scope,Metric=metric,Null_rho=null)))
    # Only the four species-balanced, exploratory clade tests share this BH family.
    finite = [r for r in combined if np.isfinite(r["Permutation_P_two_sided"])]
    if finite:
        for r,q in zip(finite,false_discovery_control([r["Permutation_P_two_sided"] for r in finite],method="bh")):
            r["BH_q_across_4_clade_tests"] = q
    rows.extend(combined)
    sens,loo,times = [],[],[]
    valid = data.dropna(subset=["Stress","log2FoldChange","padj"])
    fc = {key:g.log2FoldChange.to_numpy() for key,g in valid.groupby(["GeneKey","Stress"])}
    for species,profiles in sets.items():
        for clade in ("All","A","B"):
            keys = select(profiles,clade)
            for label,prof,metric,options in (
                ("Original 6-stress RMS-z",profiles,"continuous",{}),
                ("Exclude anomalous Heat row",qc_profiles[species],"continuous",{}),
                ("Winsorized LFC ±3",profiles,"continuous",{"winsor":3}),
                ("Effect set to zero when nonsignificant",profiles,"significant_effect",{}),
                ("Binary response Hamming",profiles,"binary",{})):
                ids = select(prof,clade)
                if len(ids)>=3:
                    sens.append(dict(Species=species,Clade=clade,Sensitivity=label,N_genes=len(ids),
                        Spearman_rho=rho(dphy(ids),prof.distances(ids,metric,**options))))
            for s in DISPLAY_ORDER:
                stresses = [t for t in DISPLAY_ORDER if t!=s]
                sens.append(dict(Species=species,Clade=clade,Sensitivity="Remove "+s,N_genes=len(keys),
                    Spearman_rho=rho(dphy(keys),profiles.distances(keys,stresses=stresses))))
            for removed in keys:
                ids = [k for k in keys if k!=removed]
                loo.append(dict(Species=species,Clade=clade,Gene_removed=removed,N_genes=len(ids),
                    Spearman_rho=rho(dphy(ids),profiles.distances(ids))))
        rng = np.random.default_rng(seed+(10 if species=="Os" else 0))
        for rep in range(draws):
            ids = profiles.peaks.index
            sampled = pd.DataFrame([[rng.choice(fc[gene,s]) for s in DISPLAY_ORDER] for gene in ids],index=ids,columns=DISPLAY_ORDER)
            for clade in ("All","A","B"):
                keys = select(profiles,clade)
                times.append(dict(Species=species,Clade=clade,Iteration=rep+1,Spearman_rho=rho(dphy(keys),profiles.distances(keys,draw=sampled))))
    pd.concat(nullrows,ignore_index=True).to_csv(out/"distance_null_distributions.csv.gz",index=False)
    for name,records in (("distance_gene_clade_membership",membership),("distance_test_results",rows),("distance_pairwise_points",scatter),
        ("distance_sensitivity_results",sens),("distance_leave_one_gene_out",loo),("distance_one_timepoint_draws",times)):
        pd.DataFrame(records).to_csv(out/(name+".csv"),index=False)
    if previous:
        old = pd.read_csv(previous)
        old["Metric"] = old.Metric.str.lower()
        primary = pd.DataFrame(rows).query("Clade == 'All'")[["Species","Metric","Spearman_rho"]]
        match = primary.merge(old[primary.columns],on=["Species","Metric"],suffixes=("_recomputed","_previous"),validate="one_to_one")
        if len(match)!=len(primary):
            raise ValueError("The reference must supply all four species/metric correlations")
        np.testing.assert_allclose(match.Spearman_rho_recomputed,match.Spearman_rho_previous,atol=1e-8,rtol=0)
        match.to_csv(out/"distance_reference_comparison.csv",index=False)
