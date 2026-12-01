"""Tip identities, response calls and sampling summaries for the five-species Dof tree."""
import copy
from dataclasses import dataclass
from itertools import combinations

from Bio import Phylo
import numpy as np
import pandas as pd

STRESSES = ("Cold", "Salt", "Heat", "Drought", "High_light", "Pi")
DISPLAY_ORDER = ("Pi", "Cold", "Drought", "Heat", "High_light", "Salt")
SPECIES = ("Cr", "Kn", "Mp", "At", "Os")
PREFIXES = dict(Chlre="Cr", Kleni="Kn", Marpo="Mp", Arath="At", Orysa="Os")
SINGLE = {"Cr": "Cr_Dof1", "Kn": "Kn_Dof1"}


def gene_key(species, protein):
    if species not in SPECIES or not protein:
        raise ValueError(f"Invalid gene identity {species!r}, {protein!r}")
    return species + ":" + SINGLE.get(species, protein.split(".")[0])


def tip_key(tip):
    prefix, protein = tip.split("_", 1)
    return gene_key(PREFIXES[prefix], protein)


def stress_of(dataset):
    prefix = dataset.split("_")[0]
    if prefix == "SA":
        return None
    if prefix in ("Highligh", "Highlight") or dataset.startswith("High_light"):
        return "High_light"
    if prefix in STRESSES:
        return prefix
    raise ValueError(f"Unrecognized treatment label {dataset!r}")


def load_observations(path):
    data = pd.read_csv(path, dtype={"Species": str, "Protein_ID": str, "Dataset": str})
    required = {"Species", "Protein_ID", "Dataset", "log2FoldChange", "padj"}
    if not required <= set(data) or data[["Species","Protein_ID","Dataset"]].isna().any().any():
        raise ValueError("The observation table requires species, protein, dataset, log2FoldChange and padj")
    for field in ("log2FoldChange", "padj"):
        data[field] = pd.to_numeric(data[field], errors="raise")
        if np.isinf(data[field]).any():
            raise ValueError(f"Infinite value in {field}")
    if not data.padj.dropna().between(0, 1).all():
        raise ValueError("Adjusted P values must be in [0,1]")
    data["Stress"] = data.Dataset.map(stress_of)
    data["GeneKey"] = [gene_key(s, g) for s, g in zip(data.Species, data.Protein_ID)]
    for species in SINGLE:
        if data.loc[data.Species.eq(species),"Protein_ID"].nunique() > 1:
            raise ValueError(f"{species}: the manuscript's single-locus alias would merge different accessions")
    return data


def summarize(data):
    """Keep the first source row at a tied absolute peak, as in the handoff."""
    output = []
    for (species, gene, stress), group in data.dropna(subset="Stress").groupby(["Species","GeneKey","Stress"]):
        valid = group.dropna(subset=["padj","log2FoldChange"])
        if valid.empty:
            continue
        sig = valid[valid.padj.lt(.05)]
        peak = valid.loc[valid.log2FoldChange.abs().idxmax()]
        sig_peak = sig.loc[sig.log2FoldChange.abs().idxmax(),"log2FoldChange"] if len(sig) else np.nan
        positive, negative = sig.log2FoldChange.gt(0).any(), sig.log2FoldChange.lt(0).any()
        direction = ("mixed" if positive and negative else "up" if positive else "down" if negative
                     else "zero_significant" if len(sig) else "none")
        output.append(dict(Species=species,GeneKey=gene,Stress=stress,n_rows=len(group),n_evaluable=len(valid),
            n_significant=len(sig),state=int(len(sig)>0),strict_state=int(len(sig)>0 and abs(sig_peak)>=1),
            sig_direction=direction,signed_max_abs_LFC=peak.log2FoldChange,signed_significant_max=sig_peak,
            dataset_examples=";".join(valid.Dataset.astype(str).head(8))))
    return pd.DataFrame(output)


def bipartition(desc, all_tips):
    return tuple(sorted(min((desc, all_tips-desc), key=lambda s:(len(s),sorted(s)))))


@dataclass
class GeneTree:
    original: object
    rooted: object
    nodes: list
    ids: list
    index: dict
    descendants: list
    labels: dict
    cr_tip: str

    def members(self, node_id):
        return {tip_key(t) for t in self.descendants[self.index[node_id]]}


def load_tree(path, registry):
    source = Phylo.read(path, "newick")
    tips = [n.name for n in source.get_terminals()]
    all_tips = set(tips)
    if len(all_tips) != len(tips) or len({tip_key(t) for t in tips}) != len(tips):
        raise ValueError("Tree tips must correspond one-to-one to gene keys")
    for clade in source.find_clades():
        if clade != source.root and (clade.branch_length is None or not np.isfinite(clade.branch_length) or clade.branch_length < 0):
            raise ValueError("The Mk model requires finite nonnegative branch lengths")
    # Each reported support belongs to the bipartition of an unrooted edge.
    supports = {}
    for n in source.get_nonterminals():
        if n.confidence is not None and n != source.root:
            split = bipartition({t.name for t in n.get_terminals()},all_tips)
            if split in supports and supports[split] != n.confidence:
                raise ValueError("Conflicting support values on the same unrooted split")
            supports[split] = n.confidence
    rooted = copy.deepcopy(source)
    cr, = [t for t in rooted.get_terminals() if t.name.startswith("Chlre_")]
    rooted.root_with_outgroup(cr, outgroup_branch_length=cr.branch_length/2)
    reg = pd.read_csv(registry,sep="\t",dtype=str,keep_default_na=False)
    by_desc = {frozenset(row.descendants.split(";")):row.node for row in reg.itertuples()}
    if not reg.node.is_unique or len(by_desc)!=len(reg):
        raise ValueError("Duplicate manuscript node ID or descendant set")
    nodes = list(rooted.find_clades(order="preorder"))
    desc = [frozenset(t.name for t in n.get_terminals()) for n in nodes]
    if set(desc)!=set(by_desc):
        raise ValueError("Tree clades and the supplied node registry differ")
    ids = [by_desc[d] for d in desc]
    for n,d in zip(nodes,desc):
        if not n.is_terminal():
            n.confidence = supports.get(bipartition(d,all_tips))
    return GeneTree(source,rooted,nodes,ids,{v:i for i,v in enumerate(ids)},desc,
                    dict(zip(reg.node,reg.label)),cr.name)


def patristic_matrix(tree):
    """Compute the tip-to-tip path sums by accumulating edges on each path."""
    clades = tree.get_terminals()
    tips = [c.name for c in clades]
    paths = {c.name:tree.get_path(c) for c in clades}
    matrix = pd.DataFrame(0.,index=tips,columns=tips)
    for first,second in combinations(tips,2):
        a,b = paths[first],paths[second]
        shared = 0
        while shared < min(len(a),len(b)) and a[shared] is b[shared]:
            shared += 1
        distance = sum(c.branch_length for c in a[shared:])+sum(c.branch_length for c in b[shared:])
        matrix.at[first,second] = matrix.at[second,first] = distance
    return matrix


def tipped(tree, summary):
    lookup = summary.set_index(["GeneKey","Stress"])
    tips = tree.rooted.get_terminals()
    tip_genes = {tip_key(tip.name) for tip in tips}
    unknown = set(summary.GeneKey)-tip_genes
    if unknown:
        raise ValueError(f"Observed gene absent from tree: {sorted(unknown)}")
    rows = []
    for tip in tips:
        gene = tip_key(tip.name)
        row = dict(Tip=tip.name,GeneKey=gene,Species=gene.split(":")[0])
        for stress in STRESSES:
            key = (gene,stress)
            for prefix,field in (("state_","state"),("strong_","strict_state"),("direction_","sig_direction")):
                row[prefix+stress] = lookup.at[key,field] if key in lookup.index else None
        rows.append(row)
    return pd.DataFrame(rows)


def breadth(tips, observations, out, draws, seed):
    fields = ["state_"+s for s in DISPLAY_ORDER]
    complete = tips.assign(Tested=tips[fields].count(axis=1),Breadth=tips[fields].sum(axis=1,min_count=1))
    complete.to_csv(out/"gene_fingerprints.csv",index=False)
    observed = observations.dropna(subset=["Stress","log2FoldChange","padj"])
    calls = {key:group.padj.lt(.05).to_numpy(dtype=int) for key,group in observed.groupby(["GeneKey","Stress"])}
    rng = np.random.default_rng(seed)
    summary, distributions, prevalence = [], [], []
    for sp in SPECIES:
        group = complete[complete.Species.eq(sp)]
        for stress in DISPLAY_ORDER:
            eligible = group["state_"+stress].dropna()
            prevalence.append(dict(Species=sp,Stress=stress,N_tested=len(eligible),N_responsive=int(eligible.sum()),Fraction=eligible.mean()))
        group = group[group.Tested.eq(len(STRESSES))].sort_values("GeneKey")
        if group.empty:
            continue
        any_breadth = group.Breadth.to_numpy(int)
        n = len(any_breadth)
        sims = np.zeros((draws,n),dtype=int)
        for i,key in enumerate(group.GeneKey):
            for s in DISPLAY_ORDER:
                values = calls[key,s]
                sims[:,i] += values[rng.integers(len(values),size=draws)]
        dist_any = np.bincount(any_breadth,minlength=7)/n
        dist_one = np.bincount(sims.ravel(),minlength=7)/(n*draws)
        lo,hi = np.quantile(sims.mean(axis=1),[.025,.975])
        summary.append(dict(Species=sp,N_complete=n,Any_mean=any_breadth.mean(),Any_broad_fraction=(any_breadth>=4).mean(),
            One_mean=sims.mean(),One_q025=lo,One_q975=hi,
            Any_distribution=";".join(f"{v:.6g}" for v in dist_any),One_distribution=";".join(f"{v:.6g}" for v in dist_one)))
        for k in range(7):
            distributions.append(dict(Species=sp,N_complete=n,Breadth=k,Any_fraction=dist_any[k],One_time_fraction=dist_one[k]))
    for filename,rows in (("Figure2_breadth_summary",summary),("Figure2_breadth_distribution",distributions),("Figure2_prevalence",prevalence)):
        pd.DataFrame(rows).to_csv(out/(filename+".csv"),index=False)
