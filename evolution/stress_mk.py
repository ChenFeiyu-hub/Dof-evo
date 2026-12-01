"""Two-state Mk pruning, marginal ancestral probabilities and sister-clade joint states."""
from collections import Counter
import math

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from stress_traits import SPECIES, STRESSES, tip_key

FIGURE_NODES = ("N000","N001","N002","N003","N004","N005","N030","N031","N032","N033","N062","N089","N090","N109")


class Mk:
    def __init__(self, tree, states):
        self.tree = tree
        self.node = tree.nodes
        node_index = {node:i for i,node in enumerate(self.node)}
        self.child = [[(node_index[c],c.branch_length) for c in n.clades] for n in self.node]
        self.observed = {i:states.get(n.name) for i,n in enumerate(self.node) if n.is_terminal()}
        self.n = sum(pd.notna(v) for v in self.observed.values())

    @staticmethod
    def transition(gain, loss, length):
        total = gain+loss
        change = -math.expm1(-total*length)
        gain_p,loss_p = gain/total*change,loss/total*change
        return np.array([[1-gain_p,gain_p],[loss_p,1-loss_p]])

    def likelihood(self, gain, loss, prior="equal", posterior=False):
        n = len(self.node)
        root = np.array([.5,.5]) if prior=="equal" else np.array([loss,gain])/(gain+loss)
        up = np.ones((n,2))
        scales = np.zeros(n)
        transition = {}
        for i in reversed(range(n)):
            if i in self.observed:
                state = self.observed[i]
                if pd.notna(state):
                    up[i] = (1,0) if state==0 else (0,1)
                continue
            for j,length in self.child[i]:
                t = self.transition(gain,loss,length)
                transition[i,j] = t
                up[i] *= t @ up[j]
                scales[i] += scales[j]
            denom = up[i].sum()
            if denom<=0:
                return -np.inf
            up[i] /= denom
            scales[i] += np.log(denom)
        loglik = scales[0] + np.log(root @ up[0])
        if not posterior:
            return loglik
        down = np.zeros_like(up)
        down[0] = root
        probabilities = np.zeros_like(up)
        for i in range(n):
            z = down[i]*up[i]
            probabilities[i] = z/z.sum()
            for j,_ in self.child[i]:
                parent_message = down[i].copy()
                for k,_ in self.child[i]:
                    if k!=j:
                        parent_message *= transition[i,k] @ up[k]
                down[j] = parent_message @ transition[i,j]
                down[j] /= down[j].sum()
        return dict(loglik=loglik,up=up,posterior=probabilities,transition=transition,gain=gain,loss=loss)

    def fit(self, model, prior, quick):
        k = 1 if model=="ER" else 2
        if self.n<=k+1:
            raise ValueError("Too few observed tips to compute the finite-sample AIC correction")
        def objective(log_rates):
            gain,loss = np.exp(log_rates[[0,-1]])
            return -self.likelihood(gain,loss,prior)
        starts = [np.repeat(np.log(x),k) for x in ((.15,.9) if quick else (.05,.3,1.4))]
        if model=="ARD" and not quick:
            starts.extend([np.log([.08,1.2]),np.log([1.2,.08])])
        fits = [minimize(objective,start,method="L-BFGS-B",bounds=[(-9,3.5)]*k,
                         options={"maxiter":150,"ftol":1e-10}) for start in starts]
        best = min(fits,key=lambda f:f.fun)
        if not np.isfinite(best.fun):
            raise ValueError(f"{model} fit yielded no finite tree likelihood")
        gain,loss = np.exp(best.x[[0,-1]])
        result = self.likelihood(gain,loss,prior,posterior=True)
        aic = 2*k-2*result["loglik"]
        result.update(AIC=aic,AICc=aic+2*k*(k+1)/(self.n-k-1),success=bool(best.success),
                      boundary=bool(np.any(best.x < -8.95) or np.any(best.x > 3.45)))
        return result

    def average(self, prior="equal", quick=False):
        fits = {m:self.fit(m,prior,quick) for m in ("ER","ARD")}
        values = np.array([r["AICc"] for r in fits.values()])
        weights = np.exp(-.5*(values-values.min()))
        weights /= weights.sum()
        for fit,weight in zip(fits.values(),weights):
            fit["weight"] = weight
        avg = sum(f["weight"]*f["posterior"] for f in fits.values())
        return fits,avg

    def sister(self, fits, parent, a, b):
        i,j,k = [self.tree.index[uid] for uid in (parent,a,b)]
        if {c for c,_ in self.child[i]} != {j,k}:
            raise ValueError(f"{a} and {b} are not the two children of {parent}")
        z = np.zeros((2,2))
        for fit in fits.values():
            conditionals = []
            for child in (j,k):
                m = fit["transition"][i,child]*fit["up"][child][None,:]
                conditionals.append(m/m.sum(axis=1,keepdims=True))
            ac,bc = conditionals
            z += fit["weight"] * sum(fit["posterior"][i,s]*np.outer(ac[s],bc[s]) for s in (0,1))
        return z/z.sum()


def run(tree, tips, out):
    nodes, ids = tree.nodes,tree.ids
    by_tip = tips.set_index("Tip")
    internal = [i for i,n in enumerate(nodes) if not n.is_terminal()]
    focal = {i for i in internal if tree.labels[ids[i]]}
    tree_info,models,post,focal_prob,joints,fine,sensitivity,screen,paths = [],[],[],[],[],[],[],[],[]
    for i in internal:
        n,ds = nodes[i],tree.descendants[i]
        counts = Counter(tip_key(x).split(":")[0] for x in ds)
        support = n.confidence
        clade = "A" if ds<=tree.descendants[tree.index["N003"]] else "B" if ds<=tree.descendants[tree.index["N030"]] else "deep"
        tree_info.append(dict(NodeID=ids[i],Label=tree.labels[ids[i]],N_desc=len(ds),Bootstrap=support,
            High_support=support is not None and support>=70,Species_counts=";".join(f"{s}:{counts[s]}" for s in SPECIES if counts[s]),
            Species_n=len(counts),Land_A_B=clade,Descendant_tip_ids=";".join(sorted(ds)),
            Total_branch_length=sum(d.branch_length or 0 for d in n.find_clades())))
    species_counts = {row["NodeID"]: row["Species_counts"] for row in tree_info}
    parent = {child:n for n in nodes for child in n.clades}
    node_index = {n:i for i,n in enumerate(nodes)}
    full = {}
    for stress in STRESSES:
        states = by_tip["state_"+stress].to_dict()
        mk = Mk(tree,states)
        fits,avg = mk.average()
        full[stress] = avg[:,1]
        for model,f in fits.items():
            models.append(dict(Stress=stress,Model=model,N_observed=mk.n,LogLik=f["loglik"],AIC=f["AIC"],AICc=f["AICc"],
                AICc_weight=f["weight"],q_gain=f["gain"],q_loss=f["loss"],Converged=f["success"],Rate_boundary=f["boundary"]))
        for i in internal:
            p = avg[i,1]
            n,uid,ds = nodes[i],ids[i],tree.descendants[i]
            covered = [states[t] for t in ds if pd.notna(states[t])]
            post.append(dict(Stress=stress,NodeID=uid,Label=tree.labels[uid],P_response=p,P_ER=fits["ER"]["posterior"][i,1],
                P_ARD=fits["ARD"]["posterior"][i,1],Information=2*abs(p-.5),NodeBootstrap=n.confidence,N_desc=len(ds),
                Strong_high=p>=.8,Strong_low=p<=.2))
            if i in focal:
                focal_prob.append(dict(Stress=stress,NodeID=uid,Clade=tree.labels[uid],Bootstrap=n.confidence,Num_tips=len(ds),
                    Num_evaluable=len(covered),Num_positive=sum(v==1 for v in covered),P_response=p,ER_weight=fits["ER"]["weight"],ARD_weight=fits["ARD"]["weight"]))
            if len(ds)>=3 and n.confidence is not None and n.confidence>=70:
                screen.append(dict(Stress=stress,NodeID=uid,Bootstrap=n.confidence,N_desc=len(ds),N_evaluable=len(covered),
                    Frac_covered=len(covered)/len(ds),P_response=p,State="High" if p>=.8 else "Low" if p<=.2 else "Uncertain",
                    Species_counts=species_counts[uid]))
        for par,a,b,target in (("N002","N003","N030",joints),("N004","N005","N024",fine)):
            z = mk.sister(fits,par,a,b)
            target.append(dict(Stress=stress,Parent=par,Child_A=a,Child_B=b,P_A0_B0=z[0,0],P_A0_B1=z[0,1],
                P_A1_B0=z[1,0],P_A1_B1=z[1,1],P_same=z.trace(),P_different=z[0,1]+z[1,0]))
        for name,labels,prior in (
            ("Cr_state_masked",{**states,tree.cr_tip:np.nan},"equal"),
            ("FDR_and_absLFC_1",by_tip["strong_"+stress].to_dict(),"equal"),
            ("stationary_root_prior",states,"stationary")):
            other = Mk(tree,labels)
            _, estimate = other.average(prior,quick=True)
            for i in sorted(focal):
                sensitivity.append(dict(Stress=stress,Analysis=name,NodeID=ids[i],P_response=estimate[i,1],N_observed=other.n))
        for tip in tree.rooted.get_terminals():
            n = tip
            depth = 0
            while True:
                i = node_index[n]
                paths.append(dict(Tip=tip.name,Species=tip_key(tip.name).split(":")[0],Stress=stress,Steps_from_tip=depth,
                    NodeID=ids[i],N_descendants=len(tree.descendants[i]),P_response=avg[i,1],Bootstrap=n.confidence,Node_label=tree.labels[ids[i]]))
                if n not in parent:
                    break
                n = parent[n]
                depth += 1
    # As in the handoff, mask the entire anomalous Arabidopsis heat observation for this sensitivity.
    heat = by_tip.state_Heat.copy()
    anomalous_tips = by_tip.index[by_tip.GeneKey.eq("At:AT4G00940")]
    heat.loc[anomalous_tips] = np.nan
    _,new_heat = Mk(tree,heat.to_dict()).average(quick=True)
    alternative = [dict(NodeID=ids[i],Original_P_response=full["Heat"][i],Anomaly_as_missing_P=new_heat[i,1],
        Delta=new_heat[i,1]-full["Heat"][i]) for i in sorted(focal)]
    profiles = []
    for i in sorted(focal):
        v = np.array([full[s][i] for s in STRESSES])
        profiles.append(dict(NodeID=ids[i],Clade=tree.labels[ids[i]],N_desc=len(tree.descendants[i]),Bootstrap=nodes[i].confidence,
            Expected_response_count=v.sum(),N_p_ge_0_8=(v>=.8).sum(),N_p_le_0_2=(v<=.2).sum(),Mean_uncertainty=2*np.minimum(v,1-v).mean(),
            P_profiles=";".join(f"{s}:{p:.3f}" for s,p in zip(STRESSES,v))))
    for name, rows in (("all_nodes_and_bootstrap",tree_info),("model_comparison",models),("all_node_probabilities",post),
        ("focal_clade_probabilities",focal_prob),("major_clade_joint_probabilities",joints),("A1_A2_sister_clade_joint_probabilities",fine),
        ("node_sensitivity",sensitivity),("all_tip_to_root_paths",paths),("heat_anomaly_sensitivity",alternative),
        ("supported_clade_screen",screen),("six_trait_profile_summary",profiles)):
        pd.DataFrame(rows).to_csv(out/(name+".csv"),index=False)
    grid = pd.DataFrame(post).pivot(index="NodeID",columns="Stress",values="P_response")
    grid.loc[list(FIGURE_NODES),list(STRESSES)].to_csv(out/"figure2E_node_probabilities.csv")
