"""Regression checks for tree identities, Mk likelihoods and whole-profile permutations."""
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import sys
import unittest

from Bio import Phylo
from Bio.Phylo.Newick import Clade, Tree
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

EV = Path(__file__).resolve().parents[1]/"evolution"
sys.path.insert(0,str(EV))
from stress_distance import RankedPairs
from stress_mk import Mk
from stress_traits import STRESSES, load_tree, load_observations, summarize, tipped, patristic_matrix
from tree_models import audit, parse_report, display_check
DATA = EV/"data"


class EvolutionTests(unittest.TestCase):
    def test_mk_missing_tip_and_joint_states_by_enumeration(self):
        leaves = [Clade(branch_length=x/10,name=str(x)) for x in (1,2,3)]
        inner = Clade(branch_length=.7,clades=leaves[1:])
        root = Clade(clades=[leaves[0],inner])
        nodes = list(Tree(root).find_clades(order="preorder"))
        nidx = {n:i for i,n in enumerate(nodes)}
        tree = SimpleNamespace(nodes=nodes,index={"parent":0,"left":nidx[leaves[0]],"right":nidx[inner]})
        mk = Mk(tree,{"1":None,"2":1,"3":0})
        gain,loss = .3,1.1
        res = mk.likelihood(gain,loss,posterior=True)
        total = 0.
        sums = np.zeros((5,2))
        joint = np.zeros((2,2))
        for state in product((0,1),repeat=5):
            if state[nidx[leaves[1]]]!=1 or state[nidx[leaves[2]]]!=0:
                continue
            probability = .5
            for par in nodes:
                for child in par.clades:
                    probability *= mk.transition(gain,loss,child.branch_length)[state[nidx[par]],state[nidx[child]]]
            total += probability
            for i,s in enumerate(state):
                sums[i,s] += probability
            joint[state[nidx[leaves[0]]],state[nidx[inner]]] += probability
        self.assertAlmostEqual(np.log(total),res["loglik"])
        np.testing.assert_allclose(sums/total,res["posterior"])
        res["weight"]=1.
        np.testing.assert_allclose(joint/total,mk.sister({"test":res},"parent","left","right"))

    def test_tip_states_and_rerooting(self):
        source,reg = DATA/"trees/dof_5sp.nwk",DATA/"stress/node_registry.tsv"
        t = load_tree(source,reg)
        obs = load_observations(DATA/"stress/observations.csv")
        s = summarize(obs)
        all_tips = tipped(t,s)
        self.assertEqual((len(obs),len(s),len(all_tips)),(784,370,69))
        missing = all_tips[["state_"+k for k in STRESSES]].isna().all(axis=1)
        self.assertEqual(set(all_tips.loc[missing,"GeneKey"]),{"At:AT4G21030","At:AT4G21050"})
        heat = s[s.GeneKey.eq("At:AT4G00940") & s.Stress.eq("Heat")].iloc[0]
        self.assertEqual((heat.state,heat.strict_state,heat.sig_direction),(1,0,"zero_significant"))
        a,b = patristic_matrix(t.original),patristic_matrix(t.rooted)
        np.testing.assert_allclose(a,b.reindex_like(a),atol=1e-12)
        self.assertEqual(len(t.members("N003")),14)
        self.assertEqual(len(t.members("N030")),53)
        self.assertEqual(t.nodes[t.index["N003"]].confidence,73)
        with TemporaryDirectory() as temp:
            rotated = Phylo.read(source,"newick")
            for n in rotated.get_nonterminals():
                n.clades.reverse()
            alt = Path(temp)/"rotated.nwk"
            Phylo.write(rotated,alt,"newick",format_branch_length="%0.12g")
            r = load_tree(alt,reg)
            for uid in t.ids:
                self.assertEqual(t.members(uid),r.members(uid))

    def test_permutation_preserves_distance_ranks_with_ties(self):
        phy=np.array([[0,1,2,2],[1,0,4,1],[2,4,0,3],[2,1,3,0]],dtype=float)
        fun=np.array([[0,3,1,3],[3,0,4,2],[1,4,0,6],[3,2,6,0]],dtype=float)
        pairs=RankedPairs(phy,fun)
        rng,other=np.random.default_rng(7),np.random.default_rng(7)
        tri=np.triu_indices(4,1)
        for _ in range(20):
            p=other.permutation(4)
            expected=spearmanr(phy[tri],fun[np.ix_(p,p)][tri]).statistic
            self.assertAlmostEqual(pairs.draw(rng),expected)
        self.assertTrue(np.isnan(RankedPairs(phy,np.ones_like(fun)).observed))

    def test_report_evidence_and_display_tree(self):
        report=parse_report((DATA/"trees/dof_632_domain.report.txt").read_text())
        self.assertEqual((report["selected_model"],report["used_model"],report["criterion"],report["report_sites"]),
                         ("Q.PLANT+I+R5","Q.PLANT+I+R5","BIC",58))
        self.assertEqual(parse_report((DATA/"trees/dof_632_full.report.txt").read_text())["selected_model"],"JTT+R9")
        with TemporaryDirectory() as scratch:
            with self.assertRaisesRegex(ValueError, "report alignment length"):
                audit(Path(scratch), reports={"dof_632_full": DATA/"trees/dof_632_domain.report.txt"})
        with self.assertRaises(ValueError):
            parse_report("(a:0.1,b:0.1);")
        self.assertEqual(display_check()["analytical_length"],"1.3298399835")


if __name__=="__main__":
    unittest.main()
