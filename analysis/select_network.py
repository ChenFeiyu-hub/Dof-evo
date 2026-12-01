"""Deterministic thinning/layout of the current network; no statistical refit."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import networkx as nx

import os
ROOT=Path(os.environ['DOF_RUN']);OUT=ROOT/'network'
CENTRAL=['Cre12.g521150','Cre12.g495100']
LAYERS=['shared','dof_experiment','psr1_experiment']
def read(n):return pd.read_csv(ROOT/n,sep='\t',low_memory=False)
def write(d,n):d.to_csv(OUT/n,sep='\t',index=False,float_format='%.12g')
def main():
    cfg=json.loads((ROOT/'network/NETWORK_COMPUTE.json').read_text())['config']
    e=read('network/anchor_passed_edges.tsv.gz');a=read('network/anchor_coverage.tsv');anchors=set(a.gene)
    e['key']=e.source+'|'+e.target;e=e.sort_values(['support_score','source','target'],ascending=[False,True,True]).reset_index(drop=True)
    keep=set();contexts=set();records=[]
    def record(i,why,anchor=''):
        keep.add(e.at[i,'key']);records.append(dict(key=e.at[i,'key'],reason=why,anchor=anchor))
    for i in e.index[e.source.isin(anchors)&e.target.isin(anchors)]:record(i,'anchor_anchor')
    for g in sorted(anchors):
        n=cfg['display_neighbors_per_focal_layer']if g in CENTRAL else cfg['display_neighbors_per_anchor_layer']
        incident=e[(e.source.eq(g)&~e.target.isin(anchors))|(e.target.eq(g)&~e.source.isin(anchors))]
        for layer in LAYERS:
            for i,r in incident[incident.layer.eq(layer)].head(n).iterrows():
                contexts.add(r.target if r.source==g else r.source);record(i,'per_anchor_layer_quota',g)
    selected=anchors|contexts;induced=e[e.source.isin(selected)&e.target.isin(selected)]
    for g in sorted(contexts):
        for i in induced[induced.source.eq(g)|induced.target.eq(g)].head(2).index:record(i,'context_top_two',g)
    mandatory=len(keep)
    for i in induced.index:
        if len(keep)>=max(cfg['display_edge_budget'],mandatory):break
        record(i,'remaining_score_budget')
    shown=induced[induced.key.isin(keep)].copy()
    reasons=pd.DataFrame(records).drop_duplicates()
    shown['display_reason']=shown.key.map(reasons.groupby('key').reason.agg(lambda x:';'.join(sorted(set(x)))))
    shown['touches_focal']=shown.source.isin(CENTRAL)|shown.target.isin(CENTRAL)
    shown['anchor_anchor']=shown.source.isin(anchors)&shown.target.isin(anchors)
    nodes=pd.DataFrame({'gene':sorted(selected)}).merge(read('parameters/gene_identities.tsv.gz'),on='gene',how='left')
    at=a.set_index('gene');nodes['label']=nodes.gene.map(at.label).fillna(nodes.symbol).fillna(nodes.gene)
    nodes['is_anchor']=nodes.gene.isin(anchors);nodes['is_focal']=nodes.gene.isin(CENTRAL)
    nodes['is_tf']=nodes.is_tf.fillna(False).astype(bool)
    nodes['eligible_both']=nodes.gene.map(at.eligible_both).fillna(True).astype(bool)
    nodes['anchor_status']=nodes.gene.map(at.status).fillna('not_an_anchor')
    ann=read('joint/data/gene_module_annotations.tsv.gz').drop(columns=['label'],errors='ignore')
    nodes=nodes.merge(ann,on='gene',how='left')
    nodes['module']=nodes.module.fillna('Outside');nodes['membership_class']=nodes.membership_class.fillna('not_clustered')
    outer=a[~a.gene.isin(CENTRAL)].sort_values(['family_order','sort_symbol','gene'])
    angles=np.linspace(np.pi/2,np.pi/2-2*np.pi,len(outer),endpoint=False)
    pos={g:np.array([np.cos(t),np.sin(t)])for g,t in zip(outer.gene,angles)}
    pos.update({CENTRAL[0]:np.array([-.24,.06]),CENTRAL[1]:np.array([.24,.06])})
    rng=np.random.default_rng(cfg['seed'])
    for g in sorted(contexts):
        theta=rng.uniform(0,2*np.pi);r=.7*np.sqrt(rng.uniform());pos[g]=np.array([r*np.cos(theta),r*np.sin(theta)])
    graph=nx.Graph();graph.add_nodes_from(sorted(selected))
    for r in shown.itertuples():graph.add_edge(r.source,r.target,weight=float(r.support_score))
    pos=nx.spring_layout(graph,pos=pos,fixed=sorted(anchors),k=.115,iterations=350,seed=cfg['seed'],weight='weight',method='force')
    for g in sorted(contexts):
        p=np.asarray(pos[g]);rr=np.linalg.norm(p)
        if rr>.82:p*=.82/rr
        for f in CENTRAL:
            q=pos[f]
            if abs(p[0]-q[0])<.15 and abs(p[1]-q[1])<.10:p[1]=q[1]+(.115 if p[1]>=q[1]else-.115)
        pos[g]=p
    nodes['x']=nodes.gene.map(lambda g:pos[g][0]);nodes['y']=nodes.gene.map(lambda g:pos[g][1])
    nodes['anchor_angle']=nodes.gene.map(dict(zip(outer.gene,angles)))
    nodes['display_degree']=nodes.gene.map(pd.concat([shown.source,shown.target]).value_counts()).fillna(0).astype(int)
    nodes['full_screen_degree']=nodes.gene.map(pd.concat([e.source,e.target]).value_counts()).fillna(0).astype(int)
    write(nodes,'display_nodes.tsv');write(shown.drop(columns='key'),'display_edges.tsv.gz');write(reasons,'display_selection_audit.tsv')
    # Exact current associations among the two central loci and the four candidates.
    pri=read('parameters/prior_labels.tsv');focus=pri[pri.symbol.isin(['PTC1','PTB7','PTB2','PHO1'])]
    labels=dict(zip(pri.gene,pri.label));labels.update({'Cre12.g521150':'CrDOF','Cre12.g495100':'CrPSR1'})
    allr=read('network/all_anchor_correlations.tsv.gz');cand=read('network/anchor_candidate_edges.tsv.gz')
    chosen=set(CENTRAL)|set(focus.gene)
    pairs=allr[allr.source.isin(chosen)&allr.target.isin(chosen)].copy()
    pairs=pairs.merge(cand.drop(columns=['dof_r','psr1_r']),on=['source','target'],how='left')
    pairs['layer']=pairs.layer.fillna('below_candidate_screen')
    pairs['source_label']=pairs.source.map(labels);pairs['target_label']=pairs.target.map(labels)
    write(pairs,'six_focal_loci_all_pairs.tsv')
    coverage=a[a.gene.isin(chosen)].copy();coverage['label']=coverage.gene.map(labels)
    write(coverage,'six_focal_loci_coverage.tsv')
    portable=nx.Graph()
    for r in nodes.to_dict('records'):
        g=r.pop('gene');portable.add_node(g,**{k:v for k,v in r.items()if pd.notna(v)})
    for r in shown.drop(columns='key').to_dict('records'):
        s,t=r.pop('source'),r.pop('target');portable.add_edge(s,t,**{k:v for k,v in r.items()if pd.notna(v)})
    nx.write_graphml(portable,OUT/'display_network.graphml')
    summary=dict(nodes=len(nodes),displayed_edges=len(shown),displayed_layers=shown.layer.value_counts().to_dict(),fixed_landmarks=len(anchors),expression_neighbors=len(contexts),supported_anchor_anchor_edges=int(shown.anchor_anchor.sum()),mandatory_edges=mandatory,edge_budget=cfg['display_edge_budget'],all_passed_edges_among_displayed_nodes=len(induced),selection_uses_late_I=False,selection_uses_module=False,four_candidates_highlighted_only=True,new_statistical_test=False)
    (ROOT/'network/NETWORK_DISPLAY.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
