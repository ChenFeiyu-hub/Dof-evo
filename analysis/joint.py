"""Descriptive aggregation of frozen B/G/I estimates; no model fitting or new tests."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import os
ROOT=Path(os.environ['DOF_RUN'])/'joint'
MODULES=[f'M{i:02}' for i in range(1,10)]
MAIN=['B_0','G_WINDOW_early','G_WINDOW_late','I_WINDOW_early','I_WINDOW_late']
BC=['B_0','G_WINDOW_late','I_WINDOW_late']
ORDER=['B_0']+[f'{k}_{h}' for k in ['G','I'] for h in [3,6,12,24]]+['G_WINDOW_early','G_WINDOW_late','I_WINDOW_early','I_WINDOW_late']
DIRS=[('UP','UP','both_positive'),('UP','DOWN','dof_positive_psr1_negative'),
      ('DOWN','UP','dof_negative_psr1_positive'),('DOWN','DOWN','both_negative')]

def read(p): return pd.read_csv(ROOT/p,sep='\t',low_memory=False)
def save(d,p):
    dst=ROOT/'data'/p; dst.parent.mkdir(parents=True,exist_ok=True)
    d.to_csv(dst,sep='\t',index=False,na_rep='NA')

def sets(reg,threshold=.4,all_argmax=False):
    sel=reg.new_status.eq('Mfuzz_input')
    if not all_argmax: sel &= reg.max_membership.ge(threshold)
    ans={m:set(reg.loc[sel&reg.hard_module.eq('WT_'+m),'gene']) for m in MODULES}
    ans['MO']=set(reg.loc[reg.new_status.eq('MO'),'gene'])
    return ans

def aggregate(paired,reg,threshold=.4,all_argmax=False):
    groups={'All genes':set(paired.gene),**sets(reg,threshold,all_argmax)}
    rows=[]
    for key,d in paired.loc[paired.comparable].groupby('contrast',sort=False):
        for group,ids in groups.items():
            z=d[d.gene.isin(ids)]; n=len(z)
            row=dict(group=group,contrast=key,set_size=len(ids),n_testable=n,
                     threshold=threshold,scope='all_argmax' if all_argmax else 'core')
            for e in ['dof','psr1']:
                for state,lab in [('DOWN','negative'),('UP','positive'),('ND','not_detected')]:
                    nn=int(z['state_'+e].eq(state).sum())
                    row[e+'_'+lab]=nn; row[e+'_'+lab+'_pct']=100*nn/n if n else np.nan
                row[e+'_median_effect']=z['log2FoldChange_'+e].median()
                row[e+'_detected']=row[e+'_negative']+row[e+'_positive']
            for a,b,name in DIRS:row[name]=int((z.state_dof.eq(a)&z.state_psr1.eq(b)).sum())
            row['shared_targets']=sum(row[k] for _,_,k in DIRS)
            row['union_targets']=row['dof_detected']+row['psr1_detected']-row['shared_targets']
            rows.append(row)
    return pd.DataFrame(rows)

def main():
    p=read('inputs/paired_effects.tsv.gz'); reg=read('inputs/C9_gene_registry.tsv.gz')
    assert not p.duplicated(['gene','contrast']).any() and not reg.gene.duplicated().any()
    assert set(ORDER)==set(p.contrast)
    expected=reg.new_status.eq('Mfuzz_input')&reg.max_membership.ge(.4)
    assert (reg.core.eq(True)==expected).all()
    for e in ['dof','psr1']:
        assert (p['detected_'+e].eq(True) == (p['q_family_'+e].lt(.05)&p['testable_'+e].eq(True))).all()
        assert (p.loc[p.comparable,'state_'+e].isin(['UP','DOWN'])==p.loc[p.comparable,'detected_'+e]).all()
    a=aggregate(p,reg); save(a,'module_counts_all_13_contrasts.tsv')
    save(a[a.contrast.isin(MAIN)&a.group.ne('All genes')],'Figure2A_plot_data.tsv')
    save(aggregate(p,reg,all_argmax=True),'all_argmax_membership_sensitivity.tsv')
    save(aggregate(p,reg,threshold=.5),'mu0p5_membership_sensitivity.tsv')
    # Unique assignment is preserved. Outside the DOF direct-DEG gate is not MO.
    ann=reg[['gene','new_status','any_direct_DEG','hard_module','max_membership','core','display_module']].copy()
    ann['core']=ann.core.eq(True)
    ann['module']=ann.hard_module.str.replace('WT_','',regex=False)
    ann.loc[ann.new_status.eq('MO'),'module']='MO'
    ann.loc[ann.new_status.eq('not_in_DEG_scope'),'module']='Outside'
    ann.loc[ann.new_status.eq('not_in_DEG_scope'),'display_module']='Outside'
    ann['membership_class']=np.where(ann.new_status.eq('Mfuzz_input'),np.where(ann.core,'core','noncore'),'not_clustered')
    lab=read('inputs/phosphate_labels.tsv').query("row_type == 'gene'")
    displayed=lab[lab.gene.isin(reg.loc[reg.any_direct_DEG,"gene"])]
    names=dict(zip(displayed.gene,displayed.display_label))
    names.update({'Cre12.g521150':'DOF','Cre12.g495100':'PSR1'})
    def label(g):
        s=names.get(g,g)
        return s if s.startswith('Cr') else 'Cr'+s
    ann['label']=ann.gene.map(label)
    save(ann,'gene_module_annotations.tsv.gz')
    p=p.merge(ann,on='gene',how='left',validate='many_to_one')
    # Genes absent from the DOF registry cannot be classified as MO or as core.
    p['display_module']=p.display_module.fillna('Outside')
    p['module']=p.module.fillna('Outside'); p['membership_class']=p.membership_class.fillna('not_clustered')
    p['core']=p.core.eq(True);p['label']=p.label.fillna(p.gene)
    metrics=[];mat=[];parts=[];compositions=[];lists=ROOT/'gene_lists'
    for key in ORDER:
        z=p[p.contrast.eq(key)&p.comparable].copy()
        shared=z[z.state_dof.isin(['UP','DOWN'])&z.state_psr1.isin(['UP','DOWN'])].copy()
        same=(shared.state_dof==shared.state_psr1).sum()
        metrics.append(dict(contrast=key,n_common=len(z),dof_detected=int(z.detected_dof.sum()),
                            psr1_detected=int(z.detected_psr1.sum()),joint_detected=len(shared),same_sign=int(same),
                            opposite_sign=int(len(shared)-same),rho_all_common=float(spearmanr(z.log2FoldChange_dof,z.log2FoldChange_psr1).statistic),
                            outside_display_axes=int((z.log2FoldChange_dof.abs().gt(6)|z.log2FoldChange_psr1.abs().gt(6)).sum())))
        for x in ['DOWN','ND','UP']:
            for y in ['DOWN','ND','UP']:
                zz=z[z.state_dof.eq(x)&z.state_psr1.eq(y)]
                mat.append(dict(contrast=key,dof_state=x,psr1_state=y,n=len(zz),n_common=len(z)))
                if key in BC and ((x=='ND')!=(y=='ND')):
                    (lists/f'{key}__dof_{x}__psr1_{y}.txt').write_text('\n'.join(sorted(zz.gene))+ ('\n'if len(zz)else''),encoding='utf-8')
        if key in BC:
            (lists/f'{key}__common_testable_background.txt').write_text('\n'.join(sorted(z.gene))+'\n',encoding='utf-8')
        for x,y,name in DIRS:
            part=shared[shared.state_dof.eq(x)&shared.state_psr1.eq(y)].copy();part['direction_class']=name;parts.append(part)
            for (mod,mc),rr in part.groupby(['module','membership_class'],dropna=False):
                compositions.append(dict(contrast=key,direction_class=name,module=mod,membership_class=mc,n=len(rr),cell_n=len(part)))
            if key in BC:
                (lists/f'{key}__{name}.txt').write_text('\n'.join(sorted(part.gene))+ ('\n' if len(part) else ''),encoding='utf-8')
        if key in BC:
            (lists/f'{key}__joint_all.txt').write_text('\n'.join(sorted(shared.gene))+'\n',encoding='utf-8')
    save(pd.DataFrame(metrics),'concordance_and_detection_summary.tsv')
    save(pd.DataFrame(mat),'nine_state_counts.tsv')
    shared=pd.concat(parts,ignore_index=True)
    save(shared,'shared_response_gene_ledger.tsv.gz')
    comp=pd.DataFrame(compositions);save(comp,'joint_direction_module_composition.tsv')
    il=shared[shared.contrast.eq('I_WINDOW_late')].copy()
    il['sign_order']=il.state_dof.map({'DOWN':0,'UP':1})
    il=il.sort_values(['sign_order','module','membership_class','gene']).reset_index(drop=True)
    il['row_order']=range(len(il));save(il,'late_I_complete_cohort.tsv')
    save(p[p.gene.isin(il.gene)],'late_I_complete_effects.tsv.gz')
    ptc=lab.loc[lab.display_label.eq('PTC1'),'gene'].item()
    save(p[p.gene.eq(ptc)],'CrPTC1_effects.tsv')
    # Response edges are genetic perturbation associations, not TF binding or causal regulatory edges.
    edges=[]
    for r in il.itertuples():
        for e in ['dof','psr1']:
            edges.append(dict(source=e,target=r.gene,label=r.label,module=r.display_module,
                              contrast='I_WINDOW_late',effect=getattr(r,'log2FoldChange_'+e),
                              q_family=getattr(r,'q_family_'+e),sign=getattr(r,'state_'+e),
                              evidence='genetic perturbation response; no direct-binding claim'))
    save(pd.DataFrame(edges),'late_I_response_edges.tsv')
    rows=[]
    for m,ids in sets(reg).items():
        b=p[p.contrast.eq('B_0')&p.gene.isin(ids)&p.state_dof.eq('UP')&p.comparable]
        l=p[p.contrast.eq('I_WINDOW_late')&p.gene.isin(ids)&p.state_dof.eq('DOWN')&p.comparable]
        g=p[p.contrast.eq('G_WINDOW_late')&p.gene.isin(set(b.gene)&set(l.gene))]
        for r in g.itertuples(): rows.append(dict(module=m,gene=r.gene,G_late_dof=r.state_dof,B_dof='UP',I_late_dof='DOWN'))
    save(pd.DataFrame(rows),'baseline_positive_late_I_negative.tsv')
    result=dict(Mfuzz_input=int(reg.new_status.eq('Mfuzz_input').sum()),core=int(expected.sum()),
                noncore=int((reg.new_status.eq('Mfuzz_input')&~expected).sum()),MO=int(reg.new_status.eq('MO').sum()),
                late_I_n=len(il),late_I_negative=int(il.state_dof.eq('DOWN').sum()),
                late_I_negative_M09=int((il.state_dof.eq('DOWN')&il.module.eq('M09')).sum()),
                new_hypothesis_tests=False,new_FDR=False,model_refit=False,
                contrasts=pd.DataFrame(metrics).set_index('contrast').loc[BC].reset_index().to_dict('records'))
    (ROOT/'metadata/aggregation_summary.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
