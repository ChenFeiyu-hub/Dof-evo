"""New display summaries only: N pairs, all C9 quadrant counts, four candidates."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import os
ROOT=Path(os.environ['DOF_RUN'])/'joint'
MODS=[f'M{i:02}'for i in range(1,10)]+['MO','Outside']
BC=['B_0','G_WINDOW_late','I_WINDOW_late']
KEYS=['B_0','G_WINDOW_early','G_WINDOW_late','I_WINDOW_early','I_WINDOW_late']
DIRS=[('UP','UP','both_positive'),('DOWN','UP','dof_negative_psr1_positive'),('UP','DOWN','dof_positive_psr1_negative'),('DOWN','DOWN','both_negative')]
def read(n):return pd.read_csv(ROOT/n,sep='\t',low_memory=False)
def save(d,n):d.to_csv(ROOT/'data'/n,sep='\t',index=False)
def range_label(v):
    lo,hi=int(min(v)),int(max(v));return str(lo)if lo==hi else f'{lo}-{hi}'
def main():
    p=read('inputs/paired_effects.tsv.gz');reg=read('inputs/C9_gene_registry.tsv.gz')
    summary=[];tests=[]
    for m in MODS[:-1]:
        sel=reg.new_status.eq('MO')if m=='MO'else reg.new_status.eq('Mfuzz_input')&reg.hard_module.eq('WT_'+m)&reg.max_membership.ge(.4)
        ids=set(reg.loc[sel,'gene']);rs=[]
        for key in KEYS:
            z=p[p.gene.isin(ids)&p.contrast.eq(key)]
            r=dict(group=m,contrast=key,n_dof=int(z.testable_dof.sum()),n_psr1=int(z.testable_psr1.sum()),n_common=int(z.comparable.sum()),set_size=len(ids))
            tests.append(r);rs.append(r)
        q=pd.DataFrame(rs)
        summary.append(dict(group=m,N_dof_min=int(q.n_dof.min()),N_dof_max=int(q.n_dof.max()),N_psr1_min=int(q.n_psr1.min()),N_psr1_max=int(q.n_psr1.max()),
                            common_min=int(q.n_common.min()),common_max=int(q.n_common.max()),display=range_label(q.n_dof)+'/'+range_label(q.n_psr1)))
    save(pd.DataFrame(tests),'Figure2A_tested_per_project.tsv');save(pd.DataFrame(summary),'Figure2A_N_pair_labels.tsv')
    a=read('data/Figure2A_plot_data.tsv')
    a=a.merge(pd.DataFrame(tests),on=['group','contrast','set_size'],validate='one_to_one')
    assert np.array_equal(a.n_testable,a.n_common)
    save(a,'Figure2A_labeled_plot_data.tsv')
    ledger=read('data/shared_response_gene_ledger.tsv.gz');rows=[];totals=[]
    for ds,ps,direction in DIRS:
        for key in BC:
            z=ledger[ledger.contrast.eq(key)&ledger.state_dof.eq(ds)&ledger.state_psr1.eq(ps)]
            totals.append(dict(direction_class=direction,dof_sign=ds,psr1_sign=ps,contrast=key,n=len(z)))
            for m in MODS:
                zz=z[z.module.eq(m)]
                ncore=int(zz.membership_class.eq('core').sum());nnon=int(zz.membership_class.eq('noncore').sum())
                nout=int(zz.membership_class.eq('not_clustered').sum())
                assert ncore+nnon+nout==len(zz)
                rows.append(dict(direction_class=direction,dof_sign=ds,psr1_sign=ps,contrast=key,module=m,n_core=ncore,n_noncore=nnon,n_not_clustered=nout,n_total=len(zz),quadrant_total=len(z)))
    comp=pd.DataFrame(rows);tot=pd.DataFrame(totals)
    assert len(comp)==len(DIRS)*len(BC)*len(MODS)
    for key in BC:
        assert comp.loc[comp.contrast.eq(key),'n_total'].sum()==len(ledger[ledger.contrast.eq(key)])
    save(comp,'Figure2C_all_C9_quadrant_counts.tsv');save(tot,'Figure2C_quadrant_totals.tsv')
    scales={key:int(comp.loc[comp.contrast.eq(key),'n_total'].max())for key in BC}
    names=read('inputs/phosphate_labels.tsv').query("row_type == 'gene'")
    focal=['PTC1','PTB7','PTB2','PHO1'];pairs=[]
    for i,s in enumerate(focal):
        gene=names.loc[names.display_label.eq(s),'gene'].item()
        z=p[p.gene.eq(gene)&p.contrast.isin(BC)].copy();z['label']='Cr'+s;z['focal_order']=i;pairs.append(z)
    effects=pd.concat(pairs,ignore_index=True);assert len(effects)==12
    save(effects,'four_anchor_effects.tsv')
    report=dict(no_model_refit=True,no_new_FDR=True,core_threshold=.4,main_C_has_9_modules=True,C_direction_count=4,C_contrasts=BC,C_total_gene_contrast_records=int(comp.n_total.sum()),C_bar_scale_max=scales,A_percent_denominator='unchanged common testable genes per contrast',A_N_labels='project-wise testable counts; range across five displayed contrasts',E_genes=['Cr'+g for g in focal])
    (ROOT/'metadata/FIGURE2_UPDATE.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
