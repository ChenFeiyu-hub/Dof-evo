"""Exact linear contrasts of the frozen DOF-only mixture; no prior refitting."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from posterior import scalar_posterior

import sys
ROOT=Path(sys.argv[1]).resolve(strict=True)
OUT=ROOT/'mash_single'/'windows'
OUT.mkdir(exist_ok=True)
CONTRASTS={
    'B':np.array([1,0,0,0,0.]),
    'GE':np.array([0,.5,.5,0,0]),
    'GL':np.array([0,0,0,.5,.5]),
    'IE':np.array([-1,.5,.5,0,0]),
    'IL':np.array([-1,0,0,.5,.5]),
    'IL_minus_IE':np.array([0,-.5,-.5,.5,.5]),
}

def main():
    z=pd.read_csv(ROOT/'mash_single/regular_model_input.tsv.gz',sep='\t')
    lib=pd.read_csv(ROOT/'mash_single/fitted_prior_libraries.tsv.gz',sep='\t')
    assert len(z)==13226 and z.gene.is_unique
    rows=[]
    for name,v in CONTRASTS.items():
        print('Frozen-prior contrast '+name,flush=True)
        d=scalar_posterior(z,lib,'regular_dof_only',contrast=v)
        np.testing.assert_allclose(d.p_negative+d.p_positive+d.p_zero,1,atol=1e-12)
        d['contrast']=name;rows.append(d)
    allp=pd.concat(rows,ignore_index=True)
    pivot=allp.pivot(index='gene',columns='contrast',values='posterior_mean')
    errs={}
    for name,left,right in [('IE=GE-B','IE',pivot.GE-pivot.B),
                            ('IL=GL-B','IL',pivot.GL-pivot.B),
                            ('delta=IL-IE','IL_minus_IE',pivot.IL-pivot.IE)]:
        err=float(np.max(np.abs(pivot[left]-right)));assert err<1e-10;errs[name]=err
    ledger=pd.read_csv(ROOT/'clusters/C9_assignments.tsv.gz',sep='\t')
    core=ledger[ledger.max_membership.ge(.4)].copy()
    assert len(core)==2234 and core.gene.is_unique
    p=allp.merge(core[['gene','hard_module','max_membership']],on='gene',validate='many_to_one')
    assert p.gene.nunique()==2079 and len(p)==2079*6
    p.to_csv(OUT/'window_core_posteriors.tsv.gz',sep='\t',index=False)
    allp.to_csv(OUT/'window_all_posteriors.tsv.gz',sep='\t',index=False)
    records=[]
    for (module,contrast),q in p.groupby(['hard_module','contrast']):
        records.append({'module':module,'contrast':contrast,'n_model':len(q),
          'n_core':int(core.hard_module.eq(module).sum()),
          'median_posterior_effect':q.posterior_mean.median(),
          'negative':int(q.p_negative.ge(.95).sum()),'positive':int(q.p_positive.ge(.95).sum()),
          'unresolved':int((q.p_negative.lt(.95)&q.p_positive.lt(.95)).sum())})
    pd.DataFrame(records).to_csv(OUT/'window_module_summary.tsv',sep='\t',index=False)
    order=[]
    for mod in ['WT_M08','WT_M09']:
        q=p[p.hard_module.eq(mod)&p.contrast.eq('IL')].sort_values(['posterior_mean','gene'])
        for rank,gene in enumerate(q.gene,1):order.append({'module':mod,'row':rank,'gene':gene})
    pd.DataFrame(order).to_csv(OUT/'window_gene_order.tsv',sep='\t',index=False)
    matrix=pd.DataFrame(CONTRASTS,index=['G0','G3','G6','G12','G24']).T
    matrix.index.name='contrast';matrix.to_csv(OUT/'window_contrast_matrix.tsv',sep='\t')
    audit={'status':'PASS','model_training_genes':len(z),'core_genes':2234,'core_model_genes':2079,
      'contrasts':list(CONTRASTS),'max_reproduction_and_identity_errors':errs,
      'prior_refitted':False,'new_FDR':False,'posterior_method':'exact Gaussian-mixture scalar contrasts; joint covariance retained',
      'limitation':'Conditional on archived independent-error observation model and frozen full-data estimates/SEs; no new biological validation.'}
    (OUT/'window_posterior_audit.json').write_text(json.dumps(audit,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(audit,indent=2))

if __name__=='__main__':main()
