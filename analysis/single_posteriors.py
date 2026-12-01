from pathlib import Path
import pandas as pd,numpy as np
from posterior import scalar_posterior
import sys
ROOT=Path(sys.argv[1]).resolve()
src=ROOT/'mash_single';dest=ROOT/'mash_single';dest.mkdir(parents=True,exist_ok=True)
z=pd.read_csv(src/'regular_model_input.tsv.gz',sep='\t')
lib=pd.read_csv(src/'fitted_prior_libraries.tsv.gz',sep='\t')
cs={'B_0':np.array([1,0,0,0,0.]),'I_WINDOW_late':np.array([-1,0,0,.5,.5])}
for i,h in enumerate([3,6,12,24],1):
    v=np.zeros(5);v[0]=-1;v[i]=1;cs[f'I_{h}']=v
tabs=[]
for contrast,v in cs.items():
    print(contrast,flush=True)
    d=scalar_posterior(z,lib,'regular_dof_only',contrast=v);d['contrast']=contrast
    if contrast=='I_WINDOW_late':d.to_csv(dest/'regular_dof_only_late_exact.tsv.gz',sep='\t',index=False)
    else:tabs.append(d)
pd.concat(tabs).to_csv(dest/'regular_dof_only.tsv.gz',sep='\t',index=False)
d=scalar_posterior(z,lib,'regular_dof_only_fixed',contrast=cs['I_WINDOW_late'])
d['contrast']='I_WINDOW_late';d.to_csv(dest/'regular_dof_only_fixed_late_exact.tsv.gz',sep='\t',index=False)
assert np.allclose(d.p_negative+d.p_positive+d.p_zero,1)
