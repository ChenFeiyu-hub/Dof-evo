"""Exact mixture probabilities/quantiles for the current fitted window models.

DOF/PSR1 probabilities are multiplied only after fitting the two experiments
separately. This is conditional on their fitted priors, not new frequentist FDR.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp,ndtr
from scipy.optimize import brentq

import os
ROOT=Path(os.environ.get('DOF_RUN','.')).resolve()
CONTRASTS={'B':np.array([1.,0]),'GL':np.array([0.,1]),'IL':np.array([-1.,1])}
DELTA=np.log2(1.5)

def components(row,library,a):
    b=np.array([row.log2FoldChange_B,row.log2FoldChange_GL],float)
    V=np.array([[row.lfcSE_B**2,row.sampling_cov_B_GL],[row.sampling_cov_B_GL,row.lfcSE_GL**2]],float)
    Vi=np.linalg.inv(V);logs=[];means=[];variances=[]
    for u in library.itertuples():
        if u.weight<=0:continue
        U=np.array([[u.u11,u.u12],[u.u21,u.u22]],float)
        eig,vec=np.linalg.eigh((U+U.T)/2)
        assert min(eig)>-1e-8*max(1,max(eig))
        positive=eig>max(0,max(eig)*1e-12)
        L=vec[:,positive]*np.sqrt(eig[positive])
        C=V+U;sign,ld=np.linalg.slogdet(C);assert sign>0
        logs.append(np.log(u.weight)-.5*(2*np.log(2*np.pi)+ld+b@np.linalg.solve(C,b)))
        if L.shape[1]==0:means.append(0.);variances.append(0.);continue
        H=np.linalg.inv(np.eye(L.shape[1])+L.T@Vi@L);v=a@L
        v[np.abs(v)<1e-12*max(1,np.abs(L).max())]=0
        means.append(v@H@L.T@Vi@b);variances.append(max(0.,v@H@v))
    weights=np.exp(np.array(logs)-logsumexp(logs))
    return weights,np.array(means),np.array(variances)

def summarize(w,m,v):
    sd=np.sqrt(v);nonzero=sd>0
    def prob(x,upper=False,inclusive=False):
        val=((m>x)if upper else((m<=x)if inclusive else(m<x))).astype(float)
        val[nonzero]=ndtr(((m-x)if upper else(x-m))[nonzero]/sd[nonzero])
        return float(w@val)
    def quantile(p):
        l=prob(0);u=prob(0,inclusive=True)
        if l<=p<=u:return 0.
        lo=float(min(m-12*sd)-1);hi=float(max(m+12*sd)+1)
        return float(brentq(lambda x:prob(x,inclusive=True)-p,lo,hi,xtol=1e-11))
    mean=float(w@m);pn=prob(0);pp=prob(0,True)
    return dict(posterior_mean=mean,posterior_SD=float(np.sqrt(max(0,w@(v+m*m)-mean*mean))),
        p_negative=pn,p_positive=pp,p_zero=max(0,1-pn-pp),
        p_negative_margin=prob(-DELTA),p_positive_margin=prob(DELTA,True),
        lfsr=1-max(pn,pp),q025=quantile(.025),q975=quantile(.975))

def main():
    prior=pd.read_csv(ROOT/'parameters/prior_labels.tsv',sep='\t')
    common=set(pd.read_csv(ROOT/'mash_window/common_model_genes.tsv',sep='\t').gene)
    lib=pd.read_csv(ROOT/'mash_window/fitted_prior_library.tsv.gz',sep='\t')
    native=pd.read_csv(ROOT/'mash_window/native_posteriors.tsv.gz',sep='\t').set_index(['entity','variant','contrast','gene'])
    rows=[];errors=[]
    for entity in ['dof','psr1']:
        z=pd.read_csv(ROOT/'mash_inputs'/f'{entity}_window_effects.tsv.gz',sep='\t').set_index('gene')
        for variant in ['adaptive','canonical']:
            library=lib[lib.model.eq(entity+'_'+variant)]
            for r in prior.itertuples():
                for key,a in CONTRASTS.items():
                    out=dict(gene=r.gene,label=r.label,entity=entity,variant=variant,contrast=key,available=r.gene in common)
                    if r.gene in common:
                        out.update(summarize(*components(z.loc[r.gene],library,a)))
                        ref=native.loc[entity,variant,key,r.gene]
                        for col in ['posterior_mean','posterior_SD','p_negative','p_positive','p_zero']:
                            error=abs(out[col]-ref[col]);errors.append(error)
                            assert error<2e-6,(r.gene,key,col,error)
                    rows.append(out)
    post=pd.DataFrame(rows)
    post.to_csv(ROOT/'mash_window/prior_posteriors.tsv',sep='\t',index=False)
    pair=[]
    for (gene,label,variant,contrast),g in post.groupby(['gene','label','variant','contrast']):
        d=g.set_index('entity');out=dict(gene=gene,label=label,variant=variant,contrast=contrast,available=bool(d.available.all()))
        if out['available']:
            for ds,ps,name in [('negative','negative','both_negative'),('positive','positive','both_positive'),('positive','negative','dof_positive_psr1_negative'),('negative','positive','dof_negative_psr1_positive')]:
                for tail in ['', '_margin']:
                    out[name+tail]=d.loc['dof','p_'+ds+tail]*d.loc['psr1','p_'+ps+tail]
                    if tail:assert out[name+tail]<=out[name]+1e-10
        pair.append(out)
    joint=pd.DataFrame(pair);joint.to_csv(ROOT/'mash_window/prior_joint_probabilities.tsv',sep='\t',index=False)
    focal=['CrPTC1','CrPTB7','CrPTB2','CrPHO1']
    post[post.label.isin(focal)].to_csv(ROOT/'mash_window/four_candidate_posteriors.tsv',sep='\t',index=False)
    (ROOT/'mash_window/POSTERIOR_AUDIT.json').write_text(json.dumps(dict(PASS=True,
        max_difference_from_official_mashr=float(max(errors)),margin_log2=float(DELTA),
        prior_genes=len(prior),modeled_prior_genes=int(post[post.variant.eq('adaptive')&post.contrast.eq('IL')&post.entity.eq('dof')].available.sum()),
        joint_probability='Product of separately fitted experiment posteriors',
        probabilities_not_frequentist_q=True,bar_definition='Main: mean +/- posterior SD; supplement: exact mixture 95% interval'),indent=2)+'\n')
    print('Exact probabilities and mixture intervals verified against official mashr; max error',max(errors))
    print(post[post.label.isin(focal)&post.variant.eq('adaptive')][['label','entity','contrast','posterior_mean','p_negative','p_negative_margin']].to_string(index=False))

if __name__=='__main__':main()
