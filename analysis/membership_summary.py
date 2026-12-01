"""Summarize fixed-input threshold sensitivity without functional enrichment."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

import sys
ROOT=Path(sys.argv[1]).resolve(strict=True)
T=[.3,.4,.5]
MODS=[f'WT_M{i:02d}' for i in range(1,10)]
def read(p): return pd.read_csv(ROOT/p,sep='\t',low_memory=False)
def write(d,p):
    path=ROOT/p; path.parent.mkdir(parents=True,exist_ok=True)
    d.to_csv(path,sep='\t',index=False,na_rep='NA')
def truth(s): return s.astype(str).str.lower().eq('true')
def band(u): return pd.cut(u,[-np.inf,.3,.4,.5,np.inf],right=False,labels=['below_0.3','0.3_to_0.4','0.4_to_0.5','at_least_0.5']).astype(str)

for mode in ['STABILITY','FATE','CURVES']:
    if not (ROOT/f'membership/{mode}_COMPLETE.txt').is_file(): raise RuntimeError('Incomplete: '+mode)
a=read('clusters/C9_assignments.tsv.gz').drop(columns=['core','display_module'],errors='ignore')
assert a.gene.is_unique and len(a)==3868
a['membership_band']=band(a.max_membership)
wt=read('membership/WT_resample_assignments.tsv.gz')
wt['same_module']=truth(wt.same_module)
assert len(wt)==100*len(a) and not wt.duplicated(['resample','gene']).any()
st=wt.groupby('gene').same_module.mean().rename('WT_argmax_retention').reset_index()
a=a.merge(st,on='gene',validate='one_to_one')
for t in T:
    d=wt.assign(pass_core=wt.same_module & wt.resampled_max_membership.ge(t))
    st=d.groupby('gene').pass_core.mean().rename(f'WT_same_core_retention_mu{int(t*10)}').reset_index()
    a=a.merge(st,on='gene',validate='one_to_one')
write(a,'membership/gene_membership_and_stability.tsv.gz')

coverage=[]
for t in T:
    for m in ['ALL']+MODS:
        d=a if m=='ALL' else a[a.hard_module.eq(m)]
        c=d[d.max_membership.ge(t)]
        coverage.append(dict(threshold=t,module=m,n_argmax=len(d),n_core=len(c),
            coverage=len(c)/len(d),mean_argmax_retention=c.WT_argmax_retention.mean(),
            median_argmax_retention=c.WT_argmax_retention.median(),
            fraction_argmax_retention_ge_0p8=c.WT_argmax_retention.ge(.8).mean(),
            fraction_argmax_retention_ge_0p9=c.WT_argmax_retention.ge(.9).mean(),
            mean_same_core_retention=c[f'WT_same_core_retention_mu{int(t*10)}'].mean()))
        if m!='ALL':
            dest=ROOT/f'membership/gene_lists/mu0p{int(t*10)}/{m}.txt';dest.parent.mkdir(parents=True,exist_ok=True)
            dest.write_text(''.join(g+'\n' for g in sorted(c.gene)),encoding='utf-8')
coverage=pd.DataFrame(coverage);write(coverage,'membership/summary/core_coverage_and_stability.tsv')
bs=[]
for m in ['ALL']+MODS:
    d=a if m=='ALL' else a[a.hard_module.eq(m)]
    for b,x in d.groupby('membership_band'):
        bs.append(dict(module=m,membership_band=b,n=len(x),
            mean_argmax_retention=x.WT_argmax_retention.mean(),median_argmax_retention=x.WT_argmax_retention.median(),
            fraction_retention_ge_0p8=x.WT_argmax_retention.ge(.8).mean()))
write(pd.DataFrame(bs),'membership/summary/membership_band_stability.tsv')

rs=read('membership/WT_core_stability_replicates.tsv')
stab=rs.groupby(['threshold','module']).agg(
    mean_core_jaccard=('core_jaccard','mean'),median_core_jaccard=('core_jaccard','median'),
    core_jaccard_q10=('core_jaccard',lambda x:x.quantile(.1)),core_jaccard_q90=('core_jaccard',lambda x:x.quantile(.9)),
    mean_same_module_retention=('same_module_retention','mean'),
    mean_same_core_retention=('same_core_retention','mean')).reset_index()
write(stab,'membership/summary/WT_module_stability.tsv')
paired=[]
for metric in ['core_jaccard','same_module_retention','same_core_retention']:
    for m in MODS:
        p=rs[rs.module.eq(m)].pivot(index='resample',columns='threshold',values=metric)
        for low,high in [(.3,.4),(.4,.5)]:
            diff=p[high]-p[low]
            paired.append(dict(module=m,metric=metric,lower=low,higher=high,
                mean_difference=diff.mean(),median_difference=diff.median(),
                fraction_resamples_higher_improves=diff.gt(0).mean(),
                q10=diff.quantile(.1),q90=diff.quantile(.9)))
write(pd.DataFrame(paired),'membership/summary/WT_paired_threshold_differences.tsv')

p=read('mash_single/regular_dof_only.tsv.gz')
late=read('mash_single/regular_dof_only_late_exact.tsv.gz');late['contrast']='I_WINDOW_late'
assert p.contrast.nunique()==5
p=pd.concat([p,late],ignore_index=True).merge(a[['gene','hard_module','max_membership','membership_band']],on='gene',validate='many_to_one')
assert not p.duplicated(['gene','contrast']).any()
write(p,'membership/frozen_model_posteriors_with_membership.tsv.gz')
def model_summary(x):
    return dict(n_model=len(x),median_posterior_effect=x.posterior_mean.median(),
       n_negative_95=int(x.p_negative.ge(.95).sum()),n_positive_95=int(x.p_positive.ge(.95).sum()),
       negative_95_fraction=x.p_negative.ge(.95).mean(),positive_95_fraction=x.p_positive.ge(.95).mean())
model=[]
for t in T:
    for (m,c),d in p[p.max_membership.ge(t)].groupby(['hard_module','contrast']):
        model.append(dict(threshold=t,module=m,contrast=c,**model_summary(d)))
model=pd.DataFrame(model);write(model,'membership/summary/module_posterior_sensitivity.tsv')
byband=[]
for (m,c,b),d in p.groupby(['hard_module','contrast','membership_band']):
    byband.append(dict(module=m,contrast=c,membership_band=b,**model_summary(d)))
write(pd.DataFrame(byband),'membership/summary/membership_band_posteriors.tsv')

f=read('membership/fate_primary.tsv.gz');fs=read('membership/fate_summary.tsv')
cur=read('membership/individual_curve_metrics.tsv.gz')
assert cur.gene.is_unique and len(cur)==3098
f=f.merge(cur,on=['gene','module'],validate='many_to_one')
write(f,'membership/fate_and_individual_curve_ledger.tsv.gz')
rows=[]
for (t,m),d in f.groupby(['threshold','module']):
    rows.append(dict(threshold=t,module=m,n=len(d),
        inherited_nonconserved_fraction=d.inherited_fate.ne('Conserved').mean(),
        individual_nonconserved_fraction=d.paired_fate.ne('Conserved').mean(),
        parent_nonconserved_fraction=d.parent_fate.ne('Conserved').mean(),
        inherited_individual_binary_agreement=d.inherited_fate.eq('Conserved').eq(d.paired_fate.eq('Conserved')).mean()))
fs=fs.merge(pd.DataFrame(rows),on=['threshold','module'],validate='one_to_one')
fr=read('membership/fate_resamples.tsv.gz')
for n in ['exact_agreement','binary_agreement','evaluable']: fr[n]=truth(fr[n])
frs=fr.groupby(['threshold','module']).agg(
    culture_inherited_exact_agreement=('exact_agreement','mean'),
    culture_inherited_binary_agreement=('binary_agreement','mean'),
    culture_evaluable_fraction=('evaluable','mean')).reset_index()
fr_summary=fr.groupby(['threshold','module','resample']).agg(
    nonconserved_fraction=('resampled_fate',lambda x:((x!='Conserved')&(x!='Not_evaluable')).mean()),
    evaluable_n=('evaluable','sum'),binary_agreement=('binary_agreement','mean')).reset_index()
write(fr_summary,'membership/summary/fate_culture_replicate_summary.tsv')
frq=fr_summary.groupby(['threshold','module']).agg(
    culture_nonconserved_q10=('nonconserved_fraction',lambda x:x.quantile(.1)),
    culture_nonconserved_q90=('nonconserved_fraction',lambda x:x.quantile(.9))).reset_index()
seeds=read('membership/fate_seeds.tsv')
ss=seeds.groupby(['threshold','module']).agg(seed_inherited_binary_agreement=('inherited_binary_agreement','mean'),
    seed_nonconserved_q10=('nonconserved_fraction',lambda x:x.quantile(.1)),
    seed_nonconserved_q90=('nonconserved_fraction',lambda x:x.quantile(.9))).reset_index()
fs=fs.merge(frs,on=['threshold','module']).merge(frq,on=['threshold','module']).merge(ss,on=['threshold','module'])
write(fs,'membership/summary/fate_threshold_sensitivity.tsv')
switch=[]
for small,large in [(.5,.4),(.4,.3),(.5,.3)]:
    before=f[f.threshold.eq(small)];after=f[f.threshold.eq(large)]
    q=before.merge(after,on=['gene','module'],suffixes=('_before','_after'),validate='one_to_one')
    assert len(q)==len(before)
    for m,d in q.groupby('module'):
        switch.append(dict(module=m,old_threshold=small,new_threshold=large,n_retained=len(d),
          inherited_exact_switches=int(d.inherited_fate_before.ne(d.inherited_fate_after).sum()),
          inherited_binary_switches=int(d.inherited_fate_before.eq('Conserved').ne(d.inherited_fate_after.eq('Conserved')).sum()),
          individual_exact_switches=int(d.paired_fate_before.ne(d.paired_fate_after).sum())))
write(pd.DataFrame(switch),'membership/summary/retained_gene_label_switches.tsv')

print('Completed the three core thresholds across nine WT modules.')
