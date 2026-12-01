"""Current 30+30-library anchor expression screen for Figure 3A.

All 45 phosphate-prior loci plus CrDOF are landmarks; eligible landmarks are
screened against every common expression-eligible gene. Positive correlations,
thresholds and bootstrap design retain the previous A method. The current PSR1
header-source term is estimated conditional on genotype x time and removed
before genotype centering. This is not a directed GRN or an edge-FDR test.
"""
import json,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from threadpoolctl import threadpool_limits

import os
ROOT=Path(os.environ['DOF_RUN'])
OUT=ROOT/'network'
FOCALS={'Cre12.g521150':'DOF','Cre12.g495100':'PSR1'}
PROJECTS=['dof','psr1']
def read(n):return pd.read_csv(ROOT/n,sep='\t',low_memory=False)
def write(d,n):d.to_csv(OUT/n,sep='\t',index=False,float_format='%.12g')
def log(s):print(time.strftime('%H:%M:%S')+' '+s,flush=True)
def center(x,g):
    y=np.asarray(x,float).copy()
    for v in np.unique(g):
        k=g==v;y[k]-=y[k].mean(axis=0)
    return y
def adjust(x,s,remove_time=False,source=True):
    """Conditional source coefficient, then remove only genotype means.

    Source-centering uses the grand source frequency. Full balanced input has
    identical source frequency in every biological cell, hence cell means are
    unchanged. Resampling can unbalance these frequencies; correction then
    estimates cell means at the common source frequency, not raw cell means.
    """
    cell=(s.genotype.astype(str)+'_'+s.hour.astype(str)).to_numpy()
    y=np.asarray(x,float).copy()
    if source and 'header_source' in s and s.header_source.nunique()>1:
        if set(s.header_source)!={'E_ID','Illumina_ID'}:raise ValueError('Unexpected source labels')
        a=s.header_source.eq('Illumina_ID').to_numpy(float)
        ar=center(a[:,None],cell)[:,0];den=ar@ar
        if den<=1e-10:raise ValueError('Unidentifiable source coefficient in resample')
        beta=ar@y/den
        y-=(a-a.mean())[:,None]*beta[None,:]
    return center(y,cell if remove_time else s.genotype.to_numpy())
def standard(x):
    z=x-x.mean(axis=0);den=np.sqrt((z*z).sum(axis=0));valid=den>1e-10
    return np.divide(z,den,out=np.zeros_like(z),where=valid),valid
def pair_r(x,ai,ar,b):
    z,v=standard(x);r=np.clip((z[:,ai].T@z)[ar,b],-1,1)
    r[~v[ai[ar]]|~v[b]]=np.nan
    return r
def boot_batch(x,s,ai,ar,b,seeds,cut):
    cells=list(s.groupby(['genotype','hour'],sort=True).indices.values())
    total=np.zeros(len(b),np.int32);valid=0;skipped=[]
    for seed in seeds:
        rng=np.random.default_rng(seed)
        take=np.concatenate([rng.choice(c,len(c),replace=True)for c in cells])
        ss=s.iloc[take].reset_index(drop=True)
        try:y=adjust(x[take],ss)
        except ValueError:
            skipped.append(seed);continue
        total+=pair_r(y,ai,ar,b)>=cut;valid+=1
    return total,valid,skipped

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    cfg=json.loads((ROOT/'parameters/network.json').read_text())
    cfg['workers']=int(os.environ.get('DOF_WORKERS', cfg['workers']))
    pri=read('parameters/phosphate.tsv')
    anchors=sorted(set(pri.gene)|set(FOCALS));assert len(pri)==45 and len(anchors)==46
    samples={p:read(f'metadata/{p}_samples.tsv')for p in PROJECTS}
    mats={p:read('models/'+{'dof':'dof_fragments','psr1':'psr1_source'}[p]+'/normalized_counts.tsv.gz').set_index('gene')for p in PROJECTS}
    for p,s in samples.items():
        assert len(s)==30 and s.groupby(['genotype','hour']).size().eq(3).all()
        assert set(s.hour)=={0,3,6,12,24} and s['sample'].is_unique
        mats[p]=mats[p].loc[:,s['sample']]
    common=mats['dof'].index.intersection(mats['psr1'].index).sort_values()
    audit=pd.DataFrame(index=common);good=np.ones(len(common),bool)
    for p in PROJECTS:
        v=mats[p].loc[common].to_numpy(float);z=adjust(np.log2(v.T+1),samples[p])
        audit[p+'_mean']=v.mean(axis=1)
        audit[p+'_detected_fraction']=(v>=cfg['detection_count']).mean(axis=1)
        audit[p+'_within_genotype_sd']=z.std(axis=0)
        audit[p+'_eligible']=(v.mean(axis=1)>=cfg['min_mean_normalized_count'])&((v>=cfg['detection_count']).mean(axis=1)>=cfg['minimum_detected_fraction'])&(z.std(axis=0)>1e-5)
        good&=audit[p+'_eligible'].to_numpy()
    audit['eligible_both']=good;audit['fixed_anchor']=audit.index.isin(anchors);audit.index.name='gene'
    write(audit.reset_index(),'expression_eligibility.tsv.gz')
    genes=common[good].to_numpy();ix={g:i for i,g in enumerate(genes)}
    eligible=[g for g in anchors if g in ix];ai=np.array([ix[g]for g in eligible])
    aa=np.repeat(ai,len(genes));bb=np.tile(np.arange(len(genes)),len(ai))
    keep=(aa!=bb)&(~np.isin(bb,ai)|(aa<bb));aa,bb=aa[keep],bb[keep]
    ri={v:i for i,v in enumerate(ai)};ar=np.array([ri[v]for v in aa])
    screen=pd.DataFrame({'source':genes[np.minimum(aa,bb)],'target':genes[np.maximum(aa,bb)]})
    xs={p:np.log2(mats[p].loc[genes].to_numpy(float).T+1)for p in PROJECTS}
    for p in PROJECTS:screen[p+'_r']=pair_r(adjust(xs[p],samples[p]),ai,ar,bb)
    candidate=(screen.dof_r>=cfg['candidate_min_r'])|(screen.psr1_r>=cfg['candidate_min_r'])
    screen['entered_stability_screen']=candidate;write(screen,'all_anchor_correlations.tsv.gz')
    edges=screen.loc[candidate].drop(columns='entered_stability_screen').reset_index(drop=True)
    car,cb=ar[candidate],bb[candidate]
    log(f'{len(genes)} eligible common genes; {len(eligible)}/46 eligible landmarks; {len(screen)} pairs; {len(edges)} stability candidates')
    bs={}
    for pi,p in enumerate(PROJECTS):
        x,s=xs[p],samples[p]
        seeds=[cfg['seed']+pi*1000000+i for i in range(cfg['bootstrap_repeats'])]
        chunks=[seeds[i:i+25]for i in range(0,len(seeds),25)]
        total=np.zeros(len(edges),np.int64);valid=0;skipped=[]
        log(f'{p}: {len(seeds)} genotype x time-stratified resamples; source refitted within each draw')
        with ThreadPoolExecutor(max_workers=cfg['workers'])as pool:
            for count,n,skip in pool.map(lambda ss:boot_batch(x,s,ai,car,cb,ss,cfg['edge_min_r']),chunks):
                total+=count;valid+=n;skipped.extend(skip)
        assert valid>=.99*len(seeds)
        edges[p+'_bootstrap_frequency']=total/valid
        bs[p]=dict(requested=len(seeds),valid=valid,unidentifiable_source_seeds=skipped)
        leave=[]
        for h in sorted(s.hour.unique()):
            k=s.hour.to_numpy()!=h;r=pair_r(adjust(x[k],s.loc[k]),ai,car,cb)
            edges[f'{p}_loto_without_{h}h']=r;leave.append(r)
        edges[p+'_loto_frequency']=(np.array(leave)>=cfg['loto_min_r']).mean(axis=0)
        edges[p+'_raw_r']=pair_r(x,ai,car,cb)
        edges[p+'_spearman']=pair_r(rankdata(adjust(x,s),axis=0),ai,car,cb)
        edges[p+'_within_cell_r']=pair_r(adjust(x,s,remove_time=True),ai,car,cb)
        for gt in sorted(s.genotype.unique()):
            k=s.genotype.to_numpy()==gt;edges[p+'_'+str(gt)+'_r']=pair_r(adjust(x[k],s.loc[k]),ai,car,cb)
        if p=='psr1':
            edges['psr1_without_source_r']=pair_r(adjust(x,s,source=False),ai,car,cb)
            k=s.header_source.eq('E_ID').to_numpy()
            edges['psr1_E_only_r']=pair_r(adjust(x[k],s.loc[k]),ai,car,cb)
        edges[p+'_selected']=(edges[p+'_r']>=cfg['edge_min_r'])&(edges[p+'_bootstrap_frequency']>=cfg['bootstrap_min_frequency'])&(edges[p+'_loto_frequency']>=cfg['loto_min_fraction'])
        log(f'{p}: {int(edges[p+"_selected"].sum())} associations passed; valid bootstrap draws {valid}')
    d,p=edges.dof_selected,edges.psr1_selected
    edges['layer']=np.select([d&p,d&~p,~d&p],['shared','dof_experiment','psr1_experiment'],default='not_selected')
    edges['support_score']=np.where(d&p,np.minimum(edges.dof_r,edges.psr1_r),np.maximum(edges.dof_r*d,edges.psr1_r*p))
    edges['edge_type']='positive_expression_association';edges['direct_binding_evidence']=False
    write(edges,'anchor_candidate_edges.tsv.gz')
    passed=edges[edges.layer.ne('not_selected')].copy();write(passed,'anchor_passed_edges.tsv.gz')
    a=pd.DataFrame({'gene':anchors}).merge(pri,on='gene',how='left').merge(audit.reset_index(),on='gene',how='left')
    a['is_focal']=a.gene.isin(FOCALS);a['phosphate_prior']=a.gene.isin(pri.gene)
    a['label']=a.gene.map(FOCALS).fillna(a.prior_symbol)
    a['eligible_both']=a.eligible_both.fillna(False).astype(bool)
    for layer in ['shared','dof_experiment','psr1_experiment']:
        q=passed[passed.layer.eq(layer)];deg=pd.concat([q.source,q.target]).value_counts()
        a[layer+'_degree']=a.gene.map(deg).fillna(0).astype(int)
    a['total_degree']=a[[k+'_degree'for k in ['shared','dof_experiment','psr1_experiment']]].sum(axis=1)
    a['status']=np.select([~a.gene.isin(common),~a.eligible_both,a.total_degree.eq(0)],['absent_from_common_expression','fails_expression_filter','eligible_no_passed_edge'],default='association_detected')
    write(a,'anchor_coverage.tsv')
    diagnostics=[]
    for p in PROJECTS:
        z=passed[passed[p+'_selected']]
        diagnostics.append(dict(project=p,passed_associations=len(z),median_centered_r=float(z[p+'_r'].median()),median_cell_residual_r=float(z[p+'_within_cell_r'].median()),fraction_cell_residual_r_ge_0p5=float(z[p+'_within_cell_r'].ge(.5).mean())))
    write(pd.DataFrame(diagnostics),'time_driver_diagnostic.tsv')
    sens=[]
    for cut in [.65,.7,.75,.8]:
        for freq in [.7,.8,.9]:
            d=(edges.dof_r>=cut)&(edges.dof_bootstrap_frequency>=freq)&(edges.dof_loto_frequency>=.8)
            p=(edges.psr1_r>=cut)&(edges.psr1_bootstrap_frequency>=freq)&(edges.psr1_loto_frequency>=.8)
            sens.append(dict(r_cut=cut,bootstrap_frequency_cut=freq,bootstrap_event_r=cfg['edge_min_r'],dof=int(d.sum()),psr1=int(p.sum()),both=int((d&p).sum()),union=int((d|p).sum())))
    write(pd.DataFrame(sens),'threshold_sensitivity.tsv')
    summary=dict(status='complete',n_samples={p:len(samples[p])for p in PROJECTS},eligible_genes=len(genes),fixed_anchor_count=46,phosphate_prior_count=45,eligible_anchor_count=len(eligible),tested_pairs=len(screen),stability_candidates=len(edges),passed_union=len(passed),passed_layers=passed.layer.value_counts().to_dict(),anchors_with_edges=int(a.total_degree.gt(0).sum()),config=cfg,bootstrap=bs,new_DEG_fit=False,edge_FDR=False,negative_correlations_screened=False,source_adjustment='PSR1 FASTQ-header class coefficient estimated conditional on genotype x time on log2 normalized fragments + 1, subtracted at common source frequency; genotype means then removed',input_version='Current dof_fragments and psr1_source; 30 libraries per experiment')
    (ROOT/'network/NETWORK_COMPUTE.json').write_text(json.dumps(summary,indent=2)+'\n')
    log(json.dumps({k:summary[k]for k in ['passed_union','passed_layers','anchors_with_edges']}))

if __name__=='__main__':
    with threadpool_limits(limits=1):main()
