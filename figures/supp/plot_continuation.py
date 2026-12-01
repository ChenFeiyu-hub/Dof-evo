from plotenv import plot_data, plot_output, plot_font
"""Figure 1 supplements S5 through S8, drawn from frozen inputs."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from scipy.stats import spearmanr
import draw_figures as g
from gene_labels import gene_label, format_figure_mutants

ROOT=g.ROOT
NEG='#BE7097'; POS='#4B9D98'; ZERO='#FAFAF8'
BGI={'B':'#7A6A9B','G':'#6D8794','I':'#B8864B'}
CM=LinearSegmentedColormap.from_list('signed_effect',[NEG,ZERO,POS])
EXP=LinearSegmentedColormap.from_list('expression',['#4085AA','#FCFCF7','#C89843'])
CUTS=[.3,.4,.5]
CUTCOL={.3:'#9EABB4',.4:'#286B9A',.5:'#B48C42'}
CS=['B','GE','GL','IE','IL','IL_minus_IE']
CL=['B','GE','GL','IE','IL','IL-IE']

def read(p): return g.read(p)
def ax(f,*args): return g.axmm(f,*args)
def text(f,*args,**kw): return g.text(f,*args,**kw)
def title(f,letter,x,y,label):
    g.letter(f,x,y,letter);text(f,x+13,y,label,fontsize=7.7)
def finish(f,name):
    format_figure_mutants(f)
    g.finish(f,name)
def grid(a):
    a.yaxis.grid(True,color='#E5EBEE',lw=.4);a.set_axisbelow(True)
def heat(a,values,cmap=CM,low=-1,high=1,edges=False):
    v=np.asarray(values,float);cmap=cmap.copy();cmap.set_bad('#D6DADD')
    a.pcolormesh(np.arange(v.shape[1]+1),np.arange(v.shape[0]+1),np.ma.masked_invalid(v),
        cmap=cmap,vmin=low,vmax=high,edgecolors='white' if edges else 'face',
        linewidth=.2 if edges else .08,antialiased=False,rasterized=False)
    a.set_xlim(0,v.shape[1]);a.set_ylim(v.shape[0],0);a.spines[:].set_visible(False)
    a.tick_params(length=0,pad=3)
def cbar(f,x,y,cmap,lo,hi,label,ticks=None):
    a=ax(f,x,y,17.5,1.6)
    c=f.colorbar(plt.cm.ScalarMappable(norm=Normalize(lo,hi),cmap=cmap),cax=a,orientation='horizontal')
    if ticks is not None:c.set_ticks(ticks)
    c.ax.tick_params(labelsize=6.2,length=1.2,pad=1);c.outline.set_linewidth(.35)
    c.solids.set_rasterized(False);c.solids.set_edgecolor('face')
    text(f,x,y-5,label,fontsize=6.3)
    return c
def header(f,x,y,w,label,color=g.INK,italic=False):
    text(f,x+w/2,y,label,ha='center',fontsize=6.6,color=color,
        fontstyle='italic' if italic else 'normal')
    f.add_artist(Line2D([(x+.7)/g.W,(x+w-.7)/g.W],[1-(y+3.4)/g.H]*2,
        transform=f.transFigure,color=color,lw=.65,solid_capstyle='butt'))
def category(c):return 'B' if c=='B' else 'G' if c.startswith('G') else 'I'

def s5():
    f=g.page()
    cov=read('sensitivity/core_coverage_and_stability.tsv')
    band=read('sensitivity/membership_band_stability.tsv')
    st=read('sensitivity/WT_module_stability.tsv')
    post=read('sensitivity/module_posterior_sensitivity.tsv')
    fate=read('sensitivity/fate_threshold_sensitivity.tsv')
    title(f,'A',16,17,'Coverage and assignment retention')
    a=ax(f,32,29,64,33);q=cov[cov.module.eq('ALL')].set_index('threshold').loc[CUTS]
    a.bar(range(3),100*q.coverage,color='#BDD0DB',width=.52,label='Core coverage')
    a.plot(range(3),100*q.mean_argmax_retention,'o-',color=g.WT,lw=.9,ms=3,label='Assignment retention')
    for i,r in enumerate(q.itertuples()):
        a.text(i,100*r.coverage-3,f'{r.n_core:,}\n{100*r.coverage:.1f}%',ha='center',va='top',fontsize=6.2)
        a.text(i,100*r.mean_argmax_retention+3,f'{100*r.mean_argmax_retention:.1f}%',ha='center',fontsize=6.2)
    a.set_xticks(range(3),['0.3','0.4','0.5']);a.set_xlabel('Core membership threshold',labelpad=2,fontsize=6.5)
    a.set_ylim(0,112);a.set_yticks([0,50,100]);a.set_ylabel('Genes (%)',fontsize=6.6);grid(a)
    f.legend(handles=[Patch(color='#BDD0DB',label='Core coverage'),Line2D([],[],color=g.WT,marker='o',ms=3,lw=.7,label='Assignment retention')],
        loc='upper left',bbox_to_anchor=(29/g.W,1-74/g.H),frameon=False,ncol=1,fontsize=6.1,borderaxespad=0,handlelength=1.2,labelspacing=.2)
    title(f,'B',115,17,'Membership-band retention')
    b=ax(f,130,29,63,33)
    bands=['0.3_to_0.4','0.4_to_0.5','at_least_0.5'];mods=['ALL','WT_M08','WT_M09']
    for j,ba in enumerate(bands):
        d=band[band.membership_band.eq(ba)].set_index('module').loc[mods]
        xx=np.arange(3)+(j-1)*.24;v=d.mean_argmax_retention.to_numpy()*100
        b.bar(xx,v,width=.22,color=CUTCOL[CUTS[j]])
        for x,vv in zip(xx,v):b.text(x,vv+2,f'{vv:.0f}',ha='center',fontsize=6.1)
    b.set_xticks(range(3),['All','M08','M09']);b.set_ylim(0,112);b.set_yticks([0,50,100]);b.set_ylabel('Assignment retention (%)',fontsize=6.6);grid(b)
    f.legend(handles=[Patch(color=CUTCOL[t],label=lab) for t,lab in zip(CUTS,['0.3 <= mu < 0.4','0.4 <= mu < 0.5','mu >= 0.5'])],
        loc='upper left',bbox_to_anchor=(129/g.W,1-69/g.H),frameon=False,ncol=1,fontsize=6.1,borderaxespad=0,handlelength=1,labelspacing=.15)
    title(f,'C',16,88,'Core-set Jaccard')
    c=ax(f,40,102,38,38)
    vals=st.pivot(index='module',columns='threshold',values='mean_core_jaccard').loc[g.MODS,CUTS]
    heat(c,vals,plt.get_cmap('Blues'),0,1,True)
    c.set_xticks(np.arange(3)+.5,['0.3','0.4','0.5']);c.xaxis.tick_top();c.set_yticks(np.arange(9)+.5,[m[3:] for m in g.MODS],fontsize=6.3)
    for i in range(9):
        for j in range(3):c.text(j+.5,i+.5,f'{vals.iloc[i,j]:.2f}',ha='center',va='center',fontsize=6.2,color='white' if vals.iloc[i,j]>.65 else g.INK)
    cbar(f,84,134,plt.get_cmap('Blues'),0,1,'Mean',[0,1])
    title(f,'D',115,88,'Posterior-summary sensitivity')
    d=ax(f,135,102,58,38)
    piv=post.pivot(index=['module','contrast'],columns='threshold',values='median_posterior_effect')
    lim=max(abs(piv.to_numpy()).max(),.8)*1.12
    d.plot([-lim,lim],[-lim,lim],color='#A7B3BC',ls='--',lw=.6,zorder=0)
    for t,mark in [(.3,'o'),(.5,'^')]:d.scatter(piv[.4],piv[t],s=10,marker=mark,c=CUTCOL[t],edgecolor='white',lw=.2,label=f'mu >= {t}')
    d.set_xlim(-lim,lim);d.set_ylim(-lim,lim);d.set_xticks([-.5,0,.5]);d.set_yticks([-.5,0,.5])
    d.set_xlabel('Median at mu >= 0.4',fontsize=6.4,labelpad=2);d.set_ylabel('Median at alternative threshold',fontsize=6.4,labelpad=2)
    d.legend(frameon=False,fontsize=6.2,loc='upper left',handletextpad=.3,borderpad=0)
    title(f,'E',16,150,'Fate sensitivity across all nine modules')
    f.legend(handles=[Line2D([],[],color=g.WT,marker='o',lw=.8,ms=2.7,label='Inherited subgroup label'),Line2D([],[],color='#8C969D',marker='s',lw=.75,ms=2.5,ls='--',label='Individual paired curves')],
        loc='upper left',bbox_to_anchor=(33/g.W,1-156/g.H),frameon=False,ncol=2,fontsize=6.2,borderaxespad=0,columnspacing=1.5,handlelength=1.6)
    for i,m in enumerate(g.MODS):
        col,row=i%3,i//3;x=33+57*col;top=163+38*row
        q=fate[fate.module.eq(m)].set_index('threshold').loc[CUTS]
        text(f,x,top,m[3:],fontsize=7,fontweight='bold',color=g.MC[m])
        text(f,x+13,top,'k: '+ ' / '.join(str(int(v)) for v in q.c),fontsize=6.1)
        text(f,x,top+4,'n: '+ ' / '.join(str(int(v)) for v in q.n_core),fontsize=6.1)
        e=ax(f,x,top+10,43.5,22)
        e.plot(range(3),100*q.inherited_nonconserved_fraction,'o-',color=g.WT,lw=.85,ms=2.8,zorder=3)
        e.plot(range(3),100*q.individual_nonconserved_fraction,'s--',color='#8C969D',lw=.75,ms=2.5,zorder=2)
        e.set_ylim(-7,107);e.set_xlim(-.15,2.15);e.set_yticks([0,50,100],['0','50','100'] if col==0 else [])
        e.set_xticks(range(3),['0.3','0.4','0.5']);e.tick_params(labelsize=6.1,pad=2,length=1.5);grid(e)
    text(f,19,222,'Nonconserved genes (%)',rotation=90,va='center',ha='center',fontsize=6.5)
    text(f,111,278,'Core membership threshold',ha='center',fontsize=6.5)
    finish(f,'Supplementary_Figure_S5_membership_sensitivity.pdf')

def s6():
    """Validation plus six Figure-1E-style heatmap/support pairs on one A4 page."""
    f=g.page();cv=read('model_validation/filtered_cross_validation.tsv')
    p=cv.pivot(index='fold',columns='model',values='mean_log_predictive_density')
    title(f,'A',16,17,'Held-out-gene predictive scores')
    a=ax(f,33,29,65,32)
    models=['independent_times','fixed_covariance','adaptive_covariance'];colors=['#9DA9B3',g.WT,'#7A6A9B']
    for fold in p.index:a.plot(range(3),p.loc[fold,models],color='#C1CBD1',lw=.6,zorder=1)
    for i,(m,c) in enumerate(zip(models,colors)):
        a.scatter(np.repeat(i,3),p[m],s=14,c=c,edgecolor='white',lw=.35,zorder=3)
    a.set_xlim(-.3,2.3);a.set_xticks(range(3),['Independent\ntimes','Fixed\ncovariance','Adaptive\ncovariance'],fontsize=6.3)
    a.set_ylabel('Mean log predictive density',fontsize=6.6,labelpad=3)
    a.set_ylim(-5.97,-5.55);a.set_yticks([-5.9,-5.8,-5.7,-5.6]);grid(a)
    title(f,'B',116,17,'Adaptive model score gain')
    b=ax(f,143,29,48,32)
    for j,m in enumerate(models[:2]):
        for fold,dy,col in zip(p.index,[-.19,0,.19],['#6D8794','#286B9A','#7A6A9B']):
            value=p.loc[fold,'adaptive_covariance']-p.loc[fold,m]
            b.scatter(value,j+dy,c=col,s=11)
            b.annotate(f'{value:.3f}',(value,j+dy),xytext=(3,0),textcoords='offset points',va='center',fontsize=6.2)
    b.axvline(0,color='#99A8B1',lw=.6);b.set_xlim(-.005,.25);b.set_ylim(1.55,-.55)
    b.set_yticks([0,1],['vs independent','vs fixed'],fontsize=6.2);b.set_xticks([0,.1,.2]);b.set_xlabel('Gain per held-out gene',fontsize=6.4,labelpad=2)
    f.legend(handles=[Line2D([],[],marker='o',color=c,ls='none',ms=3,label=f'Fold {i}') for i,c in zip(p.index,['#6D8794','#286B9A','#7A6A9B'])],
        loc='upper left',bbox_to_anchor=(130/g.W,1-75/g.H),frameon=False,ncol=3,fontsize=6.1,borderaxespad=0,columnspacing=.8,handlelength=.8)
    fold=cv.drop_duplicates('fold').sort_values('fold')
    text(f,33,75,'Held-out genes: '+ ' / '.join(str(v) for v in fold.test_genes),fontsize=6.1)
    title(f,'C',16,86,'Model coverage within module cores')
    c=ax(f,30,99,85,40);s=read('module_summary.tsv').set_index('module').loc[g.MODS]
    c.bar(range(9),s.n_model,color=[g.MC[m] for m in g.MODS],width=.66)
    c.bar(range(9),s.n_core-s.n_model,bottom=s.n_model,color='#DDE3E7',width=.66)
    for i,r in enumerate(s.itertuples()):c.text(i,r.n_core+8,f'{r.n_model}/{r.n_core}',ha='center',fontsize=6)
    c.set_xticks(range(9),[m[3:] for m in g.MODS],fontsize=6.1);c.set_ylim(0,420);c.set_yticks([0,200,400]);c.set_ylabel('Core genes',fontsize=6.5,labelpad=3);grid(c)
    f.legend(handles=[Patch(color='#637E94',label='Model available'),Patch(color='#DDE3E7',label='Model unavailable')],
        loc='upper left',bbox_to_anchor=(30/g.W,1-148/g.H),frameon=False,ncol=1,fontsize=6.1,borderaxespad=0,labelspacing=.25,handlelength=1.1)
    title(f,'D',116,86,'Late-I prior sensitivity')
    a=ax(f,135,99,56,35);d=read('model/adaptive_fixed_late_comparison.tsv.gz')
    a.scatter(d.posterior_mean_fixed,d.posterior_mean_adaptive,s=1.8,color='#AAB6BF',alpha=.65,linewidths=0)
    for m in ['WT_M08','WT_M09']:
        q=d[d.hard_module.eq(m)];a.scatter(q.posterior_mean_fixed,q.posterior_mean_adaptive,s=3.5,c=g.MC[m],alpha=.8,linewidths=0)
    a.plot([-4,4],[-4,4],ls='--',lw=.5,color=g.INK);a.set_xlim(-4,4);a.set_ylim(-4,4);a.set_xticks([-4,0,4]);a.set_yticks([-4,0,4])
    a.set_xlabel('Fixed posterior mean',fontsize=6.3,labelpad=2);a.set_ylabel('Adaptive posterior mean',fontsize=6.3,labelpad=2)
    rho=spearmanr(d.posterior_mean_fixed,d.posterior_mean_adaptive).statistic
    a.text(.03,.96,f'n = {len(d):,}; r = {rho:.3f}',transform=a.transAxes,va='top',fontsize=6.1)
    text(f,126,147,'Negative support: fixed / adaptive',fontsize=6.1)
    for j,m in enumerate(['WT_M08','WT_M09']):
        q=d[d.hard_module.eq(m)];yy=152+j*4.5
        text(f,126,yy,m[3:],color=g.MC[m],fontsize=6.3)
        text(f,140,yy,f'{q.p_negative_fixed.ge(.95).sum()} / {q.p_negative_adaptive.ge(.95).sum()} of {len(q)}',fontsize=6.1)

    # S7 content is now panel E. Each contrast retains all nine modules and the
    # same heatmap-left / diverging-support-right grammar as main Figure 1E.
    title(f,'E',16,165,'Window effects and directional support')
    s=read('model/window_module_summary.tsv')
    displayed=[]
    for j,(contrast,label) in enumerate(zip(CS,CL)):
        col,row=j%3,j//3;left=16+61*col;top=183+52*row
        q=s[s.contrast.eq(contrast)].set_index('module').loc[g.MODS]
        header(f,left+11,top-9,45,label,BGI[category(contrast)])
        h=ax(f,left+11,top,10,31.5)
        heat(h,q[['median_posterior_effect']],CM,-1,1,True)
        h.set_yticks(np.arange(9)+.5,[m[3:] for m in g.MODS],fontsize=6.2)
        h.set_xticks([])
        for i,r in enumerate(q.itertuples()):
            h.text(.5,i+.5,f'{r.median_posterior_effect:+.2f}',ha='center',va='center',fontsize=6.1)
        b=ax(f,left+24,top,30,31.5)
        b.barh(np.arange(9)+.5,-100*q.negative/q.n_model,height=.70,color=NEG)
        b.barh(np.arange(9)+.5,100*q.positive/q.n_model,height=.70,color=POS)
        b.axvline(0,color=g.INK,lw=.45);b.set_xlim(-105,105);b.set_ylim(9,0)
        b.set_yticks([]);b.set_xticks([-80,0,80],['80','0','80'])
        b.tick_params(labelsize=6.1,pad=1.5,length=1.5)
        b.spines[['top','right','left']].set_visible(False)
        for i,r in enumerate(q.itertuples()):
            for sign,count,direction in [(-1,r.negative,'negative'),(1,r.positive,'positive')]:
                pct=100*count/r.n_model
                b.annotate(f'{pct:.1f}',(sign*pct,i+.5),xytext=(sign*2,0),textcoords='offset points',
                           ha='right' if sign<0 else 'left',va='center',fontsize=6,
                           annotation_clip=False,clip_on=False,
                           gid=f'S6E_{contrast}_{r.Index}_{direction}')
            displayed.append({'contrast':contrast,'module':r.Index,'n_model':int(r.n_model),
                'n_core':int(r.n_core),'median_posterior_effect':r.median_posterior_effect,
                'negative':int(r.negative),'positive':int(r.positive),'unresolved':int(r.unresolved),
                'negative_pct':100*r.negative/r.n_model,'positive_pct':100*r.positive/r.n_model,
                'row_in_block':i+1,'block_row':row+1,'block_column':col+1})
    cbar(f,28,277,CM,-1,1,'Median effect (log2)',[-1,0,1])
    f.legend(handles=[Patch(color=NEG,label='P(effect < 0) >= 0.95'),Patch(color=POS,label='P(effect > 0) >= 0.95')],
        loc='upper left',bbox_to_anchor=(83/g.W,1-275/g.H),frameon=False,ncol=2,fontsize=6.1,
        borderaxespad=0,columnspacing=1.3,handlelength=1.0)
    text(f,71,275,'Support (%)',fontsize=6.1,ha='right')
    pd.DataFrame(displayed).to_csv(plot_output()/'metadata/model/S6_window_display_values.tsv',sep='\t',index=False)
    finish(f,'Supplementary_Figure_S6_model_validation_and_window_posteriors.pdf')

def select_go(d):
    chosen=[]
    for ont in ['F','C']:
        terms=[]
        for mod in g.MODS:
            seen=set()
            for r in d[d.module.eq(mod)&d.term_type.eq(ont)&d.FDR.lt(.05)].sort_values(['FDR','GO_acc']).itertuples():
                hits=tuple(sorted(v.strip() for v in str(r.entries).split('//') if v.strip()))
                if hits in seen:continue
                seen.add(hits)
                if r.GO_acc not in terms:terms.append(r.GO_acc)
                if len(seen)==2:break
        for j,t in enumerate(terms):chosen.append({'ontology':ont,'GO_acc':t,'display_order':j,'selection':'two lowest-BY-FDR distinct-hit terms per module; union within ontology'})
    return pd.DataFrame(chosen)

def s7():
    f=g.page();d=read('go/all_returned_terms.tsv');sel=select_go(d)
    assert d.core_threshold.eq(.4).all()
    sel.to_csv(plot_output()/'metadata/go/supplement_display_selection.tsv',sep='\t',index=False)
    y=17;plotrows=[]
    for k,(ont,name) in enumerate([('F','Molecular function'),('C','Cellular component')]):
        terms=sel[sel.ontology.eq(ont)].sort_values('display_order').GO_acc.tolist()
        title(f,chr(65+k),16,y,name);top=y+14;h=len(terms)*6.45
        a=ax(f,94,top,96,h)
        labs=d.drop_duplicates('GO_acc').set_index('GO_acc').loc[terms].Term
        a.set_yticks(range(len(terms)),labs,fontsize=7.1)
        a.set_xticks(range(9),[m[3:] for m in g.MODS],fontsize=6.5);a.xaxis.tick_top()
        a.set_ylim(len(terms)-.5,-.5);a.set_xlim(-.5,8.5);a.tick_params(length=0,pad=3);a.spines[:].set_visible(False)
        a.grid(True,color='#E3E9ED',lw=.4);a.set_axisbelow(True)
        for j,t in enumerate(terms):
            for i,m in enumerate(g.MODS):
                r=d[d.GO_acc.eq(t)&d.module.eq(m)]
                if len(r) and r.iloc[0].FDR<.05:
                    r=r.iloc[0];a.scatter(i,j,s=8+.55*r.queryitem,
                        c=[plt.get_cmap('YlGnBu')(Normalize(1.30103,8)(min(8,-np.log10(r.FDR))))],
                        ec=g.INK,lw=.25,zorder=3)
                    plotrows.append(dict(r))
        y=top+h+17
    pd.DataFrame(plotrows).to_csv(plot_output()/'metadata/go/supplement_display_cells.tsv',sep='\t',index=False)
    cb=cbar(f,35,273,plt.get_cmap('YlGnBu'),1.30103,8,'-log10 BY FDR',[2,5,8])
    cb.set_ticklabels(['2','5','8+'])
    text(f,112,270,'GO hits',fontsize=6.4)
    a=ax(f,130,268,60,12);a.set_xlim(0,60);a.set_ylim(0,12);a.axis('off')
    for x,n in [(8,3),(28,15),(48,40)]:
        a.scatter(x,8,s=8+.55*n,facecolor='#89AFBD',ec=g.INK,lw=.25);a.text(x,2,str(n),ha='center',fontsize=6.4)
    finish(f,'Supplementary_Figure_S7_GO_MF_CC.pdf')

def s8():
    f=g.page();r=read('tf/plot_rows.tsv');r=r[r.row_type.eq('gene')].copy()
    r['module_order']=r.hard_module.map({m:i for i,m in enumerate(g.MODS)}).fillna(9)
    r=r.sort_values(['module_order','core','gene'],ascending=[True,False,True]).reset_index(drop=True)
    ids=r.gene.tolist();assert len(ids)==71 and len(set(ids))==71
    ex=read('tf/plot_expression.tsv.gz');ef=read('tf/plot_effects.tsv.gz')
    ex['cell']=ex.genotype+'_'+ex.hour.astype(str)
    e=ex.pivot(index='gene',columns='cell',values='shared_z').loc[ids,[f'{v}_{t}' for v in ['WT','dof'] for t in g.HOURS]]
    cols=['B_0']+[f'{v}_{t}' for v in ['G','I'] for t in ['3','6','12','24','WINDOW_early','WINDOW_late']]
    v=ef.pivot(index='gene',columns='contrast',values='display_lfc').reindex(index=ids,columns=cols)
    available=ef.pivot(index='gene',columns='contrast',values='testable').reindex(index=ids,columns=cols).fillna(False)
    v=v.where(available)
    detected=ef.pivot(index='gene',columns='contrast',values='detected').reindex(index=ids,columns=cols).fillna(False)
    top=35;height=220;rowh=height/len(ids)
    for xx,lab,ha in [(58,'Gene','right'),(72.5,'TF family','center'),(90,'Module','center'),(98,'μ','center')]:text(f,xx,top-3.6,lab,fontsize=6.4,ha=ha)
    for j,z in enumerate(r.itertuples()):
        yy=top+(j+.5)*rowh
        lab=gene_label(z.symbol) if pd.notna(z.symbol) else z.gene
        text(f,58,yy,lab,ha='right',va='center',fontsize=6.2)
        text(f,72.5,yy,z.tf_family if pd.notna(z.tf_family) else '-',ha='center',va='center',fontsize=6.2)
        col=g.MC.get(z.hard_module,'#CCD3D8')
        if not bool(z.core):col=g.pale(col)
        f.add_artist(Rectangle((86/g.W,1-(yy+rowh*.43)/g.H),8/g.W,rowh*.86/g.H,transform=f.transFigure,facecolor=col,edgecolor='none'))
        text(f,90,yy,z.display_module,ha='center',va='center',fontsize=6.1)
    a=ax(f,96,top,4,height);heat(a,r[['max_membership']],plt.get_cmap('Greys'),0,1);a.set_xticks([]);a.set_yticks([])
    a=ax(f,103,top,40,height);heat(a,e,EXP,-2,2);a.set_yticks([]);a.set_xticks(np.arange(10)+.5,g.HOURS*2,fontsize=6.1);a.xaxis.tick_top()
    a.tick_params(axis='x',pad=1);a.axvline(5,color='white',lw=1.0)
    header(f,103,top-7.5,20,'WT',g.WT);header(f,123,top-7.5,20,'Crdof',g.MUT,True)
    positions=[(146,3.3,0,1,'B'),(151,19.8,1,7,'G'),(172,19.8,7,13,'I')]
    for x,w,start,end,lab in positions:
        a=ax(f,x,top,w,height);heat(a,v.iloc[:,start:end],CM,-3,3);a.set_yticks([])
        a.set_xticks(np.arange(end-start)+.5,['0'] if lab=='B' else ['3','6','12','24','E','L'],fontsize=6.1);a.xaxis.tick_top()
        ii,jj=np.where(detected.iloc[:,start:end].to_numpy(bool));a.scatter(jj+.5,ii+.5,s=2.1,c=g.INK,linewidths=0)
        a.tick_params(axis='x',pad=1)
        header(f,x,top-7.5,w,lab,BGI[lab])
    cbar(f,98-8.75,top+height+8,plt.get_cmap('Greys'),0,1,'Membership',[0,1])
    cbar(f,123-8.75,top+height+8,EXP,-2,2,'Row Z',[-2,0,2])
    cbar(f,(146+191.8)/2-8.75,top+height+8,CM,-3,3,'Effect (log2)',[-3,0,3])
    f.add_artist(Rectangle((160/g.W,1-275/g.H),3/g.W,2/g.H,transform=f.transFigure,facecolor='#D6DADD',edgecolor='none'))
    text(f,164,273,'Unavailable',fontsize=6.2)
    out=r.copy();out['display_label']=r.symbol.where(r.symbol.notna(),r.gene).map(gene_label)
    out['row']=np.arange(1,len(r)+1);out.to_csv(plot_output()/'metadata/tf/supplement_row_order.tsv',sep='\t',index=False)
    display=ef[ef.gene.isin(ids)&ef.contrast.isin(cols)].copy()
    display['plot_effect']=display.display_lfc.where(display.testable)
    display.to_csv(plot_output()/'metadata/tf/supplement_display_effects.tsv',sep='\t',index=False)
    finish(f,'Supplementary_Figure_S8_TF_expression_evidence.pdf')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--figure',choices=['all','S5','S6','S7','S8'],default='all');args=p.parse_args()
    g.setup()
    for name,func in [('S5',s5),('S6',s6),('S7',s7),('S8',s8)]:
        if args.figure in ['all',name]:func()
    dest=plot_output()/'metadata/continuation_artwork.json'
    old=json.loads(dest.read_text()) if dest.exists() else []
    removed={'Supplementary_Figure_S6_empirical_Bayes_validation.pdf','Supplementary_Figure_S7_BGI_window_posteriors.pdf'}
    current={d['file']:d for d in old if d['file'] not in removed};current.update({d['file']:d for d in g.AUDIT})
    dest.write_text(json.dumps(list(current.values()),indent=2)+'\n',encoding='utf-8')
    print(json.dumps(g.AUDIT,indent=2))
