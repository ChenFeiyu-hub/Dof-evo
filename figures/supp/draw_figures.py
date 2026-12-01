from plotenv import plot_data, plot_output, plot_font
"""Four independent A4 supplementary figures from frozen, audited data."""
from pathlib import Path
import argparse
import os
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.text import Text
from matplotlib.ticker import NullFormatter, ScalarFormatter

ROOT=plot_data()
W,H = 210,297
INK='#243746'; WT='#286B9A'; MUT='#A33E70'
C6='#89969E'; C9='#286B9A'
MODS=[f'WT_M{i:02d}' for i in range(1,10)]
HOURS=[0,3,6,12,24]
MC=dict(zip(MODS,['#617CA2','#6F9B83','#BF9251','#9981AF','#559BA6','#A5795C','#727F9E','#AE5579','#468F89']))
FATE={'Conserved':'#27877F','Shape_Diverged':'#B64876','Phase_Shifted':'#8D72AE'}
FATE_LABEL={'Conserved':'Conserved','Shape_Diverged':'Shape divergence','Phase_Shifted':'Phase shift'}
AUDIT=[]


def setup():
    plot_font()
    plt.rcParams.update({'font.family':plot_font(),'font.size':7.5,'axes.labelsize':7.5,
        'axes.titlesize':8,'xtick.labelsize':6.8,'ytick.labelsize':6.8,'legend.fontsize':6.8,
        'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,
        'axes.linewidth':.5,'xtick.major.width':.5,'ytick.major.width':.5,
        'xtick.major.size':2,'ytick.major.size':2,'axes.unicode_minus':False,
        'text.color':INK,'axes.labelcolor':INK,'xtick.color':INK,'ytick.color':INK,
        'savefig.facecolor':'white'})


def read(n):return pd.read_csv(ROOT/'data'/n,sep='\t')
def page():return plt.figure(figsize=(W/25.4,H/25.4))
def axmm(f,x,y,w,h):return f.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def text(f,x,y,s,**kw):
    kw.setdefault('va','top');kw.setdefault('fontsize',7.5)
    return f.text(x/W,1-y/H,str(s),**kw)
def letter(f,x,y,s):return text(f,x,y,s,fontsize=10.5,fontweight='bold')
def clean(a):a.tick_params(pad=2)
def pale(c):return tuple(.32*v+.68 for v in matplotlib.colors.to_rgb(c))


def finish(f,name):
    f.canvas.draw()
    ts=[t for t in f.findobj(Text) if t.get_visible() and t.get_text().strip()]
    minimum=min(t.get_fontsize() for t in ts)
    assert minimum>=6
    dest=plot_output()/'output/pdf'/name;dest.parent.mkdir(parents=True,exist_ok=True)
    f.savefig(dest,metadata={'Title':name[:-4],'Author':'CrDOF transcriptome analysis',
        'Creator':'Matplotlib; frozen C9 and membership 0.4 results'})
    plt.close(f)
    AUDIT.append({'file':name,'page_mm':[W,H],'min_artist_font_pt':minimum,'vector':True})


def scan_axis(a,d,column,ylabel,log=False):
    a.plot(d.c,d[column],color='#657984',lw=.7,marker='o',ms=2.2)
    for k,color in [(6,C6),(9,C9)]:
        v=d.set_index('c').loc[k,column]
        a.scatter([k],[v],s=22,c=color,edgecolor='white',lw=.4,zorder=3)
    a.set_xlim(1.5,24.5);a.set_xticks([2,6,9,12,18,24]);a.set_xlabel('C',labelpad=2)
    a.set_ylabel(ylabel,labelpad=3)
    if log:a.set_yscale('log')
    clean(a)


def s1():
    f=page();d=read('C_selection_diagnostics.tsv')
    # Two rows: curve diagnostics above, assignment/stability below.
    letter(f,16,20,'A');a=axmm(f,33,32,68,76)
    a.errorbar(d.c,d.PS_mean,yerr=d.PS_sd,color='#657984',lw=.8,marker='o',ms=2.4,
               elinewidth=.5,capsize=1.3)
    for k,col,dy in [(6,C6,12),(9,C9,8)]:
        v=d.set_index('c').loc[k,'PS_mean'];a.scatter([k],[v],s=28,c=col,edgecolor='white',lw=.4,zorder=4)
        a.annotate(f'C{k}: {v:.3f}',(k,v),xytext=(4,dy),textcoords='offset points',fontsize=6.8,color=col)
    a.set_xlim(1.5,24.5);a.set_xticks([2,6,9,12,18,24]);a.set_ylim(0,1.05)
    a.set_yticks([0,.25,.5,.75,1]);a.set_ylabel('Gene-split prediction strength',labelpad=3)
    a.set_xlabel('Number of clusters (C)',labelpad=2);clean(a)
    letter(f,112,20,'B');c=axmm(f,129,32,62,76)
    scan_axis(c,d,'kwon_centers','Kwon index')
    c.set_yticks([1000,2000,3000]);c.set_ylim(500,3600)
    c.set_xlabel('Number of clusters (C)',labelpad=2)
    # Overlap uses ALL unique maximum-membership assignments on the same input.
    letter(f,16,135,'C');q=read('C6_C9_overlap_counts.tsv')
    mat=q.pivot(index='C6_module',columns='C9_module',values='n').reindex(
        index=[f'C06_M{i:02}' for i in range(1,7)],columns=MODS).fillna(0)
    pct=100*mat.div(mat.sum(axis=1),axis=0)
    # Transpose the original table for a compact portrait grid: columns are C6.
    h=axmm(f,33,161,68,102)
    cm=plt.get_cmap('Blues');mesh=h.pcolormesh(np.arange(7),np.arange(10),pct.to_numpy().T,
        cmap=cm,vmin=0,vmax=100,edgecolors='white',linewidth=.6,rasterized=False)
    h.set_ylim(9,0);h.set_xlim(0,6);h.set_xticks(np.arange(6)+.5,[f'M{i:02}' for i in range(1,7)])
    h.set_yticks(np.arange(9)+.5,[m[3:] for m in MODS])
    h.set_xlabel('C6 module',labelpad=3);h.set_ylabel('C9 module',labelpad=4)
    h.spines[:].set_visible(False);h.tick_params(length=0,pad=3)
    for i in range(6):
        for j in range(9):
            n=int(mat.iloc[i,j])
            if n: h.text(i+.5,j+.5,str(n),ha='center',va='center',fontsize=6.8,
                        color='white' if pct.iloc[i,j]>55 else INK)
    text(f,33,150,'Gene counts',fontsize=7)
    ca=axmm(f,76,150,25,2)
    cb=f.colorbar(mesh,cax=ca,orientation='horizontal');cb.set_ticks([0,50,100])
    cb.ax.tick_params(labelsize=6.2,length=1.2,pad=1);cb.outline.set_linewidth(.4)
    cb.solids.set_rasterized(False);cb.solids.set_edgecolor('face')
    text(f,76,143,'Within C6 (%)',fontsize=6.5)
    # Conditional culture deletion; no core-threshold dependence in hard Jaccard.
    letter(f,112,135,'D');s=read('WT_conditional_module_stability.tsv');e=axmm(f,129,161,62,102)
    positions=[];values=[];colors=[];labels=[]
    for k,off,col in [(6,0,C6),(9,7,C9)]:
        ids=sorted(s.loc[s.c.eq(k),'module'].unique())
        for j,m in enumerate(ids):
            positions.append(off+j);values.append(s.loc[s.c.eq(k)&s.module.eq(m),'hard_jaccard'].to_numpy())
            colors.append(col);labels.append(f'C{k}-M{j+1:02}')
    bp=e.boxplot(values,positions=positions,widths=.58,showfliers=True,patch_artist=True,
        vert=False,
        boxprops={'linewidth':.5},medianprops={'color':INK,'linewidth':.75},
        whiskerprops={'linewidth':.5},capprops={'linewidth':.5},
        flierprops={'marker':'.','markersize':1.8,'markeredgewidth':0,'markerfacecolor':'#7B8993','alpha':.55})
    for p,col in zip(bp['boxes'],colors):p.set_facecolor(pale(col));p.set_edgecolor(col)
    e.set_ylim(15.8,-.8);e.set_xlim(0,1.03);e.set_xticks([0,.25,.5,.75,1]);e.set_yticks(positions,labels)
    e.tick_params(axis='y',labelsize=6.4)
    for tick,col in zip(e.get_yticklabels(),colors):tick.set_color(col)
    e.axhline(6,color='#D5DEE3',lw=.5)
    e.xaxis.grid(True,color='#E4E9EC',lw=.4);e.set_axisbelow(True)
    text(f,129,150,'100 WT culture-deletion refits',fontsize=6.6)
    e.set_xlabel('Argmax Jaccard',labelpad=3);clean(e)
    finish(f,'Supplementary_Figure_S1_C9_resolution.pdf')


def s2():
    f=page();x=read('WT_standardized.tsv.gz').set_index('gene')
    u=read('C9_assignments.tsv.gz').set_index('gene');c=read('C9_centers.tsv')
    cmap=plt.get_cmap('viridis');norm=Normalize(0,1)
    for i,m in enumerate(MODS):
        col,row=i%3,i//3;xx=29+col*58;yy=33+row*77
        letter(f,xx-12,yy-13,chr(65+i));a=axmm(f,xx,yy,46,51)
        part=u[u.hard_module.eq(m)].sort_values('max_membership')
        arr=x.loc[part.index,[str(h) for h in HOURS]].to_numpy()
        segments=[np.column_stack([HOURS,z]) for z in arr]
        lc=LineCollection(segments,array=part.max_membership.to_numpy(),cmap=cmap,norm=norm,
                          linewidths=.30,alpha=.45,rasterized=False)
        a.add_collection(lc)
        cc=c[c.module.eq(m)].sort_values('hour')
        a.plot(cc.hour,cc.center,color=INK,lw=1.05,zorder=4)
        a.axhline(0,color='#DDE3E7',lw=.45,zorder=0)
        a.set_xlim(-.5,24.5);a.set_ylim(-2.05,2.05)
        a.set_xticks(HOURS);a.set_yticks([-2,-1,0,1,2])
        a.set_xlabel('Time (h)',labelpad=2)
        if col==0:a.set_ylabel('WT row Z',labelpad=3)
        text(f,xx,yy-13,m[3:],fontsize=8,fontweight='bold',color=MC[m])
        text(f,xx,yy-7,f'{int(part.core.sum())} core / {len(part)} assigned',fontsize=6.8)
        clean(a)
    ca=axmm(f,77,268,62,2.5)
    cb=f.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),cax=ca,orientation='horizontal')
    cb.set_ticks([0,.4,.7,1]);cb.ax.tick_params(labelsize=6.8,length=1.5,pad=1.5)
    cb.outline.set_linewidth(.4);cb.solids.set_rasterized(False);cb.solids.set_edgecolor('face')
    text(f,108,261,'Maximum membership (μ)',ha='center',fontsize=7)
    f.legend(handles=[Line2D([],[],color=INK,lw=1.05,label='Mfuzz center')],
             loc='center',bbox_to_anchor=(.53,1-279/H),frameon=False,fontsize=7)
    finish(f,'Supplementary_Figure_S2_WT_Mfuzz_profiles.pdf')


def s3():
    from plot_fate import s3 as render
    AUDIT.append(render())


def s4():
    from plot_fate import s4 as render
    AUDIT.append(render())


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--figure',choices=['all','S1','S2','S3','S4'],default='all')
    args=ap.parse_args();setup()
    for name,fun in [('S1',s1),('S2',s2),('S3',s3),('S4',s4)]:
        if args.figure in ['all',name]:fun()
    specs=plot_output()/'metadata/artwork_specifications.json'
    prev=json.loads(specs.read_text(encoding='utf-8')) if specs.exists() else []
    updated={v['file']:v for v in prev}
    updated.update({v['file']:v for v in AUDIT})
    specs.write_text(json.dumps(list(updated.values()),indent=2)+'\n',encoding='utf-8')
    print(json.dumps(AUDIT,indent=2))
