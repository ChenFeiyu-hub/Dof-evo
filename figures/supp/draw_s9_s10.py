from plotenv import plot_data, plot_output, plot_font
"""Render S9 and S10 independently from their frozen source tables."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as colors
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

import draw_figures as g


ROOT=plot_data()
HOURS = [0, 3, 6, 12, 24]
S9 = 'Supplementary_Figure_S9_phosphate_prior_heatmap.pdf'
S10 = 'Supplementary_Figure_S10_controls_and_sample_context.pdf'
C30 = '#C18A3D'
BGI = {'B':'#7A6A9B', 'G':'#6D8794', 'I':'#B8864B'}
SOURCE = {'E_ID':('#547D85','o'), 'Illumina_ID':('#8C719E','s')}
MISSING = '#D6DADD'
MUTE = '#526874'
EXP = colors.LinearSegmentedColormap.from_list('expression', ['#4085AA','#FCFCF7','#C89843'])
EFFECT = colors.LinearSegmentedColormap.from_list('effect', ['#BE7097','#FAFAF8','#4B9D98'])
DENSITY = colors.LinearSegmentedColormap.from_list('density', ['#DFE9EB','#A9CED0','#4D9199','#173C51'])
for cmap in (EXP,EFFECT):
    cmap.set_bad(MISSING)


def read(rel):
    return pd.read_csv(ROOT/'data'/rel, sep='\t', low_memory=False)


def line(f, x1,y1,x2,y2, color, lw=.55):
    f.add_artist(Line2D([x1/g.W, x2/g.W], [1-y1/g.H,1-y2/g.H], transform=f.transFigure,
                        color=color, lw=lw, solid_capstyle='butt'))


def mark(f,x,y,symbol,face,edge,size):
    f.add_artist(Line2D([x/g.W],[1-y/g.H],transform=f.transFigure,lw=0,marker=symbol,
                        markersize=size,markerfacecolor=face,markeredgecolor=edge,markeredgewidth=.6))


def bar(f, x, y, width, cmap, norm, ticks):
    ax = g.axmm(f,x,y,width,1.6)
    cb = f.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap),cax=ax,
                    orientation='horizontal',ticks=ticks)
    cb.solids.set_rasterized(False)
    cb.solids.set_edgecolor('face')
    cb.outline.set_linewidth(.35)
    cb.ax.tick_params(labelsize=6.4,pad=1,length=1.6)
    cb.ax.minorticks_off()
    if isinstance(norm,colors.LogNorm):
        cb.set_ticks(ticks,labels=[str(x) for x in ticks])


def block(f, x, y, width, height, matrix, cmap, limits):
    ax = g.axmm(f,x,y,width,height)
    nz,nx = matrix.shape
    ax.pcolormesh(np.arange(nx+1),np.arange(nz+1),np.ma.masked_invalid(matrix),
                  cmap=cmap,vmin=limits[0],vmax=limits[1],linewidth=.22,edgecolors='white')
    ax.set(xlim=(0,nx),ylim=(nz,0)); ax.axis('off')
    return ax


def header(f, text, left, right, colour):
    g.text(f,(left+right)/2,28.2,text,ha='center',color=colour,
           fontsize=8.4,fontstyle='italic' if text=='Crdof' else 'normal',fontweight='bold')
    line(f,left+.65,32.5,right-.65,32.5,colour,.9)


def heatmap():
    tab = read('phosphate_all/genes.tsv')
    expr = read('phosphate_all/expression.tsv.gz')
    effect = read('phosphate_all/effects.tsv.gz')
    expr['col'] = expr.genotype+'_'+expr.hour.astype(str)
    effect['col'] = effect.kind+'_'+effect.time.astype(str)
    order_x = [f'{g}_{h}' for g in ['WT','dof'] for h in HOURS]
    order_e = ['B_0'] + [f'{k}_{t}' if t.isdigit() else f'{k}_WINDOW_{t}'
                         for k in ('G','I') for t in ('3','6','12','24','early','late')]
    xx = expr.pivot(index='gene',columns='col',values='shared_z')[order_x]
    ee = effect.pivot(index='gene',columns='col',values='plot_effect')[order_e]
    ss = effect.pivot(index='gene',columns='col',values='detected')[order_e]

    f = g.page()
    g.text(f,17.5,16.2,'S9',fontsize=11,fontweight='bold')
    g.text(f,27,16.2,'Phosphate-prior genes across the DOF time course',fontsize=10.8,fontweight='bold')
    ex0, ex1, ef0, ef1 = 99,140.6,143,192.5
    modx, modw = 78.5,10.8
    for label,x,align in [('Locus ID',17.5,'left'),('Gene name',63,'right'),('Fig. 1F',70.3,'center'),
                          ('Module',modx+modw/2,'center'),('μ',93.8,'center')]:
        g.text(f,x,33.8,label,ha=align,fontsize=7,fontweight='bold')
    for text,left,right,col in [('WT',ex0,(ex0+ex1)/2,g.WT),('Crdof',(ex0+ex1)/2,ex1,g.MUT),
                               ('B',ef0,ef0+(ef1-ef0)/13,BGI['B']),
                               ('G',ef0+(ef1-ef0)/13,ef0+7*(ef1-ef0)/13,BGI['G']),
                               ('I',ef0+7*(ef1-ef0)/13,ef1,BGI['I'])]:
        header(f,text,left,right,col)
    for j,h in enumerate(HOURS*2):
        g.text(f,ex0+(j+.5)*(ex1-ex0)/10,33.8,str(h),ha='center',fontsize=6.6)
    for j,s in enumerate(['0','3','6','12','24','E','L','3','6','12','24','E','L']):
        g.text(f,ef0+(j+.5)*(ef1-ef0)/13,33.8,s,ha='center',fontsize=6.6)
    y = 39.3
    rowh = 4.23
    group_h = 5.25
    for family, group in tab.groupby('family',sort=False):
        g.text(f,17.5,y+.35,family,fontsize=7.0,fontweight='bold',color=MUTE)
        line(f,99,y+1.9,ef1,y+1.9,'#D9E1E2',.48)
        y+= group_h
        n=len(group); ids=group.gene.tolist()
        ax=block(f,ex0,y,ex1-ex0,n*rowh,xx.loc[ids].to_numpy(),EXP,(-2,2))
        ax.axvline(5,color='white',lw=1.1)
        ax=block(f,ef0,y,ef1-ef0,n*rowh,ee.loc[ids].to_numpy(),EFFECT,(-3,3))
        for col in [1,7]:
            ax.axvline(col,color='white',lw=1.1)
        rr,cc=np.where(ss.loc[ids].to_numpy(dtype=bool))
        ax.scatter(cc+.5,rr+.5,s=4.6,c=g.INK,edgecolors='none')
        for i,r in enumerate(group.itertuples()):
            yc=y+(i+.5)*rowh
            g.text(f,17.5,yc,r.gene,va='center',fontsize=7.3)
            g.text(f,63,yc,r.Cr_symbol,va='center',ha='right',fontsize=7.4)
            if r.in_Figure1F:
                mark(f,70.3,yc,'D',g.INK,g.INK,2.9)
            if r.row_status in ('core','noncore','MO'):
                col = g.MC.get(r.hard_module,'#BCC5CC')
                if r.row_status=='noncore':
                    col = g.pale(col)
                f.add_artist(Rectangle((modx/g.W,1-(yc+rowh*.43)/g.H),modw/g.W,.86*rowh/g.H,
                                       transform=f.transFigure,facecolor=col,edgecolor='none'))
                rgb=np.array(colors.to_rgb(col))
                lum=np.dot(np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4),[.2126,.7152,.0722])
                fg='#102431' if lum>.16 else 'white'
                g.text(f,modx+modw/2,yc,r.module_on_page,fontsize=6.5,ha='center',va='center',color=fg)
            else:
                g.text(f,modx+modw/2,yc,'–',fontsize=7.3,ha='center',va='center',color='#7B8C93')
            if np.isfinite(r.max_membership):
                g.text(f,93.8,yc,f'{r.max_membership:.2f}',ha='center',va='center',fontsize=6.5)
        y+=n*rowh
    for left,right,cmap,limits,ticks,label in [(ex0,ex1,EXP,(-2,2),[-2,0,2],'Row Z'),
                                               (ef0,ef1,EFFECT,(-3,3),[-3,0,3],'log2 effect')]:
        mid=(left+right)/2
        g.text(f,mid,y+2.4,label,ha='center',fontsize=7)
        bar(f,mid-9.5,y+6.1,19,cmap,colors.Normalize(*limits),ticks)
    mark(f,18.5,265.6,'D',g.INK,g.INK,3.1)
    g.text(f,21,265.6,'Shown in Figure 1F',va='center',fontsize=7.0)
    mark(f,64.5,265.6,'o',g.INK,g.INK,2.3)
    g.text(f,67.1,265.6,'Contrast-family q < 0.05',va='center',fontsize=7.0)
    mark(f,115,265.6,'s',MISSING,'#BFC7CA',5.1)
    g.text(f,118.2,265.6,'Unavailable expression or effect',va='center',fontsize=7.0)
    g.text(f,17.5,271.1,'N: noncore (μ < 0.4)     MO: direct DEG outside WT clustering     –: outside direct DEG selection',fontsize=7)
    g.text(f,17.5,276.0,'Time in hours. E and L denote the 3 / 6 h and 12 / 24 h windows.',fontsize=7)
    g.finish(f,S9)


def panel_heading(f, letter, y, title):
    g.letter(f,17.5,y,letter)
    g.text(f,25.3,y+.35,title,fontsize=9.1,fontweight='bold')


def wildtype_pca(f):
    coords=read('control_context/PCA_coordinates.tsv')
    var=read('control_context/PCA_variance.tsv').set_index('component').variance_fraction
    panel_heading(f,'A',16.4,'Wild-type trajectories on shared PCA axes')
    offsets={'E1_WT':[(7,-8),(-12,5),(-12,5),(5,5),(9,-5)],
             'E2_C30':[(13,-8),(-13,-4),(-12,5),(-15,5),(7,-6)]}
    for i,(proj,title,col) in enumerate([('E1_WT','WT  ·  DOF project',g.WT),
                                        ('E2_C30','C30  ·  PSR1 project',C30)]):
        x=33+i*89
        g.text(f,x+31,24.3,title,fontsize=8.5,color=col,fontweight='bold',ha='center')
        a=g.axmm(f,x,31,62,60)
        s=coords[coords.project.eq(proj)]
        centres=s.groupby('hour')[['PC1','PC2']].mean().loc[HOURS]
        a.axhline(0,color='#E0E6E8',lw=.5)
        a.axvline(0,color='#E0E6E8',lw=.5)
        a.scatter(s.PC1,s.PC2,s=13,facecolors='none',edgecolors=col,alpha=.78,lw=.65,zorder=3)
        a.plot(centres.PC1,centres.PC2,lw=1.15,color=col,marker='D',ms=3.5,
               markeredgecolor='white',markeredgewidth=.35,zorder=4)
        for (h,r),(dx,dy) in zip(centres.iterrows(),offsets[proj]):
            a.annotate(str(h),(r.PC1,r.PC2),xytext=(dx,dy),textcoords='offset points',
                       va='center',ha='left',fontsize=7.2,color=col,fontweight='bold',
                       bbox=dict(boxstyle='round,pad=0.08',facecolor='white',edgecolor='none',alpha=.88))
        a.set(xlim=(-118,116),ylim=(-109,123),xticks=[-100,-50,0,50,100],
              yticks=[-100,-50,0,50,100],xlabel=f'PC1 ({100*var.PC1:.1f}%)')
        if i==0:
            a.set_ylabel(f'PC2 ({100*var.PC2:.1f}%)')
        g.clean(a)
    mark(f,57,103.3,'o','white',MUTE,4)
    g.text(f,60,103.3,'Individual culture',va='center',fontsize=7.2)
    line(f,96,103.3,103,103.3,MUTE,.8)
    mark(f,99.5,103.3,'D',MUTE,MUTE,3.6)
    g.text(f,106,103.3,'Time-point mean (hours)',va='center',fontsize=7.2)


def control_windows(f):
    panel_heading(f,'B',112.0,'Control time effects relative to each project’s own 0 h')
    std=read('control_context/WT_C30_window_summary.tsv').set_index('window')
    v=read('control_context/WT_C30_window_effects.tsv.gz')
    bins=[]
    for i,(w,title) in enumerate([('early','Early  ·  3 and 6 h'),('late','Late  ·  12 and 24 h')]):
        sm=std.loc[w]
        data=v[v.time.eq(w)]
        x,y=data.log2FoldChange_WT,data.log2FoldChange_C30
        keep=x.abs().le(6)&y.abs().le(6)
        assert (~keep).sum()==sm.outside_plot
        left=36+89*i
        g.text(f,left+26.5,120.2,title,fontsize=8.5,fontweight='bold',ha='center')
        a=g.axmm(f,left,126.6,53,53)
        mesh=a.hexbin(x[keep],y[keep],gridsize=38,extent=(-6,6,-6,6),mincnt=1,
                      linewidths=.12,edgecolors='face',cmap=DENSITY)
        bins.append(mesh)
        a.plot([-6,6],[-6,6],ls=(0,(3.3,2.8)),lw=.65,color='#6D8188',zorder=3)
        a.axvline(0,color='#9EAEB2',lw=.34,zorder=2)
        a.axhline(0,color='#9EAEB2',lw=.34,zorder=2)
        a.set(xlim=(-6,6),ylim=(-6,6),xticks=[-6,-3,0,3,6],yticks=[-6,-3,0,3,6],
              xlabel='WT time effect (log2)')
        if i==0:
            a.set_ylabel('C30 time effect (log2)')
        a.text(.035,.96,f'n = {sm.n_common:,.0f}\nρ = {sm.rho:.3f}',transform=a.transAxes,
               va='top',fontsize=7.1,bbox=dict(facecolor='white',edgecolor='none',pad=1))
        g.clean(a)
        g.text(f,left+26.5,190.6,f'Median |effect|     WT {sm.WT_median_abs:.2f}    C30 {sm.C30_median_abs:.2f}',
               ha='center',fontsize=7.1)
    maxcount=max(int(b.get_array().max()) for b in bins)
    norm=colors.LogNorm(vmin=1,vmax=maxcount)
    for b in bins:
        b.set_norm(norm)
    g.text(f,86,198.5,'Genes per hexagon',ha='right',va='center',fontsize=6.9)
    bar(f,89.5,197.8,30,DENSITY,norm,[v for v in (1,10,100,1000) if v<=maxcount])


def source_context(f):
    panel_heading(f,'C',208.0,'Sequencing headers and within-condition reproducibility in the PSR1 project')
    samples=read('control_context/library_QC.tsv')
    cor=read('control_context/within_cell_correlations.tsv')
    top=223.3;rh=4.25
    g.text(f,17.5,216.8,'Genotype',fontsize=7.1,fontweight='bold')
    g.text(f,45,216.8,'Time (h)',ha='center',fontsize=7.1,fontweight='bold')
    for j in range(3):
        g.text(f,61+9*j,216.8,f'R{j+1}',ha='center',fontsize=7.1,fontweight='bold')
    g.text(f,143.2,216.8,'Within-condition Pearson r',ha='center',fontsize=7.2,fontweight='bold')
    a=g.axmm(f,104,top,81,rh*10)
    a.set(xlim=(.795,1.005),ylim=(10,0),xticks=[.80,.85,.90,.95,1.0],yticks=[])
    a.spines['left'].set_visible(False)
    a.tick_params(axis='x',labelsize=6.7,pad=1)
    a.grid(axis='x',color='#DCE3E5',lw=.46)
    for proj_i,gt in enumerate(['C30','psr1']):
        g.text(f,17.5,top+rh*(5*proj_i+2.5),'C30' if gt=='C30' else 'Crpsr1',
               va='center',fontsize=8.1,color=C30 if gt=='C30' else '#B48C42',
               fontweight='bold',fontstyle='normal' if gt=='C30' else 'italic')
        for t_idx,h in enumerate(HOURS):
            idx=proj_i*5+t_idx; yc=top+(idx+.5)*rh
            g.text(f,45,yc,str(h),ha='center',va='center',fontsize=7)
            libs=samples[(samples.genotype==gt)&(samples.hour==h)].sort_values('replicate')
            for s in libs.itertuples():
                color,shape=SOURCE[s.header_source]
                mark(f,61+9*(s.replicate-1),yc,shape,color,color,4.4)
            z=cor[(cor.genotype==gt)&(cor.hour==h)].sort_values(['sample1','sample2'])
            a.plot([z.r_all.min(),z.r_all.max()],[idx+.5]*2,lw=.55,color='#BBC8CA',zorder=2)
            same=z.loc[z.pair_source.eq('same source'),'r_all'].to_numpy()
            cross=z.loc[z.pair_source.eq('different sources'),'r_all'].to_numpy()
            a.scatter(same,[idx+.5],s=14,marker='D',color='#304D61',edgecolors='white',lw=.35,zorder=4)
            a.scatter(cross,[idx+.36,idx+.64],s=13,facecolors='white',edgecolors='#557D87',lw=.8,zorder=3)
    line(f,17.5,top+5*rh,86.5,top+5*rh,'#C4D0D2',.52)
    a.axhline(5,color='#C4D0D2',lw=.52)
    for x,tag,label in [(19,'E_ID','E_ID'),(45,'Illumina_ID','Illumina_ID')]:
        col,shape=SOURCE[tag];mark(f,x,276.4,shape,col,col,4.3)
        g.text(f,x+3,276.4,label,va='center',fontsize=7)
    mark(f,105,276.4,'D','#304D61','#304D61',3.8)
    g.text(f,108,276.4,'Same header class',va='center',fontsize=7)
    mark(f,146,276.4,'o','white','#557D87',3.9)
    g.text(f,149,276.4,'Different classes',va='center',fontsize=7)


def controls():
    f=g.page()
    wildtype_pca(f);control_windows(f);source_context(f)
    g.finish(f,S10)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--figure',choices=['S9','S10','all'],default='all')
    args=ap.parse_args();g.setup()
    if args.figure in ('all','S9'):
        heatmap()
    if args.figure in ('all','S10'):
        controls()
    dest=plot_output()/'metadata/S9_S10_artwork.json'
    previous=json.loads(dest.read_text()) if dest.exists() else []
    records={a['file']:a for a in previous+g.AUDIT}
    dest.write_text(json.dumps(list(records.values()),indent=2)+'\n',encoding='utf-8')
    print('\n'.join(a['file'] for a in g.AUDIT))
