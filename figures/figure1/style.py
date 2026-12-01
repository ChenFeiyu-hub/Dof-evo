from plotenv import plot_data, plot_output, plot_font
"""Publication geometry in millimetres; no post-export shrinking of PDF pages."""
from pathlib import Path
import os, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, Normalize
from matplotlib.patches import Rectangle, Ellipse, Patch
from matplotlib.lines import Line2D
from matplotlib.backends.backend_pdf import PdfPages
from gene_labels import gene_label, format_figure_mutants

ROOT=plot_data()
PACKAGE_ROOT=plot_output()
FACE = plot_font()
plt.rcParams.update({'font.family':plot_font(),'font.size':7,'axes.labelsize':7,'axes.titlesize':8,
 'xtick.labelsize':6.5,'ytick.labelsize':6.5,'legend.fontsize':6.5,'pdf.fonttype':42,
 'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.5,
 'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2,'ytick.major.size':2,
 'axes.unicode_minus':False,'savefig.facecolor':'white','text.color':'#243746',
 'axes.labelcolor':'#243746','xtick.color':'#243746','ytick.color':'#243746'})
plt.rcParams.update({'mathtext.fontset':'custom','mathtext.rm':plot_font(),
                    'mathtext.it':plot_font()+':italic','mathtext.bf':plot_font()+':bold',
                    'mathtext.fallback':None,'mathtext.default':'regular'})
W,H=210,297
HOURS=[0,3,6,12,24]
MODS=[f'WT_M{i:02}' for i in range(1,10)]
MC=dict(zip(MODS,['#617CA2','#6F9B83','#BF9251','#9981AF','#559BA6','#A5795C','#727F9E','#AE5579','#468F89']))
WT='#286B9A'; MUT='#A33E70'; INK='#243746'; POS='#258B87'; NEG='#AD447C'; GREY='#CCD2D8'
# Temporal-fate colours above remain distinct from signed B/G/I effect colours.
EFFECT_NEG='#BE7097'; EFFECT_POS='#4B9D98'; EFFECT_ZERO='#FAFAF8'
# Confirmed category accents: contrast identity only, never effect direction.
BGI={'B':'#7A6A9B','G':'#6D8794','I':'#B8864B'}
HEADER_INSET_MM=.8
COLORBAR_W=17.5
FATE={'Conserved':'#27877F','Shape_Diverged':'#B64876','Phase_Shifted':'#8D72AE','Amp_Altered':'#C3964F','Unassigned':GREY,'Not_evaluable':'#EEEEEE'}
def pale(color, strength=.32):
    return tuple(strength*v+1-strength for v in matplotlib.colors.to_rgb(color))

def fate_display():
    """Centroid-inherited category and local membership remain separate."""
    return read('fate_label_audit/module_audit_summary.tsv').assign(
        module=lambda d:'WT_'+d.module).set_index('module').loc[MODS]
DIVERGE=LinearSegmentedColormap.from_list('effect',[EFFECT_NEG,EFFECT_ZERO,EFFECT_POS]); DIVERGE.set_bad('#D6DADD')
EXP=LinearSegmentedColormap.from_list('expression',['#4085AA','#FCFCF7','#C89843']); EXP.set_bad('#D6DADD')
FILES=[]; TEXT_AUDIT=[]
def read(path): return pd.read_csv(ROOT/'data'/path,sep='\t')
def page(): return plt.figure(figsize=(W/25.4,H/25.4))
def axmm(fig,x,y,w,h): return fig.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def text(fig,x,y,s,**kw):
    kw.setdefault('fontsize',7); kw.setdefault('va','top')
    return fig.text(x/W,1-y/H,str(s),**kw)
def letter(fig,x,y,s): return text(fig,x,y+.3,s,fontsize=10,fontweight='bold')
def panel_title(fig,x,y,s): return text(fig,x,y,s,fontsize=8,fontweight='bold')
def clean(ax):
    ax.spines[['top','right']].set_visible(False); ax.tick_params(pad=2)
def heat(ax,values,cmap=DIVERGE,vmin=-1,vmax=1):
    a=np.asarray(values,dtype=float)
    cmap=cmap.copy();cmap.set_bad('#D6DADD')
    q=ax.pcolormesh(np.arange(a.shape[1]+1),np.arange(a.shape[0]+1),np.ma.masked_invalid(a),
        cmap=cmap,vmin=vmin,vmax=vmax,edgecolors='white',linewidth=.12,rasterized=False)
    ax.set_xlim(0,a.shape[1]);ax.set_ylim(a.shape[0],0)
    ax.tick_params(length=0);ax.spines[:].set_visible(False)
    return q
def colorbar(fig,x,y,w,h,cmap,limits,ticks,label):
    a=axmm(fig,x,y,w,h)
    c=fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(*limits),cmap=cmap),cax=a,orientation='horizontal')
    c.set_ticks(ticks);c.ax.tick_params(labelsize=6.2,length=1.5,pad=1);c.outline.set_linewidth(.4)
    c.solids.set_rasterized(False);c.set_label(label,fontsize=6.4,labelpad=1)
    return c
def commit(pdf,fig,tag):
    # Validate the actual text artists before PDF serialization.
    format_figure_mutants(fig)
    fig.canvas.draw()
    from matplotlib.text import Text
    sizes=[t.get_fontsize() for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip()]
    assert min(sizes)>=6, (tag,min(sizes))
    TEXT_AUDIT.append({'page':tag,'min_artist_font_pt':min(sizes),'page_mm':[W,H]})
    pdf.savefig(fig);plt.close(fig)
def output(name):
    p=PACKAGE_ROOT/'output/pdf/Figure1.pdf';p.parent.mkdir(parents=True,exist_ok=True);FILES.append(str(p))
    return PdfPages(p,metadata={'Title':name.replace('_',' ').replace('.pdf',''),'Author':'CrDOF transcriptome analysis','Creator':'Reproducible vector scientific figures'})
def pca(fig,rect,pcs=('PC1','PC2'),labels=True):
    x,y,w,h=rect;ax=axmm(fig,x,y,w,h)
    d=read('reference/E1_pca.tsv.gz');v=read('reference/E1_pca_variance.tsv').set_index('component')
    markers=['o','s','^','D','v']
    for genotype,col in [('WT',WT),('dof',MUT)]:
        s=d[d.genotype.eq(genotype)]; xy=s[list(pcs)].to_numpy()
        eig,vec=np.linalg.eigh(np.cov(xy.T));o=np.argsort(eig)[::-1];eig=eig[o];vec=vec[:,o]
        ax.add_patch(Ellipse(xy.mean(axis=0),*(2*np.sqrt(eig*5.991464547)),angle=np.degrees(np.arctan2(vec[1,0],vec[0,0])),facecolor=col,edgecolor=col,alpha=.09,lw=.7))
        ctr=s.groupby('hour')[list(pcs)].mean().sort_index();ax.plot(ctr[pcs[0]],ctr[pcs[1]],color=col,lw=.8)
        for hour,m in zip(HOURS,markers):
            sub=s[s.hour.eq(hour)];a,b=ctr.loc[hour]
            ax.scatter(sub[pcs[0]],sub[pcs[1]],s=10,marker=m,c=col,edgecolor='white',lw=.25,zorder=4)
            ax.scatter([a],[b],s=22,marker=m,facecolor='none',edgecolor=col,lw=.6,zorder=5)
            if labels:
                offsets={'WT':{0:(-12,3),3:(-14,4),6:(2,4),12:(3,3),24:(3,3)},'dof':{0:(-12,-7),3:(2,-8),6:(3,-7),12:(3,-7),24:(3,-7)}}
                ax.annotate(str(hour),(a,b),xytext=offsets[genotype][hour],textcoords='offset points',fontsize=6.2,color=col)
    ax.set_xlabel(f'{pcs[0]} ({100*v.loc[pcs[0],"variance_fraction"]:.1f}%)',labelpad=2)
    ax.set_ylabel(f'{pcs[1]} ({100*v.loc[pcs[1],"variance_fraction"]:.1f}%)',labelpad=2)
    ax.legend(handles=[Line2D([],[],color=c,marker='o',ms=3,lw=.7,label=g) for g,c in [('WT',WT),('dof',MUT)]],
        frameon=False,loc='upper right',borderpad=0,handlelength=1,columnspacing=.7,ncol=2)
    ax.margins(.16);clean(ax);return ax
def fate_curve(fig,rect,module,detail=False,matched=False,subcluster=None):
    x,y,w,h=rect;ax=axmm(fig,x,y,w,h)
    tr=read('fate/centroid_trajectories.tsv');ss=read('fate/subcluster_summary_with_stability.tsv')
    part=ss[ss.module.eq(module)]
    if subcluster:part=part[part.subcluster.eq(subcluster)]
    for k,r in enumerate(part.itertuples()):
        q=tr[(tr.module==module)&(tr.subcluster==r.subcluster)].sort_values('hour')
        color=FATE[r.fate] if detail else (POS if r.fate=='Conserved' else NEG)
        ax.plot(q.hour,q.dof_center,color=color,lw=.75 if detail else .48,marker=['o','s','^','D','v','P','X','+'][k%8],ms=2 if detail else 1.45,ls=['-','--','-.',':','-','--','-.',':'][k%8])
        if matched:ax.plot(q.hour,q.matched_WT_center,color='#939B9F',ls='--',lw=.9)
    ax.plot(q.hour,q.WT_parent,color=WT,lw=1.15 if detail else .85,marker='o',ms=1.8,zorder=5)
    ax.axhline(0,color='#D5DCE0',lw=.4,zorder=0)
    ax.set_xlim(-.5,25);ax.set_ylim(-1.9,1.9);ax.set_xticks(HOURS);ax.set_yticks([-1,0,1]);clean(ax)
    return ax
def expression_panel(fig,rect,group='phosphate',full=False,row_genes=None):
    x,y,w,h=rect
    rows=read(group+'/plot_rows.tsv');rows=rows[rows.row_type.eq('gene')].reset_index(drop=True)
    if row_genes is not None:rows=rows[rows.gene.isin(row_genes)].reset_index(drop=True)
    genes=rows.gene.tolist();ex=read(group+'/plot_expression.tsv.gz');ef=read(group+'/plot_effects.tsv.gz')
    ex['cell']=ex.genotype+'_'+ex.hour.astype(str)
    exmat=ex.pivot(index='gene',columns='cell',values='shared_z').reindex(index=genes,columns=[f'{g}_{t}' for g in ['WT','dof'] for t in HOURS]).to_numpy()
    columns=[('B','0')]+[(k,str(t)) for k in ['G','I'] for t in [3,6,12,24,'early','late']]
    emat=np.full((len(genes),13),np.nan);sig=np.zeros_like(emat,dtype=bool)
    for i,gene in enumerate(genes):
        for j,(kind,t) in enumerate(columns):
            actual_kind=kind+'_WINDOW' if t in ['early','late'] else kind
            r=ef[(ef.gene==gene)&(ef.kind==actual_kind)&(ef.time.astype(str)==t)]
            if len(r) and bool(r.iloc[0].testable):
                emat[i,j]=r.iloc[0].display_lfc;sig[i,j]=bool(r.iloc[0].detected)
    labelw=62 if group=='tf' else (41 if full else 20)
    corew=7 if full else 6.5;uw=3
    exw=(w-labelw-corew-uw-5)*.355;efw=w-labelw-corew-uw-exw-5
    top=y+8;bodyh=h-21;rowh=bodyh/len(genes)
    xa=x+labelw;xc=xa+corew+uw+2;xe=xc+exw+2
    core=axmm(fig,xa,top,corew,bodyh);core.set_xlim(0,1);core.set_ylim(len(genes),0);core.axis('off')
    umax=axmm(fig,xa+corew+.5,top,uw,bodyh);heat(umax,rows.max_membership.to_numpy()[:,None],plt.get_cmap('Greys'),0,1);umax.axis('off')
    for i,r in enumerate(rows.itertuples()):
        mod=r.module_class if isinstance(r.module_class,str) else 'MO'
        code=r.display_module if isinstance(r.display_module,str) else 'MO'
        iscore=bool(r.core) and mod in MC
        base=matplotlib.colors.to_rgb(MC.get(mod,'#BCC5CC'))
        color=base if iscore or mod=='MO' else tuple(.32*v+.68 for v in base)
        core.add_patch(Rectangle((.02,i+.03),.96,.94,facecolor=color,edgecolor='white',lw=.35))
        core.text(.5,i+.5,code,ha='center',va='center',fontsize=6 if not full else 7,color='white' if iscore else INK)
        label=gene_label(r.display_label)
        if full:label+=f' / {r.gene}' if label!=r.gene else ''
        if group=='tf':label+=f' ({r.tf_family})' if isinstance(r.tf_family,str) else ''
        text(fig,xa-1.5,top+(i+.5)*rowh,label,fontsize=6.5 if not full else 7,va='center',ha='right')
    aa=axmm(fig,xc,top,exw,bodyh);heat(aa,exmat,EXP,-2,2);aa.set_yticks([])
    aa.set_xticks(np.arange(10)+.5,[str(t) for g in range(2) for t in HOURS],rotation=90);aa.xaxis.tick_top();aa.tick_params(axis='x',pad=1,labelsize=6.1)
    aa.axvline(5,color='white',lw=1.3)
    bb=axmm(fig,xe,top,efw,bodyh);heat(bb,emat,DIVERGE,-3,3);bb.set_yticks([])
    labs=['0','3','6','12','24','E','L','3','6','12','24','E','L']
    bb.set_xticks(np.arange(13)+.5,labs,rotation=90);bb.xaxis.tick_top();bb.tick_params(axis='x',pad=1,labelsize=6.1)
    yy,xx=np.where(sig);bb.scatter(xx+.5,yy+.5,s=2.5 if not full else 5,color=INK,marker='o')
    # Values outside the fixed colour scale saturate without extra glyphs.
    for v in [1,7]:bb.axvline(v,color='white',lw=1.3)
    for i in range(1,len(rows)):
        if rows.iloc[i]['group']!=rows.iloc[i-1]['group']:
            aa.axhline(i,color=INK,lw=.55);bb.axhline(i,color=INK,lw=.55)
    text(fig,xa+corew/2,top-4.6,'Module',ha='center',fontsize=6.2)
    text(fig,xa+corew+.5+uw/2,top-4.6,'u',ha='center',fontsize=6.2)
    for lab,lo,hi,col in [('WT',xc,xc+exw/2,WT),
                        ('dof',xc+exw/2,xc+exw,MUT),
                        ('B',xe,xe+efw/13,BGI['B']),
                        ('G',xe+efw/13,xe+7*efw/13,BGI['G']),
                        ('I',xe+7*efw/13,xe+efw,BGI['I'])]:
        text(fig,(lo+hi)/2,top-6,lab,ha='center',fontsize=7,color=col,
             fontweight='bold' if lab in BGI else 'normal')
        fig.add_artist(Line2D([(lo+HEADER_INSET_MM)/W,(hi-HEADER_INSET_MM)/W],
            [1-(top-3.2)/H]*2,transform=fig.transFigure,color=col,lw=.65,
            solid_capstyle='butt',gid='F_header_'+lab))
    colorbar(fig,xc+(exw-COLORBAR_W)/2,top+bodyh+3,COLORBAR_W,1.3,EXP,(-2,2),[-2,0,2],'Row Z')
    colorbar(fig,xe+(efw-COLORBAR_W)/2,top+bodyh+3,COLORBAR_W,1.3,DIVERGE,(-3,3),[-3,0,3],'log2 effect')
    return rows
