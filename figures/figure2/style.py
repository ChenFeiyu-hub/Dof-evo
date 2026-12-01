from plotenv import plot_data, plot_output, plot_font
"""Shared native-size A4 vector drawing helpers; all text >= 6 pt Arial."""
from pathlib import Path
import os,json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap,Normalize,to_rgb
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.text import Text
from gene_labels import format_figure_mutants
ROOT=plot_data()
PACKAGE_ROOT=plot_output()
FACE = plot_font()
plt.rcParams.update({'font.family':plot_font(),'font.size':7,'axes.labelsize':7,'axes.titlesize':8,
 'xtick.labelsize':6.5,'ytick.labelsize':6.5,'legend.fontsize':6.5,'pdf.fonttype':42,
 'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.5,
 'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2,'ytick.major.size':2,
 'axes.unicode_minus':False,'savefig.facecolor':'white','text.color':'#243746',
 'axes.labelcolor':'#243746','xtick.color':'#243746','ytick.color':'#243746',
 'mathtext.fontset':'custom','mathtext.rm':plot_font(),'mathtext.it':plot_font()+':italic',
 'mathtext.bf':plot_font()+':bold','mathtext.fallback':None,'mathtext.default':'regular'})
W,H=210,297
MODS=[f'WT_M{i:02}' for i in range(1,10)]
MC=dict(zip(MODS,['#617CA2','#6F9B83','#BF9251','#9981AF','#559BA6','#A5795C','#727F9E','#AE5579','#468F89']))
COL={m[3:]:c for m,c in MC.items()}
WT='#286B9A';MUT='#A33E70';PSR='#B48C42';INK='#243746';POS='#4B9D98';NEG='#BE7097';GREY='#CCD2D8'
BGI={'B':'#7A6A9B','G':'#6D8794','I':'#B8864B'}
COLORBAR_W=17.5
DIVERGE=LinearSegmentedColormap.from_list('effect',[NEG,'#FAFAF8',POS]);DIVERGE.set_bad('#D6DADD')
TEXT_AUDIT=[]
def pale(c,strength=.32):return tuple(strength*v+1-strength for v in to_rgb(c))
def page():return plt.figure(figsize=(W/25.4,H/25.4))
def axmm(f,x,y,w,h):return f.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def text(f,x,y,s,**kw):
    kw.setdefault('fontsize',7);kw.setdefault('va','center')
    return f.text(x/W,1-y/H,str(s),**kw)
def letter(f,x,y,s):return text(f,x,y,s,fontsize=10,fontweight='bold',va='top')
def rect(f,x,y,w,h,**kw):
    r=Rectangle((x/W,1-(y+h)/H),w/W,h/H,transform=f.transFigure,**kw);f.add_artist(r);return r

def span(f,x0,x1,y,color,inset=.8,gid=None):
    line=Line2D([(x0+inset)/W,(x1-inset)/W],[1-y/H]*2,
                transform=f.transFigure,color=color,lw=.65,solid_capstyle='butt',gid=gid)
    f.add_artist(line)
    return line
def clean(a):a.spines[['top','right']].set_visible(False);a.tick_params(pad=2)
def heat(a,v,cmap=DIVERGE,lo=-3,hi=3):
    v=np.asarray(v,dtype=float)
    q=a.pcolormesh(np.arange(v.shape[1]+1),np.arange(v.shape[0]+1),np.ma.masked_invalid(v),
                  cmap=cmap,vmin=lo,vmax=hi,edgecolors='white',linewidth=.15,rasterized=False)
    a.set(xlim=(0,v.shape[1]),ylim=(v.shape[0],0));a.tick_params(length=0);a.spines[:].set_visible(False);return q
def colorbar(f,x,y,w,h,cmap=DIVERGE,limits=(-3,3),ticks=(-3,0,3),label='Effect (log2)'):
    a=axmm(f,x,y,w,h);c=f.colorbar(plt.cm.ScalarMappable(norm=Normalize(*limits),cmap=cmap),cax=a,orientation='horizontal')
    c.set_ticks(ticks);c.ax.tick_params(labelsize=6,length=1.3,pad=1);c.outline.set_linewidth(.4)
    c.solids.set_rasterized(False);c.set_label(label,fontsize=6,labelpad=1);return c
def commit(pdf,f,tag):
    format_figure_mutants(f);f.canvas.draw()
    texts=[t for t in f.findobj(Text) if t.get_visible() and t.get_text().strip()]
    assert min(t.get_fontsize() for t in texts)>=6
    TEXT_AUDIT.append(dict(page=tag,min_artist_font_pt=min(t.get_fontsize() for t in texts)))
    pdf.savefig(f);plt.close(f)
