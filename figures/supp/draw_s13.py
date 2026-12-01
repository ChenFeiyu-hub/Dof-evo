from plotenv import plot_data, plot_output, plot_font
"""Draw one A4 S13, using only its two compact summary tables (review ZIP included)."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from matplotlib import colors
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import draw_figures as g

ROOT=plot_data()
DATA=ROOT/'data/time_modules'
PDF='Supplementary_Figure_S13_timepoint_G_I_and_WT_modules.pdf'
M=[f'M{i:02d}' for i in range(1,10)]
GROUPS=M+['MO'];C_GROUPS=M+['Noncore','MO','Outside']
GEN=['Crdof','Crpsr1'];H=[3,6,12,24]
INK=g.INK;TEXT_DARK='#19323D';GREY='#526772';ZERO_TEXT='#74858C';PALE='#DAE2E3'
NEG='#BE7097';POS='#4B9D98';ZERO='#FAFAF8';NULL='#D5DADC'
P={'Crdof':g.MUT,'Crpsr1':'#B48C42'};K={'G':'#6D8794','I':'#B8864B'}
M_COL={m:g.MC['WT_'+m] for m in M};M_COL.update({'Noncore':'#A1ACB2','MO':'#919FA7','Outside':'#BCC4C6'})
SIGN={'negative':NEG,'positive':POS};MAXRATE=80.
COUNT_LOG=[]

def tx(f,x,y,s,sz=7.4,**kw):
    kw.setdefault('va','center');kw.setdefault('ha','left');return g.text(f,x,y,s,fontsize=sz,**kw)
def cent(f,x,y,s,sz=7.4,**kw):return tx(f,x,y,s,sz,ha='center',**kw)
def segment(f,x1,y1,x2,y2,col,width=.45,layer=2):
    f.add_artist(Line2D([x1/g.W,x2/g.W],[1-y1/g.H,1-y2/g.H],transform=f.transFigure,
                        color=col,lw=width,solid_capstyle='butt',zorder=layer))
def rect(f,x,y,w,h,col,layer=1):
    f.add_artist(Rectangle((x/g.W,1-(y+h)/g.H),w/g.W,h/g.H,transform=f.transFigure,
                           linewidth=0,facecolor=col,edgecolor='none',zorder=layer))
def mix(c,fraction):
    t=float(np.clip(fraction,0,1));return (1-t)*np.array(colors.to_rgb(ZERO))+t*np.array(colors.to_rgb(c))
def panel(f,letter,y,s,kind=None):
    tx(f,16.2,y,letter,10.5,fontweight='bold')
    if kind:
        tx(f,23.0,y,kind+'(t)',9.1,color=K[kind],fontweight='bold')
        tx(f,32.0,y,s,8.9,fontweight='bold')
    else:tx(f,23.0,y,s,8.9,fontweight='bold')
def ab(f,s,kind,y0):
    panel(f,'A' if kind=='G' else 'B',y0,'Genotype difference at each time' if kind=='G' else 'Change in genotype difference since 0 h',kind)
    s=s[s.kind.eq(kind)].set_index(['module','genotype','hour'])
    start=42.0;pw=73.0;proj_gap=5.0;dir_gap=2.0;dw=(pw-dir_gap)/2.;cell=dw/4
    xs={};header=y0+18.2
    for i,gen in enumerate(GEN):
        x=start+i*(pw+proj_gap)
        cent(f,x+pw/2,y0+6.8,gen,8.25,fontstyle='italic',fontweight='bold',color=P[gen])
        segment(f,x+.65,y0+9.45,x+pw-.65,y0+9.45,P[gen],.7)
        for j,(direct,c) in enumerate(SIGN.items()):
            l=x+j*(dw+dir_gap)
            cent(f,l+dw/2,y0+12.85,direct.capitalize(),7.5,fontweight='bold',color=INK)
            segment(f,l+.65,y0+15.0,l+dw-.65,y0+15.0,c,.65)
            for k,h in enumerate(H):
                xx=l+(k+.5)*cell;xs[gen,direct,h]=xx
                cent(f,xx,header,f'{h} h',6.75,color=GREY)
    tx(f,17.7,header,'Module',6.95,fontweight='bold');tx(f,39.3,header,'Fixed N',7.1,ha='right',fontweight='bold')
    for i,m in enumerate(GROUPS):
        yy=y0+23.3+5.13*i+(2.1 if m=='MO' else 0)
        if m=='MO':segment(f,16.4,yy-3.8,193.0,yy-3.8,PALE,.5)
        rect(f,16.4,yy-1.7,.65,3.4,M_COL[m]);tx(f,18.6,yy,m,7.35)
        fixed=s.loc[(m,GEN[0],3),'N_fixed'];tx(f,39.3,yy,f'{int(fixed):,}',7.0,ha='right',color=GREY)
        for gen in GEN:
            for direct,c in SIGN.items():
                for hh in H:
                    row=s.loc[m,gen,hh];n=int(row[direct]);den=int(row.n_common);rate=row[direct+'_pct']
                    assert 0<=n<=den and (den==0 or 0<=rate<=MAXRATE)
                    xx=xs[gen,direct,hh];bg=mix(c,rate/MAXRATE) if den else NULL
                    rect(f,xx-cell/2+.14,yy-2.29,cell-.28,4.58,bg)
                    printed=str(n) if den else 'NA'
                    cent(f,xx,yy,printed,7.45,color=ZERO_TEXT if n==0 else TEXT_DARK)
                    COUNT_LOG.append(dict(panel=kind,group=m,genotype=gen,direction=direct,time=hh,printed=printed,count=n,denominator=den,rate_pct=float(rate),x_mm=xx,y_mm=yy))
def legend(f):
    tx(f,17.7,190.7,'Cell number: detected genes',7.15)
    tx(f,17.7,195.7,'Shade: % of jointly testable genes in that row and contrast',7.1,color=GREY)
    x=133.;w=56.;y=191.8
    tx(f,x,y-2.2,'Negative',6.6,color=GREY);tx(f,x+w,y-2.2,'Positive',6.6,color=GREY,ha='right')
    for k in range(80):
        t=(k+.5)/80;col=mix(NEG if t<.5 else POS,abs(2*t-1))
        rect(f,x+w*k/80,y,w/80+.018,1.8,col)
    for k,label in enumerate(['80','40','0','40','80%']):
        xx=x+k*w/4;segment(f,xx,y+1.85,xx,y+2.5,GREY,.4);cent(f,xx,y+4.5,label,6.6,color=GREY)
def joint_panel(f,d):
    panel(f,'C',205.7,'Module membership of genes detected in both projects')
    tx(f,17.7,213.0,'Contrast',7.1,fontweight='bold');cent(f,42.4,213.0,'Total',7.1,fontweight='bold')
    # Separate the nine core-module columns from the three complementary bins.
    positions=dict(zip(M,[57.4+i*10.1 for i in range(9)]))
    positions.update({'Noncore':155.,'MO':170.3,'Outside':186.2})
    cent(f,(52.7+143)/2,212.7,'WT core modules  (μ ≥ 0.4)',7.35,fontweight='bold')
    cent(f,170.2,212.7,'Other membership classes',7.05,fontweight='bold')
    segment(f,52.7,215.4,143,215.4,PALE,.65);segment(f,148.2,215.4,193.1,215.4,PALE,.65)
    for m,x in positions.items():
        cent(f,x,219.5,m,7.15);segment(f,x-(4.1 if m in M else 5.3),221.8,x+(4.1 if m in M else 5.3),221.8,M_COL[m],.77)
    t=d.set_index(['kind','hour','group'])
    for i,k in enumerate(['G','I']):
        for j,hh in enumerate(H):
            yy=226.0+(i*4+j)*5.40+i*2.0
            if j==0 and i:segment(f,16.6,yy-3.8,193.1,yy-3.8,PALE,.58)
            tx(f,17.8,yy,k,7.45,color=K[k],fontweight='bold');tx(f,22.1,yy,f'{hh} h',7.35)
            denom=int(t.loc[(k,hh,'M01'),'all_joint']);cent(f,42.4,yy,str(denom),7.6,fontweight='bold')
            COUNT_LOG.append(dict(panel='C',group='Total',kind=k,time=hh,printed=str(denom),count=denom,x_mm=42.4,y_mm=yy))
            for group,xx in positions.items():
                rr=t.loc[k,hh,group];n=int(rr.joint_n);assert 0<=n<=denom and denom==rr.all_joint
                if n>0:
                    rect(f,xx-4.25,yy-1.94,8.5,3.88,'#EDF2F2')
                cent(f,xx,yy,str(n),7.35,color=TEXT_DARK if n else ZERO_TEXT)
                COUNT_LOG.append(dict(panel='C',group=group,kind=k,time=hh,printed=str(n),count=n,x_mm=xx,y_mm=yy))
    segment(f,16.6,270.3,193.1,270.3,PALE,.52)
    tx(f,17.7,274.2,'Noncore: WT module members with μ < 0.4. Grey cells mark nonzero counts.',7.0,color=GREY)
    tx(f,17.7,278.7,'MO: DOF-project DEG outside WT clustering. Outside: not in the DOF-project DEG set.',6.9,color=GREY)
def main():
    g.setup();COUNT_LOG.clear();f=g.page()
    tx(f,16.1,18.4,'S13',10.5,fontweight='bold')
    tx(f,27.6,18.4,'Time-resolved mutant effects across WT modules',10.5,fontweight='bold')
    src=pd.read_csv(DATA/'S13_module_timepoint_counts.tsv',sep='\t')
    j=pd.read_csv(DATA/'S13_joint_module_counts.tsv',sep='\t')
    ab(f,src,'G',29.8);ab(f,src,'I',110.7);legend(f);joint_panel(f,j)
    g.finish(f,PDF)
    (plot_output()/'metadata').mkdir(parents=True,exist_ok=True)
    spec=dict(file=PDF,artwork=g.AUDIT[-1],common_AB_color_scale_pct=[0,MAXRATE],number_label='count, not frequency',
              within_cell_percent_denominator='jointly testable for the indicated contrast and row',
              C_display='absolute counts for all bins, including 0; uniform neutral tint for nonzero bins',
              unavailable_display='NA',cells=COUNT_LOG)
    (plot_output()/'metadata/S13_display_manifest.json').write_text(json.dumps(spec,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(PDF)
if __name__=='__main__':main()
