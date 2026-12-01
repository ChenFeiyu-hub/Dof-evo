from plotenv import plot_data, plot_output, plot_font
"""Single-page editable vector PDFs. Uses only data shipped in this release."""
import argparse,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.patches import Rectangle
from matplotlib.text import Text
import draw_figures as g
from draw_s9_s10 import line,mark,bar,BGI,C30,DENSITY
ROOT=plot_data(); IN=ROOT/'inputs/cross_project'; OUT=ROOT/'data/cross_project'
SUM=['B_0','G_WINDOW_early','G_WINDOW_late','I_WINDOW_early','I_WINDOW_late']
def rd(path,**kwargs):return pd.read_csv(path,sep='\t',low_memory=False,**kwargs)
def flag(col):return col.isin([True,'True'])
PS='#B48C42'; P={'dof':g.MUT,'psr1':PS}; INK=g.INK; MUTE='#516672'; LIGHT='#DCE4E6'; MID='#A6B4B9'; BAND='#F3F6F6'
NAME={'S11':'Supplementary_Figure_S11_Crpsr1_detection_and_robustness.pdf','S12':'Supplementary_Figure_S12_cross_project_effect_concordance.pdf'}
SHORT=dict(zip(SUM,['B','GE','GL','IE','IL'])); KEYS=['B_0']+[f'G_{h}' for h in [3,6,12,24]]+SUM[1:3]+[f'I_{h}' for h in [3,6,12,24]]+SUM[3:]
PROJLAB={'dof':'Crdof','psr1':'Crpsr1'}; FITNAMES={'source':'Primary','no_header':'No header term','E_only':'E_ID only'}
def txt(f,x,y,s,sz=7.5,**k):return g.text(f,x,y,s,fontsize=sz,**k)
def center(f,x,y,s,sz=7.5,**kw):return txt(f,x,y,s,sz,ha='center',va='center',**kw)
def box(f,x,y,w,h,c):f.add_artist(Rectangle((x/g.W,1-(y+h)/g.H),w/g.W,h/g.H,transform=f.transFigure,facecolor=c,edgecolor='none',zorder=0))
def page(tag,s):
 f=g.page();txt(f,16,16,tag,10.5,fontweight='bold');txt(f,27,16,s,10.5,fontweight='bold');return f
def section(f,l,x,y,s):g.letter(f,x,y,l);txt(f,x+6.5,y+.45,s,8.6,fontweight='bold')
def guide(a):
 a.set_axisbelow(True);a.grid(axis='x',color=LIGHT,linewidth=.42);a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0,pad=3);a.spines['bottom'].set_color(MID)
def write(f,tag):
 f.canvas.draw();minimum=min(t.get_fontsize() for t in f.findobj(Text) if t.get_visible() and t.get_text().strip());assert minimum>=6
 dst=plot_output()/'output/pdf'/NAME[tag];f.savefig(dst,metadata={'Title':NAME[tag][:-4],'Author':'CrDOF transcriptome analysis','Creator':'Vector figure from frozen project-specific DESeq2 contrasts'});plt.close(f);return {'file':dst.name,'page_mm':[210,297],'min_artist_font_pt':minimum,'vector':True}
def projectkey(f,x,y):
 for dx,key,m in [(0,'dof','o'),(19,'psr1','D')]:
  mark(f,x+dx,y,m,P[key],P[key],3.0);txt(f,x+dx+2,y,PROJLAB[key],6.9,va='center',fontstyle='italic',color=P[key])

def s11():
 f=page('S11','Detection and robustness of the PSR1-project response'); d=rd(OUT/'S11_effect_precision.tsv').set_index(['contrast','entity']);section(f,'A',16,29,'Mutant effects among genes testable in both projects')
 txt(f,17,39,'Contrast',7.25,fontweight='bold');center(f,45,41,'Tested',7.25,fontweight='bold');center(f,74.5,38.7,'Detected genes',7.25,fontweight='bold');projectkey(f,58.4,44.4)
 for x,caption in [(104,'Median |effect| (log2)'),(154,'Median SE (log2)')]:
  center(f,x+18.5,41.2,caption,7.25,fontweight='bold')
  for tick in (0,.2,.4,.6):
   xx=x+37*tick/.7;line(f,xx,49,xx,85,LIGHT,.40);center(f,xx,90.1,f'{tick:g}',6.5,color=MUTE)
  line(f,x,87,x+37,87,MID,.5)
 rows=np.linspace(51.7,82.9,5)
 for c,y in zip(SUM,rows):
  do,ps=(d.loc[c,e] for e in ['dof','psr1']);txt(f,18,y,SHORT[c],8.1,va='center',fontweight='bold',color=BGI[c[0]]);center(f,45,y,f'{do.n_common:,.0f}');center(f,66,y,f'{do.detected:,.0f}');center(f,86.4,y,f'{ps.detected:,.0f}')
  for left,field in [(104,'median_absolute_LFC'),(154,'median_SE')]:
   a=left+37*do[field]/.7;b=left+37*ps[field]/.7;line(f,a,y,b,y,MID,1.1);mark(f,a,y,'o',g.MUT,g.MUT,3.9);mark(f,b,y,'D',PS,PS,3.7)
 section(f,'B',16,102,'Time response within each strain');section(f,'C',108,102,'Late I by clustering scope')
 t=rd(OUT/'S11_within_genotype_time.tsv').set_index(['entity','window']); scopes=rd(OUT/'S11_selection_context.tsv').query('contrast=="I_WINDOW_late"').set_index(['scope','entity']);animals=['WT','crdof','C30','psr1'];C={'WT':g.WT,'crdof':g.MUT,'C30':C30,'psr1':PS}
 for x,label,m,fill in [(38,'Early','s','white'),(54,'Late','s',MUTE)]:mark(f,x,114,m,fill,MUTE,3.6);txt(f,x+2,114,label,7,va='center')
 projectkey(f,144,114)
 a=g.axmm(f,38,120.3,57.5,42);a.set_xlim(0,60);a.set_xticks([0,20,40,60]);a.set_yticks(range(4),['WT','Crdof','C30','Crpsr1']);a.set_ylim(3.58,-.58);guide(a)
 for i,q in enumerate(animals):
  e,l=[t.loc[q,w].pct_detected for w in ['early','late']];a.plot([e,l],[i-.10,i+.10],lw=.83,c=C[q]);a.scatter(e,i-.10,s=18,marker='s',facecolor='white',edgecolor=C[q],lw=.8,zorder=3);a.scatter(l,i+.10,s=17,marker='s',c=C[q],edgecolor='white',lw=.2,zorder=4)
  lab=a.get_yticklabels()[i];lab.set_color(C[q]);lab.set_fontstyle('italic' if q in ['crdof','psr1'] else 'normal')
 a.set_xlabel('Detected vs own 0 h (%)',labelpad=2)
 b=g.axmm(f,138.5,120.3,52,42);b.set_xlim(0,21);b.set_xticks([0,5,10,15,20]);ss=['All common','C9 input','C9 core','Outside C9'];b.set_yticks(range(4),['All common','C9 input','C9 core','Outside C9']);b.set_ylim(3.58,-.58);guide(b)
 for i,k in enumerate(ss):
  dv,pv=[scopes.loc[k,e].detected_pct for e in ['dof','psr1']];b.plot([dv,pv],[i,i],c=MID,lw=.9);b.scatter(dv,i,c=g.MUT,s=18,zorder=3);b.scatter(pv,i,c=PS,marker='D',s=16,zorder=3)
 b.set_xlabel('Detected late I (%)',labelpad=2)
 section(f,'D',16,181.5,'Sensitivity to library-header adjustment and sample inclusion')
 s=rd(OUT/'S11_three_fit_common.tsv').set_index(['contrast','model']);ys=[210.5,239.4];xt=[18.1,73,96,126.5,156.2,182.1]
 for x,lab in zip(xt,['Model','Libraries','Detected','Retained','Rank ρ','SE ratio']):
  if x==xt[0]:txt(f,x,194.5,lab,7.2,fontweight='bold')
  else:center(f,x,196,lab,7.2,fontweight='bold')
 for c,y0 in zip(['G_WINDOW_late','I_WINDOW_late'],ys):
  n=int(s.loc[c,'source'].n);box(f,17.2,y0-10.4,175,5.1,BAND);txt(f,18.1,y0-9.9,f'{SHORT[c]}',7.25,fontweight='bold',color=BGI[c[0]]);txt(f,26,y0-9.9,f'{n:,} genes testable in all three fits',7.05,color=MUTE)
  for i,(k,nlib) in enumerate([('source',30),('no_header',30),('E_only',20)]):
   z=s.loc[c,k];yy=y0+5.95*i;txt(f,18.2,yy,FITNAMES[k],7.4,va='center');center(f,73,yy,nlib);center(f,96,yy,f'{int(z.sensitivity_detected):,}');center(f,126.5,yy,f'{int(z.retained_same_direction):,} / {int(z.primary_detected):,}');center(f,156.2,yy,f'{z.rho:.3f}');center(f,182.1,yy,f'{z.median_SE_ratio:.2f}')
 line(f,17.2,255.8,192,255.8,LIGHT,.6)
 txt(f,18,259.2,'Retained: significant in both fits with the same sign, relative to primary calls.',7.0,color=MUTE)
 txt(f,18,265,'Rank ρ uses all genes testable in the three fits; SE ratio is relative to the primary fit.',7.0,color=MUTE)
 txt(f,18,272.2,'Early: 3 and 6 h. Late: 12 and 24 h. All detections use the original contrast-family q < 0.05.',6.9,color=MUTE)
 return write(f,'S11')

def s12():
 f=page('S12','Concordance of mutant effects across the two projects');met=rd(OUT/'S12_concordance_13.tsv').set_index('contrast');p=rd(IN/'paired_effects.tsv.gz',usecols=['contrast','comparable','log2FoldChange_dof','log2FoldChange_psr1']);p=p[flag(p.comparable)]
 section(f,'A',16,28.5,'Matched mutant effects across all jointly testable genes')
 keys=['B_0','G_WINDOW_late','I_WINDOW_late'];xs=[32.2,89.1,146.0];objs=[];width=44.2
 for i,(left,k) in enumerate(zip(xs,keys)):
  z=met.loc[k];d=p[p.contrast.eq(k)];lim=6;col=BGI[k[0]];center(f,left+width/2,38.4,{'B_0':'B  |  Baseline','G_WINDOW_late':'GL  |  Late genotype effect','I_WINDOW_late':'IL  |  Late interaction'}[k],7.5,color=col,fontweight='bold');center(f,left+width/2,43.6,f'n = {int(z.n_common):,}    ρ = {z.rho_all_common:.3f}',6.9)
  a=g.axmm(f,left,48,width,width);v=d.log2FoldChange_dof.abs().le(lim)&d.log2FoldChange_psr1.abs().le(lim);assert int((~v).sum())==int(z.outside_display_axes)
  h=a.hexbin(d.loc[v,'log2FoldChange_dof'],d.loc[v,'log2FoldChange_psr1'],gridsize=36,mincnt=1,extent=(-6,6,-6,6),edgecolors='face',linewidths=.13,cmap=DENSITY,rasterized=False);objs.append(h);assert int(h.get_array().sum())==int(v.sum());a.set_aspect('equal');a.set_xlim(-6,6);a.set_ylim(-6,6);a.set_xticks([-6,-3,0,3,6]);a.set_yticks([-6,-3,0,3,6]);a.axhline(0,color='#8999A0',lw=.40,zorder=3);a.axvline(0,color='#8999A0',lw=.40,zorder=3);a.plot([-6,6],[-6,6],color='#51656E',lw=.70,ls=(0,(3,2)),zorder=4);a.tick_params(pad=1.6)
  if i==0:a.set_ylabel('Crpsr1 effect (log2)',fontstyle='italic',labelpad=2)
  else:a.tick_params(labelleft=False)
  if i==1:a.set_xlabel('Crdof effect (log2)',fontstyle='italic',labelpad=2)
 peak=max(float(h.get_array().max()) for h in objs);norm=colors.LogNorm(1,peak)
 for h in objs:h.set_norm(norm)
 line(f,32.2,108.7,34.3,108.7,MUTE,.7);line(f,35.3,108.7,37.4,108.7,MUTE,.7);txt(f,39.6,108.7,'Diagonal: equal effects',6.9,va='center',color=MUTE);txt(f,115,108.7,'Genes per hexagon',6.9,va='center',color=MUTE);bar(f,140,107.6,48,DENSITY,norm,[v for v in (1,10,100,1000) if v<=peak]);
 section(f,'B',16,122.2,'Rank concordance over time');
 for x,lab in [(133.2,'G'),(148.3,'I')]:
  co=BGI[lab];line(f,x,125,x+5,125,co,1);mark(f,x+2.5,125,'o' if lab=='G' else 'D',co,co,3);txt(f,x+6.5,125,lab,7,va='center',fontweight='bold',color=co)
 for i,(left,w,arr,xv,lim,ticks,labs,caption) in enumerate([(35.0,78.5,[3,6,12,24],[3,6,12,24],(1,26),[3,6,12,24],['3','6','12','24'],'Time after transfer (h)'),(143,45,['early','late'],[0,1],(-.35,1.35),[0,1],['Early','Late'],'Window')]):
  a=g.axmm(f,left,135.5,w,32.5);a.set_ylim(-.2,.6);a.set_xlim(*lim);a.set_xticks(ticks,labs);a.set_yticks([-.2,0,.2,.4,.6]);a.grid(axis='y',color=LIGHT,lw=.40);a.axhline(0,c=MID,lw=.7);a.set_axisbelow(True);a.set_xlabel(caption,labelpad=2);a.tick_params(pad=2)
  for k,m in [('G','o'),('I','D')]:
   vals=[met.loc[(f'{k}_{t}' if i==0 else f'{k}_WINDOW_{t}'),'rho_all_common'] for t in arr];a.plot(xv,vals,c=BGI[k],marker=m,ms=4,mew=.35,mec='white',lw=.9)
  if i==0:a.set_ylabel('Spearman ρ',labelpad=2)
 section(f,'C',16,183.0,'Direction among genes detected in both projects');txt(f,18.1,192.2,'Signs are ordered by project: DOF, then PSR1.',6.95,color=MUTE)
 pos=[18,56,78.5,97.5,116.5,135.5];heads=['Contrast','Both detected','(+,+)','(−,−)','(+,−)','(−,+)']
 for i,(xx,hd) in enumerate(zip(pos,heads)):
  if i==0:txt(f,xx,200,hd,7.25,fontweight='bold')
  else:center(f,xx,201.3,hd,7.25,fontweight='bold')
 center(f,171.5,201.3,'Same direction',7.25,fontweight='bold');line(f,17.7,204.7,192,204.7,MID,.56)
 ys=np.arange(13)*4.93+208.2;ys[1:]+=1.65;ys[7:]+=1.65
 for i,(k,yy) in enumerate(zip(KEYS,ys)):
  rec=met.loc[k];lab=SHORT.get(k, f'{k[0]}   {k.split("_")[-1]} h');is_window=k in SUM[1:]
  if is_window:box(f,17.7,yy-2.25,174.55,4.5,BAND)
  if i in (1,7):line(f,17.7,yy-3.3,192,yy-3.3,LIGHT,.53)
  txt(f,18.5,yy,lab,7.15,va='center',fontweight='bold' if k in SUM else 'normal',color=BGI[k[0]])
  for xx,col in zip(pos[1:],['joint_detected','both_positive','both_negative','dof_pos_psr_neg','dof_neg_psr_pos']):center(f,xx,yy,f'{int(rec[col]):,}',7.1)
  if rec.joint_detected:
   line(f,150,yy,176,yy,LIGHT,1.8);line(f,150,yy,150+.26*rec.same_pct_joint,yy,'#446975',1.8);txt(f,192,yy,f'{rec.same_pct_joint:.1f}%',6.9,ha='right',va='center')
  else:txt(f,192,yy,'—',7,ha='right',va='center',color=MUTE)
 return write(f,'S12')
if __name__=='__main__':
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--figure',choices=['all','S11','S12'],default='all');a=ap.parse_args();g.setup();fp=plot_output()/'metadata/S11_S12_artwork.json';records={k['file']:k for k in (json.loads(fp.read_text()) if fp.exists() else [])}
 for nam,func in [('S11',s11),('S12',s12)]:
  if a.figure in ('all',nam):
   r=func();records[r['file']]=r;print(r['file'])
 fp.write_text(json.dumps(list(records.values()),indent=2)+'\n',encoding='utf-8')
