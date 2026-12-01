from plotenv import plot_data, plot_output, plot_font
"""Figure 3 layout maintenance: fixed scientific inputs, A4 Arial >=6 pt."""
import json,math,os,heapq
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap,Normalize,to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle,FancyArrowPatch,Circle
from matplotlib.text import Text

ROOT=plot_data();W,H=210,297
PACKAGE_ROOT=plot_output()
INK='#243746';MUT='#A33E70';PSR='#B48C42';POS='#4B9D98';NEG='#BE7097';GREY='#BAC4CB'
BGI={'B':'#7A6A9B','G':'#6D8794','I':'#B8864B'}
HEADER_RULE='#C8D3DA'
COLORBAR_W=17.5
MC=dict(zip([f'M{k:02}'for k in range(1,10)],['#617CA2','#6F9B83','#BF9251','#9981AF','#559BA6','#A5795C','#727F9E','#AE5579','#468F89']))
LC={'shared':'#7C6B9C','dof_experiment':MUT,'psr1_experiment':PSR}
MOT={'WAAAG':'#315F9E','P1BS':'#C18A28'}
ANCHORS=['CrPTC1','CrPTB7','CrPTB2','CrPHO1'];FAMILY=['B_0','G_WINDOW_late','I_WINDOW_late']
DIV=LinearSegmentedColormap.from_list('effect',[NEG,'#FAFAF8',POS])
AUDIT=[]
DRAW_AUDIT={}

def read(n):return pd.read_csv(ROOT/n,sep='\t',low_memory=False)
PR=read('inputs/prior_current_registry.tsv').set_index('gene')
ROWS=read('data/figure_rows.tsv')
GENES=read('inputs/current_gene_modules.tsv.gz').set_index('gene')
EF=read('inputs/prior_effects.tsv.gz').set_index(['gene','contrast'])
EDGE=read('inputs/prior_response_edges.tsv')
SITE=read('inputs/promoter_exact_sites.tsv');SITE=SITE[SITE.sequence_rule=='raw']
POST=read('data/model/prior_posteriors.tsv').set_index(['gene','entity','variant','contrast'])
JOINT=read('data/model/prior_joint_probabilities.tsv').set_index(['gene','variant','contrast'])

def yes(v):return str(v).lower()=='true'
def pale(c,s=.25):return tuple(1-s+s*a for a in to_rgb(c))
def mcolor(r):
    m=r.get('module','Outside');c=MC.get(m,'#BCC5CC'if m=='MO'else'#F0F2F3')
    return pale(c,.32)if r.get('membership_class')=='noncore'else c
def setup():
    plot_font()
    plt.rcParams.update({'font.family':plot_font(),'font.size':6.5,'pdf.fonttype':42,'axes.labelsize':6.5,
        'xtick.labelsize':6,'ytick.labelsize':6.5,'axes.linewidth':.45,'xtick.major.width':.45,
        'ytick.major.width':.45,'xtick.major.size':2,'ytick.major.size':2,'axes.unicode_minus':False,
        'text.color':INK,'axes.labelcolor':INK,'xtick.color':INK,'ytick.color':INK})
def page():return plt.figure(figsize=(W/25.4,H/25.4))
def text(f,x,y,s,**kw):
    kw.setdefault('fontsize',6.5);kw.setdefault('va','center')
    return f.text(x/W,1-y/H,str(s),**kw)
def rect(f,x,y,w,h,**kw):
    p=Rectangle((x/W,1-(y+h)/H),w/W,h/H,transform=f.transFigure,**kw);f.add_artist(p);return p
def line(f,x1,y1,x2,y2,**kw):
    p=Line2D([x1/W,x2/W],[1-y1/H,1-y2/H],transform=f.transFigure,**kw);f.add_artist(p);return p
def span(f,x0,x1,y,color,inset=.8,gid=None):
    return line(f,x0+inset,y,x1-inset,y,color=color,lw=.65,solid_capstyle='butt',gid=gid)
def dot(f,x,y,c,ms=2.5,marker='o',ec=None,mew=.35):
    return line(f,x,y,x,y,ls='',marker=marker,ms=ms,mfc=c,mec=ec or c,mew=mew)
def letter(f,x,y,s):text(f,x,y,s,fontsize=10,fontweight='bold',va='top')
def axmm(f,x,y,w,h):return f.add_axes([x/W,1-(y+h)/H,w/W,h/H])

def commit(pdf,f,tag):
    f.canvas.draw();rend=f.canvas.get_renderer();ts=[t for t in f.findobj(Text)if t.get_visible()and t.get_text().strip()]
    assert min(t.get_fontsize()for t in ts)>=6
    outside=[]
    for t in ts:
        b=t.get_window_extent(rend)
        if b.x0<-.5 or b.y0<-.5 or b.x1>f.bbox.x1+.5 or b.y1>f.bbox.y1+.5:outside.append(t.get_text())
    assert not outside,outside
    AUDIT.append(dict(page=tag,minimum_font_pt=min(t.get_fontsize()for t in ts),text_inside_page=True))
    pdf.savefig(f);plt.close(f)

def route(start,end,boxes):
    def cross(p,q,b):
        low,high=0.,1.
        for k,(lo,hi)in enumerate([(b[0]+1e-8,b[1]-1e-8),(b[2]+1e-8,b[3]-1e-8)]):
            d=q[k]-p[k]
            if abs(d)<1e-12:
                if not lo<p[k]<hi:return False
            else:
                a,z=(lo-p[k])/d,(hi-p[k])/d;low=max(low,min(a,z));high=min(high,max(a,z))
                if low>=high:return False
        return low<high
    if not any(cross(start,end,b)for b in boxes):return[start,end]
    v=[start,end]+[(x,y)for a,b,c,d in boxes for x in[a,b]for y in[c,d]];g={i:[]for i in range(len(v))}
    for i,p in enumerate(v):
        for j in range(i+1,len(v)):
            q=v[j]
            if not any(cross(p,q,b)for b in boxes):
                w=math.dist(p,q);g[i].append((j,w));g[j].append((i,w))
    todo=[(0,0,[0])];done=set()
    while todo:
        d,i,path=heapq.heappop(todo)
        if i==1:return[v[k]for k in path]
        if i in done:continue
        done.add(i)
        for j,w in g[i]:heapq.heappush(todo,(d+w,j,path+[j]))
    raise ValueError('Unroutable expression-association edge')

def current_network(f,cx,cy,R):
    first_text=len(f.texts)
    nodes=read('data/network/display_nodes.tsv').set_index('gene')
    edges=read('data/network/display_edges.tsv.gz')
    focal=nodes[nodes.is_focal]
    for is_focal in[False,True]:
        for layer in ['psr1_experiment','dof_experiment','shared']:
            for e in edges[(edges.layer==layer)&(edges.touches_focal==is_focal)].itertuples():
                a,b=nodes.loc[e.source],nodes.loc[e.target]
                boxes=[(r.x-.145,r.x+.145,r.y-.09,r.y+.09)for g,r in focal.iterrows()if g not in[e.source,e.target]]
                points=route((a.x,a.y),(b.x,b.y),boxes)
                for p,q in zip(points,points[1:]):
                    line(f,cx+R*p[0],cy-R*p[1],cx+R*q[0],cy-R*q[1],color=LC[layer],lw=.45 if is_focal else .18,
                        alpha=.55 if is_focal else(.25 if layer=='shared'else .12))
    exported=[]
    for g,r in nodes.iterrows():
        annotation=GENES.loc[g]if g in GENES.index else dict(module='Outside')
        label=PR.loc[g,'label']if g in PR.index else ('CrDOF'if r.label=='DOF'else'CrPSR1'if r.label=='PSR1'else str(r.label))
        x,y=cx+R*r.x,cy-R*r.y
        if r.is_focal:
            col=MUT if r.label=='DOF'else PSR
            rect(f,x-4.4,y-1.95,8.8,3.9,facecolor='white',edgecolor=col,lw=.65,zorder=20)
            text(f,x,y,label,ha='center',fontsize=6.7,fontweight='bold',color=col,zorder=21)
        else:
            dot(f,x,y,mcolor(annotation)if r.eligible_both else'white',ms=3 if r.is_anchor else 1.1,
                marker='D'if r.is_tf and not r.is_anchor else'o',ec=INK if r.is_anchor else'white',mew=.35 if r.is_anchor else .12)
            if not r.eligible_both:
                dot(f,x,y,'none',ms=2.9,marker='x',ec='#83909A',mew=.35)
            if r.is_anchor:
                ang=float(r.anchor_angle);right=np.cos(ang)>=0
                text(f,cx+(R+1.7)*np.cos(ang),cy-(R+1.7)*np.sin(ang),label,
                    rotation=np.degrees(ang)+(0 if right else 180),rotation_mode='anchor',
                    ha='left'if right else'right',fontsize=6.1,fontweight='bold'if label in ANCHORS else'normal',
                    color=INK if r.eligible_both else'#83909A')
        exported.append(dict(gene=g,label=label,module=annotation.get('module','Outside'),x=r.x,y=r.y))
    pd.DataFrame(exported).to_csv(PACKAGE_ROOT/'metadata/Figure3_A_node_annotations.tsv',sep='\t',index=False)
    for i,t in enumerate(f.texts[first_text:]):t.set_gid(f'A_network_label_{i}')
    DRAW_AUDIT['A']=dict(genes=len(nodes),associations=len(edges),center_mm=[cx,cy],radius_mm=R)

def network_legends(f):
    """Combined A/B legends occupy the space beneath the baseline network."""
    first_text=len(f.texts)
    for layer,label,x,y in [('shared','Both',111,65),('dof_experiment','Crdof only',129,65),
                            ('psr1_experiment','Crpsr1 only',111,69)]:
        line(f,x,y,x+3,y,color=LC[layer],lw=.9)
        text(f,x+4,y,label,fontsize=6,fontstyle='normal'if layer=='shared'else'italic')
    for x,col,label in [(111,POS,'Positive'),(133,NEG,'Negative')]:
        line(f,x,74,x+3,74,color=col,lw=.9);text(f,x+4,74,label,fontsize=6)
    text(f,111,78.5,f'{DRAW_AUDIT["A"]["genes"]} genes / {DRAW_AUDIT["A"]["associations"]:,} associations',fontsize=6)
    text(f,111,82,'30 libraries per experiment',fontsize=6)
    for i,module in enumerate([*MC,'MO','Outside']):
        x=111+(i%4)*9;y=88+(i//4)*4
        dot(f,x,y,MC.get(module,'#BCC5CC'if module=='MO'else'#F0F2F3'),ms=2.2)
        text(f,x+1.5,y,module,fontsize=6)
    text(f,111,101,'Node colours: C9; pale = noncore',fontsize=6)
    for i,t in enumerate(f.texts[first_text:]):t.set_gid(f'AB_legend_{i}')

def response(f,cx,cy,R,key,fs=6):
    first_text=len(f.texts)
    ids=ROWS.sort_values(['module','label']).gene.tolist()
    angles=np.linspace(np.pi/2,np.pi/2+2*np.pi,len(ids),endpoint=False)
    xy={g:(np.cos(a),np.sin(a))for g,a in zip(ids,angles)}
    src={'dof':(-.30,0),'psr1':(.30,0)}
    z=EDGE[EDGE.contrast.eq(key)&EDGE.target.isin(ids)];active=set(z.target)
    for r in z.itertuples():
        p,q=src[r.source],xy[r.target]
        a=FancyArrowPatch(((cx+R*p[0])/W,1-(cy-R*p[1])/H),((cx+R*q[0])/W,1-(cy-R*q[1])/H),
            transform=f.transFigure,arrowstyle='->',mutation_scale=4.0,lw=.5,alpha=.7,
            color=POS if r.effect>0 else NEG,shrinkA=3,shrinkB=2,connectionstyle='arc3,rad=.035',
            gid=f'B_edge_{key}_{r.source}_{r.target}')
        f.add_artist(a)
    for e,(xx,yy)in src.items():
        x,y=cx+R*xx,cy-R*yy;dot(f,x,y,MUT if e=='dof'else PSR,ms=2.7)
        text(f,x+(-1 if e=='dof'else 1),y+2.3,'Crdof'if e=='dof'else'Crpsr1',ha='center',fontsize=6,fontstyle='italic')
    for g,(xx,yy)in xy.items():
        r=PR.loc[g];a=np.degrees(np.arctan2(yy,xx));right=xx>=0
        dot(f,cx+R*xx,cy-R*yy,mcolor(r),ms=2.5 if r.label in ANCHORS else 2.0,ec=INK,mew=.6 if r.label in ANCHORS else .25)
        text(f,cx+(R+1.2)*xx,cy-(R+1.2)*yy,r.label,rotation=a if right else a+180,
            rotation_mode='anchor',ha='left'if right else'right',fontsize=fs,
            fontweight='bold'if r.label in ANCHORS else'normal',color=INK if g in active else'#81919B')
    for i,t in enumerate(f.texts[first_text:]):t.set_gid(f'B_{key}_label_{i}')
    DRAW_AUDIT.setdefault('B',{})[key]=dict(center_mm=[cx,cy],radius_mm=R,genes=ids,
        edges=[dict(source=r.source,target=r.target,effect=float(r.effect)) for r in z.itertuples()])

def colorbar(f,x,y,w):
    a=axmm(f,x,y,w,1.3);a.set_gid('C_effect_colorbar')
    c=f.colorbar(plt.cm.ScalarMappable(norm=Normalize(-8,8),cmap=DIV),cax=a,orientation='horizontal')
    c.set_ticks([-8,0,8]);c.ax.tick_params(labelsize=6,pad=1,length=1.3);c.outline.set_linewidth(.35)
    c.solids.set_rasterized(False)

def integrated(f):
    top=133.;rh=4.60
    hx=52;cw=3.70;mx0,mx1=80,116;px0,px1=126,145;sx0,sx1=151,198
    model_min,model_max=-6.5,1.5
    X=lambda v:mx0+(v-model_min)/(model_max-model_min)*(mx1-mx0)
    P=lambda v:px0+v*(px1-px0)
    S=lambda v:sx0+(v+1500)/1700*(sx1-sx0)
    text(f,37.5,129,'Gene',fontsize=6.5,fontweight='bold',ha='right')
    text(f,44,129,'Module',fontsize=6.2,ha='center')
    span(f,24,38,131,HEADER_RULE);span(f,39,49,131,HEADER_RULE)
    text(f,hx+3*cw,118,'DESeq2 effects',ha='center',fontsize=6.4)
    span(f,hx,hx+6*cw,120.5,HEADER_RULE,gid='C_header_DESeq2')
    for j,(entity,name,col)in enumerate([('dof','Crdof',MUT),('psr1','Crpsr1',PSR)]):
        left=hx+j*3*cw;right=left+3*cw
        text(f,(left+right)/2,124,name,ha='center',fontsize=6,fontstyle='italic',color=col)
        span(f,left,right,126.2,col,gid='C_header_material_'+entity)
        for k,label in enumerate(['B','GL','IL']):
            x0=left+k*cw
            text(f,x0+cw/2,129,label,ha='center',fontsize=6,color=BGI[label[0]])
            span(f,x0,x0+cw,131,BGI[label[0]],gid=f'C_header_{entity}_{label}')
    text(f,112,118,'mashr: late I',ha='center',fontsize=6.5,fontweight='bold')
    span(f,78,146,120.5,HEADER_RULE,gid='C_header_mashr')
    text(f,(mx0+mx1)/2,129,'Mean +/- SD',ha='center',fontsize=6.2)
    span(f,mx0,mx1,131,HEADER_RULE)
    text(f,(px0+px1)/2,124,'Joint negative',ha='center',fontsize=6.2)
    dot(f,px0+.3,129,INK,ms=2.5);text(f,px0+2,129,'Sign',fontsize=6)
    dot(f,px0+10,129,'white',ec=INK,marker='D',ms=2.5);text(f,px0+12,129,'Size',fontsize=6)
    span(f,px0,px1,131,HEADER_RULE)
    text(f,(sx0+sx1)/2,118,"Gene 5' boundary (bp)",ha='center',fontsize=6.2)
    span(f,sx0,sx1,120.5,HEADER_RULE,gid='C_header_motif')
    for v in [-1500,-500,0,200]:
        text(f,S(v),129,str(v)if v<=0 else'+200',fontsize=6,ha='right'if v in[0,200]else'center')
        line(f,S(v),131,S(v),132,color='#8E9EAA',lw=.35)
    line(f,X(0),top-1,X(0),top+len(ROWS)*rh,color='#A5B3BD',lw=.4,ls=(0,(2,2)))
    line(f,P(.95),top-1,P(.95),top+len(ROWS)*rh,color='#A5B3BD',lw=.4,ls=(0,(2,2)))
    line(f,121,123,121,top+len(ROWS)*rh,color='#D9E0E5',lw=.4)
    exported=[];heat_audit=[];joint_audit=[];site_audit=[]
    for i,r in enumerate(ROWS.itertuples()):
        yy=top+(i+.5)*rh
        if r.label in ANCHORS:rect(f,12,top+i*rh,186,rh,facecolor='#EFF4F6',edgecolor='none',zorder=-2)
        text(f,37.5,yy,r.label,fontweight='bold'if r.label in ANCHORS else'normal',fontstyle='italic',fontsize=6.3,
             ha='right',gid='C_gene_'+r.gene)
        rect(f,39,yy-(rh-.55)/2,10,rh-.55,facecolor=mcolor(r._asdict()),edgecolor='none')
        text(f,44,yy,r.display_module,ha='center',fontsize=6,color='white'if yes(r.core)else INK)
        for j,e in enumerate(['dof','psr1']):
            for k,key in enumerate(FAMILY):
                q=EF.loc[r.gene,key];v=float(q['log2FoldChange_'+e]);ok=yes(q['testable_'+e]);xx=hx+(j*3+k)*cw
                rect(f,xx,yy-(rh-.35)/2,cw-.2,rh-.35,
                     facecolor=DIV(np.clip((v+8)/16,0,1))if ok else'#D6DADD',edgecolor='white',lw=.1,
                     gid=f'C_heat_{r.gene}_{e}_{key}')
                if ok and yes(q['detected_'+e]):dot(f,xx+(cw-.2)/2,yy,INK,ms=1.1,mew=0)
                if ok and abs(v)>8:dot(f,xx+cw-.6,yy-.65,INK,ms=1.2,marker='^',mew=0)
                heat_audit.append(dict(gene=r.gene,entity=e,contrast=key,effect=v,testable=ok,
                                       detected=ok and yes(q['detected_'+e])))
            p=POST.loc[r.gene,e,'adaptive','IL'];y=yy+(-.75 if e=='dof'else .75)
            if yes(p.available):
                mu,sd=float(p.posterior_mean),float(p.posterior_SD)
                assert model_min<=mu-sd<=mu+sd<=model_max,(r.label,e,mu,sd)
                line(f,X(mu-sd),y,X(mu+sd),y,color=MUT if e=='dof'else PSR,lw=.65,
                     gid=f'C_posterior_interval_{r.gene}_{e}')
                dot(f,X(mu),y,MUT if e=='dof'else PSR,ms=2.4,marker='o'if e=='dof'else's').set_gid(f'C_posterior_mean_{r.gene}_{e}')
            elif j==0:text(f,(mx0+mx1)/2,yy,'NA',fontsize=6,ha='center',color='#84949F')
            exported.append(dict(gene=r.gene,label=r.label,entity=e,contrast='IL',available=p.available,
                posterior_mean=p.get('posterior_mean'),posterior_SD=p.get('posterior_SD')))
        q=JOINT.loc[r.gene,'adaptive','IL']
        if yes(q.available):
            dot(f,P(q.both_negative),yy-.65,INK,ms=2.4).set_gid('C_joint_sign_'+r.gene)
            dot(f,P(q.both_negative_margin),yy+.65,'white',ec=INK,ms=2.5,marker='D').set_gid('C_joint_size_'+r.gene)
        else:text(f,(px0+px1)/2,yy,'NA',ha='center',fontsize=6,color='#84949F')
        joint_audit.append(dict(gene=r.gene,available=yes(q.available),sign=float(q.both_negative),size=float(q.both_negative_margin)))
        bandh=rh-.6
        rect(f,S(-500),yy-bandh/2,S(0)-S(-500),bandh,facecolor='#E8EEF1',edgecolor='none')
        rect(f,S(-200),yy-bandh/2,S(0)-S(-200),bandh,facecolor='#D4E1E7',edgecolor='none')
        rect(f,S(0),yy-bandh/2,S(200)-S(0),bandh,facecolor='#F4F0E8',edgecolor='none')
        line(f,sx0,yy,sx1,yy,color='#B2C0C9',lw=.35)
        for h in SITE[SITE.gene==r.gene].itertuples():
            xx=S((h.relative_start+h.relative_end)/2)
            # All exact candidates share one tick style; overlap annotation is
            # retained in the TSV but deliberately not encoded in this figure.
            line(f,xx,yy-1.45,xx,yy+1.45,color=MOT[h.motif_id],lw=.7,gid=f'C_motif_site_{len(site_audit)}')
            site_audit.append(dict(gene=r.gene,motif=h.motif_id,start=h.relative_start,end=h.relative_end))
        line(f,S(0),yy-bandh/2,S(0),yy+bandh/2,color='#94A5B0',lw=.3,ls=(0,(1,1)))
    bottom=top+len(ROWS)*rh+2
    line(f,mx0,bottom,mx1,bottom,color=INK,lw=.55)
    line(f,px0,bottom,px1,bottom,color=INK,lw=.55)
    for v in [-6,-4,-2,0,1]:
        line(f,X(v),bottom,X(v),bottom+1,color=INK,lw=.4);text(f,X(v),bottom+3.2,str(v),ha='center',fontsize=6)
    for v in [0,.5,1]:
        line(f,P(v),bottom,P(v),bottom+1,color=INK,lw=.4);text(f,P(v),bottom+3.2,str(v),ha='center',fontsize=6)
    colorbar(f,hx+(cw*6-COLORBAR_W)/2,bottom,COLORBAR_W)
    text(f,hx+cw*3,bottom+7.2,'log2 effect',ha='center',fontsize=6)
    text(f,(mx0+mx1)/2,bottom+7.2,'IL effect (log2)',ha='center',fontsize=6.2)
    text(f,(px0+px1)/2,bottom+7.2,'Probability',ha='center',fontsize=6.2)
    for j,(m,c)in enumerate(MOT.items()):
        x=sx0+24*j;line(f,x,bottom+1,x+3,bottom+1,color=c,lw=1);text(f,x+4,bottom+1,m,fontsize=6)
    text(f,sx0,bottom+7.2,'Exact sequence matches',fontsize=6)
    for j,(label,col,mark)in enumerate([('Crdof',MUT,'o'),('Crpsr1',PSR,'s')]):
        x=82+j*18;y=bottom+12.5
        dot(f,x,y,col,ms=2.7,marker=mark)
        text(f,x+2,y,label,fontsize=6,fontstyle='italic',gid='C_mashr_legend_'+label)
    pd.DataFrame(exported).to_csv(PACKAGE_ROOT/'metadata/Figure3_C_plotted_posterior_effects.tsv',sep='\t',index=False)
    DRAW_AUDIT['C']=dict(top_mm=top,row_height_mm=rh,bottom_mm=top+len(ROWS)*rh,
        gene_order=ROWS.gene.tolist(),heat=heat_audit,joint=joint_audit,motif_sites=site_audit,
        gene_label_right_mm=37.5,posterior_colors=dict(dof=MUT,psr1=PSR),heat_range=[-8,8],
        posterior_range=[model_min,model_max],joint_range=[0,1],motif_range=[-1500,200],
        material_legend_y_mm=bottom+12.5)

def build():
    f=page();letter(f,12,13,'A');current_network(f,59,65,30.5)
    letter(f,111,13,'B')
    for key,label,cx,cy,ty in [('B_0','B',129,41,17.4),
                               ('I_WINDOW_late','IL',174.5,41,17.4),
                               ('G_WINDOW_late','GL',174.5,86.56,64.0)]:
        response(f,cx,cy,10.2,key)
        text(f,cx,ty,label,ha='center',fontsize=7.3,fontweight='bold',color=BGI[label[0]])
        span(f,cx-16.5,cx+16.5,ty+2.5,BGI[label[0]],gid='B_header_'+label)
    network_legends(f)
    letter(f,12,114,'C');integrated(f)
    letter(f,12,253,'D');text(f,105,254,'Dual-LUC (reserved)',ha='center',fontsize=7,color='#82929C')
    rect(f,12,259,186,26,facecolor='white',edgecolor='#BDCAD2',lw=.5)
    for j,g in enumerate(ANCHORS):
        if j:line(f,12+46.5*j,259,12+46.5*j,285,color='#D6DFE4',lw=.4)
        text(f,12+46.5*(j+.5),264,g,ha='center',fontsize=7,fontstyle='italic',color='#738691')
    return f

def main_figure():
    f=build()
    with PdfPages(PACKAGE_ROOT/'output/pdf/Figure3.pdf')as pdf:
        commit(pdf,f,'Figure3 network layout and aligned evidence table')

if __name__=='__main__':
    setup();main_figure()
    (PACKAGE_ROOT/'metadata/Figure3_font_artists.json').write_text(json.dumps(AUDIT,indent=2),encoding='utf-8')
    (PACKAGE_ROOT/'metadata/Figure3_plotted_data.json').write_text(json.dumps(DRAW_AUDIT,indent=2),encoding='utf-8')
