from plotenv import plot_data, plot_output, plot_font
"""Figure 2 A-D, frozen statistics with revised physical layout and palette."""
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.font_manager import FontProperties
import style as S
import panels as P

AUDIT={}
B_BODY_TOP=111
B_BODY_BOTTOM=202.5

def panel_A(f):
    d=P.read('data/Figure2A_labeled_plot_data.tsv').set_index(['group','contrast'])
    S.letter(f,15,15,'A')
    for x,c,t in [(81,S.NEG,'Negative'),(113,S.POS,'Positive')]:
        S.rect(f,x,16.1,3,1.7,facecolor=c,edgecolor='none')
        S.text(f,x+4.5,17,t,fontsize=6.5)
    xs=[54.5+j*28.2 for j in range(5)];cw=27.7
    for kind,left,right in [('B',xs[0],xs[0]+cw),('G',xs[1],xs[2]+cw),('I',xs[3],xs[4]+cw)]:
        S.text(f,(left+right)/2,24,kind,fontsize=8,ha='center',fontweight='bold',color=S.BGI[kind])
        S.span(f,left,right,26.6,S.BGI[kind],gid='A_span_'+kind)
    for x,lab in zip(xs,['0 h','Early: 3 / 6 h','Late: 12 / 24 h','Early: 3 / 6 h','Late: 12 / 24 h']):
        S.text(f,x+cw/2,30,lab,fontsize=6.2,ha='center')
    S.text(f,17,30,'Module',fontsize=6.2)
    S.text(f,32.5,30,'N',ha='center',fontsize=6.2)
    S.text(f,46.5,30,'Genotype',ha='center',fontsize=6.2)
    groups=[*S.COL,'MO'];ys=[36.5+5.2*i for i in range(9)]+[86.5]
    fixed_n={}
    for group,y in zip(groups,ys):
        sizes=d.loc[group].set_size.unique()
        assert len(sizes)==1
        fixed_n[group]=int(sizes[0])
        S.rect(f,15.2,y-2,.65,4,facecolor=S.COL.get(group,'#BCC5CC'),edgecolor='none')
        S.text(f,17,y,group,fontsize=6.5)
        S.text(f,32.5,y,fixed_n[group],ha='center',fontsize=6.2)
        for e,off in [('Crdof',-1.15),('Crpsr1',1.15)]:
            S.text(f,51.5,y+off,e,ha='right',fontsize=6,fontstyle='italic')
    labels=[]
    for key,x in zip(P.KEYS,xs):
        a=S.axmm(f,x,33.8,cw,55.6);a.set_gid('A_'+key)
        a.set(xlim=(-110,110),ylim=(89.4,33.8));a.patch.set_alpha(0)
        for v in [-50,50]:a.axvline(v,color='#E0E6EA',lw=.35,zorder=0)
        a.axvline(0,color='#8799A2',lw=.5,zorder=0)
        for group,y in zip(groups,ys):
            r=d.loc[group,key]
            for e,off in [('dof',-1.15),('psr1',1.15)]:
                for direction,col,sign in [('negative',S.NEG,-1),('positive',S.POS,1)]:
                    pct=float(r[e+'_'+direction+'_pct']);count=int(r[e+'_'+direction]);txt=str(count)
                    a.barh(y+off,sign*pct,height=1.75,color=col,edgecolor='none',zorder=3)
                    inside=pct*cw/220>=len(txt)*1.18+.7
                    xx=sign*pct/2 if inside else sign*(pct+4)
                    ha='center'if inside else'right'if sign<0 else'left'
                    a.text(xx,y+off,txt,fontsize=6,ha=ha,va='center',color=S.INK,zorder=4)
                    labels.append(dict(group=group,contrast=key,entity=e,direction=direction,
                                       count=count,pct=pct,denominator=int(r.n_common),label_inside=inside))
        a.set_yticks([]);a.set_xticks([-50,0,50],['50','0','50'])
        a.tick_params(labelsize=6,pad=1,length=1.3);a.spines[:].set_visible(False)
    S.text(f,124.75,95,'Detected / common testable genes (%)',ha='center',fontsize=6.2)
    AUDIT['A']=dict(fixed_module_sizes=fixed_n,bar_axis_width_mm=cw,bar_axis_gap_mm=.5,
                    N_definition='Fixed core membership >= 0.4; MO is its fixed full set',
                    percentage_denominator='Common testable genes per module and contrast, unchanged',
                    special_M08_M09_highlighting=False,labels=labels)


def composition(f):
    """Four joint-sign rectangles, with original counts and independent contrast scales."""
    S.letter(f,15,103,'B')
    # Native Arial italics also slant the numeral in Crpsr1; mathtext keeps
    # digits upright even inside mathit, so use separately styled text runs.
    title_runs=[('Signs: ','normal'),('Crdof','italic'),(' / ','normal'),('Crpsr1','italic')]
    renderer=f.canvas.get_renderer()
    widths=[renderer.get_text_width_height_descent(
        label,FontProperties(family=plot_font(),style=style,size=6.2),False)[0]/f.dpi*25.4
        for label,style in title_runs]
    x=57-sum(widths)/2
    for (label,style),width in zip(title_runs,widths):
        S.text(f,x,104,label,fontsize=6.2,fontstyle=style)
        x+=width
    d=P.read('data/Figure2C_all_C9_quadrant_counts.tsv').set_index(['direction_class','contrast','module'])
    totals=P.read('data/Figure2C_quadrant_totals.tsv').set_index(['direction_class','contrast'])
    maximum={key:int(d.xs(key,level='contrast').n_total.max())for key in P.BC}
    quadrants=[('both_positive','+/+'),('dof_negative_psr1_positive','-/+'),
               ('dof_positive_psr1_negative','+/-'),('both_negative','-/-')]
    modules=[*S.COL,'MO','Outside'];width,height=40,44.5
    records=[]
    for i,(name,title)in enumerate(quadrants):
        x=15+(i%2)*42.5;y=B_BODY_TOP+(i//2)*47
        S.rect(f,x,y,width,height,facecolor='white',edgecolor='#C2CDD4',lw=.45)
        S.text(f,x+1.3,y+2.7,title,fontsize=7,fontweight='bold',color=P.DC[name])
        S.rect(f,x+.25,y+.25,width-.5,.42,facecolor=P.DC[name],edgecolor='none')
        for j,key in enumerate(P.BC):
            xx=x+9.4+j*9.8;kind=P.SHORT[key][0]
            S.text(f,xx+4.4,y+6.2,P.SHORT[key],ha='center',fontsize=6.4,fontweight='bold',color=S.BGI[kind])
            S.span(f,xx,xx+9,y+8.4,S.BGI[kind],inset=.6)
            S.text(f,xx+4.4,y+11.1,f'n={int(totals.loc[name,key]["n"])}',ha='center',fontsize=6)
            if j:S.rect(f,xx-.5,y+4,.12,height-6,facecolor='#E5EAED',edgecolor='none')
        for ii,module in enumerate(modules):
            yy=y+15.2+ii*2.6
            S.text(f,x+1.3,yy,module,fontsize=6.2,color=S.COL.get(module,S.INK))
            for j,key in enumerate(P.BC):
                xx=x+9.4+j*9.8;r=d.loc[name,key,module];barw=4.8
                S.rect(f,xx,yy-.65,barw,1.3,facecolor='#EDF1F3',edgecolor='none')
                left=xx
                for n,col in [(int(r.n_core),P.module_color(module,True)),
                              (int(r.n_noncore),P.module_color(module,False)),
                              (int(r.n_not_clustered),P.module_color(module,True))]:
                    if not n:continue
                    ww=barw*n/maximum[key]
                    S.rect(f,left,yy-.65,ww,1.3,facecolor=col,
                           edgecolor='#9BA9B2'if module=='Outside'else'none',lw=.25)
                    left+=ww
                S.text(f,xx+8.8,yy,int(r.n_total),ha='right',fontsize=6,color=S.INK if r.n_total else'#89949C')
                records.append(dict(direction=name,contrast=key,module=module,n=int(r.n_total)))
    AUDIT['B']=dict(rectangle_width_mm=width,rectangle_height_mm=height,
                    composition_width_mm=82.5,body_top_mm=B_BODY_TOP,
                    body_bottom_mm=B_BODY_BOTTOM,bar_scale_max=maximum,records=records)


def gene_heat(f):
    """Complete shared IL cohort, Figure 1-style module/membership and heatmap headers."""
    S.letter(f,103,103,'C')
    rows=P.read('data/late_I_complete_cohort.tsv').sort_values('row_order')
    effects=P.read('data/late_I_complete_effects.tsv.gz').set_index(['gene','contrast'])
    keys=['B_0','G_WINDOW_late','I_3','I_6','I_12','I_24','I_WINDOW_late']
    module_x=125;module_w=6.5;u_x=132;u_w=3
    heat_x=137;heat_w=58;gap=2;cw=(heat_w-gap)/2
    # Keep the genotype/BGI/time headers above the cells. The overall header
    # begins alongside B, and the last heatmap row ends at B's lower edge.
    top=127;bodyh=B_BODY_BOTTOM-top;rowh=bodyh/len(rows)
    S.text(f,module_x-1.5,top-4.6,'Gene',ha='right',fontsize=6.2)
    S.text(f,module_x+module_w/2,top-4.6,'Module',ha='center',fontsize=6.2)
    S.text(f,u_x+u_w/2,top-4.6,'u',ha='center',fontsize=6.2)
    u=S.axmm(f,u_x,top,u_w,bodyh);u.set_gid('C_membership')
    S.heat(u,rows.max_membership.to_numpy()[:,None],S.plt.get_cmap('Greys'),0,1);u.axis('off')
    for i,row in enumerate(rows.itertuples()):
        yy=top+(i+.5)*rowh
        S.text(f,module_x-1.5,yy,row.label,fontsize=6.5,ha='right')
        S.rect(f,module_x+.13,top+i*rowh+.15,module_w-.26,rowh-.3,
               facecolor=P.module_color(row.module,row.core),edgecolor='white',lw=.35)
        S.text(f,module_x+module_w/2,yy,row.display_module,ha='center',fontsize=6,
               color='white'if row.core else S.INK)
    model_audits=[]
    for j,(e,name,col)in enumerate([('dof','Crdof',S.MUT),('psr1','Crpsr1',S.PSR)]):
        xx=heat_x+j*(cw+gap)
        a=S.axmm(f,xx,top,cw,bodyh);a.set_gid('C_effect_'+e)
        values=np.full((len(rows),len(keys)),np.nan);sig=np.zeros_like(values,dtype=bool)
        for i,row in enumerate(rows.itertuples()):
            for k,key in enumerate(keys):
                v=effects.loc[row.gene,key]
                if v['testable_'+e]==True:
                    values[i,k]=v['log2FoldChange_'+e];sig[i,k]=v['detected_'+e]==True
        S.heat(a,values);a.set_yticks([])
        a.set_xticks(np.arange(7)+.5,['0','L','3','6','12','24','L'],rotation=90)
        a.xaxis.tick_top();a.tick_params(labelsize=6.2,pad=1)
        yy,zz=np.where(sig);a.scatter(zz+.5,yy+.5,s=3.2,color=S.INK,marker='o')
        a.axhline(6,color=S.INK,lw=.55)
        for v in [1,2]:a.axvline(v,color='white',lw=1.3)
        S.text(f,xx+cw/2,top-15,name,ha='center',fontsize=7.5,fontstyle='italic',color=col)
        S.span(f,xx,xx+cw,top-12,col,gid='C_material_'+e)
        for kind,lo,hi in [('B',0,1),('G',1,2),('I',2,7)]:
            left=xx+cw*lo/7;right=xx+cw*hi/7
            S.text(f,(left+right)/2,top-8,kind,ha='center',fontsize=7,fontweight='bold',color=S.BGI[kind])
            S.span(f,left,right,top-5,S.BGI[kind],gid='C_span_'+e+'_'+kind)
        model_audits.append(dict(entity=e,genes=rows.gene.tolist(),contrasts=keys,
                                 values=values.tolist(),significant=sig.tolist(),
                                 outside_color_scale=int(np.sum(np.abs(values)>3))))
    S.colorbar(f,heat_x+(heat_w-S.COLORBAR_W)/2,top+bodyh+3,S.COLORBAR_W,1.3,label='log2 effect')
    AUDIT['C']=dict(heat_width_per_project_mm=cw,heat_height_mm=bodyh,
                    body_top_mm=top,body_bottom_mm=top+bodyh,
                    material_header_center_mm=top-15,aligned_to_B_bottom=True,
                    membership='continuous grayscale, same max membership values',
                    gene_order=rows.gene.tolist(),module_labels=rows.display_module.tolist(),
                    core_threshold=.4,out_of_range_markers=False,models=model_audits)


def candidates(f):
    """Original raw-effect forest values and Wald intervals, moved upwards."""
    S.letter(f,15,219.5,'D');d=P.read('data/four_anchor_effects.tsv')
    labels=['CrPTC1','CrPTB7','CrPTB2','CrPHO1']
    lims=[(-2.5,2.5),(-4,4),(-5,3),(-13,8)]
    ticks=[[-2,0,2],[-4,0,4],[-4,0,2],[-10,0,5]]
    records=[]
    for j,label in enumerate(labels):
        x=30+j*42;z=d[d.label.eq(label)].set_index('contrast').loc[P.BC]
        S.text(f,x+15.5,220.5,label,ha='center',fontsize=7,fontweight='bold',fontstyle='italic')
        a=S.axmm(f,x,228.5,31,18);a.set_gid('D_'+label)
        vals=[]
        for i,(key,r)in enumerate(z.iterrows()):
            for e,off,c,marker in [('dof',-.17,S.MUT,'o'),('psr1',.17,S.PSR,'s')]:
                v,se=r['log2FoldChange_'+e],r['lfcSE_'+e];sig=r['q_family_'+e]<.05
                vals.extend([v-1.96*se,v+1.96*se])
                a.errorbar(v,i+off,xerr=1.96*se,color=c,fmt=marker,ms=2.6,lw=.6,capsize=1,
                           markerfacecolor=c if sig else'white',markeredgewidth=.65)
                records.append(dict(gene=label,entity=e,contrast=key,effect=v,se=se,
                                    ci_low=v-1.96*se,ci_high=v+1.96*se,detected=bool(sig)))
        assert min(vals)>lims[j][0] and max(vals)<lims[j][1]
        a.set(xlim=lims[j],ylim=(2.5,-.5));a.axvline(0,color='#A5B2B9',lw=.45,ls='--')
        a.set_xticks(ticks[j]);a.set_yticks([0,1,2],['B','GL','IL']if j==0 else[])
        for tick in a.get_yticklabels():
            if tick.get_text():tick.set_color(S.BGI[tick.get_text()[0]])
        a.tick_params(labelsize=6,pad=1);a.spines['left'].set_visible(False)
    for i,(c,m,lab)in enumerate([(S.MUT,'o','Crdof'),(S.PSR,'s','Crpsr1')]):
        xx=86+i*25
        f.add_artist(Line2D([xx/S.W],[1-224.5/S.H],marker=m,color=c,ls='',ms=2.6,transform=f.transFigure))
        S.text(f,xx+3,224.5,lab,fontsize=6,fontstyle='italic')
    S.text(f,105,254.5,'Effect (log2)',ha='center',fontsize=6.3)
    AUDIT['D']=dict(records=records,axis_limits=lims,axis_ticks=ticks,
                    values_and_intervals_unchanged=True,old_panel='E')
