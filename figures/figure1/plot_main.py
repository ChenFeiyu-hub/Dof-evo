"""Updated A4 Figure 1. All module-dependent panels use the refitted C9."""
from style import *

def design(fig):
    ax=axmm(fig,97,18,91,44);ax.set_xlim(0,97);ax.set_ylim(44,0);ax.axis('off')
    xs=17+np.array(HOURS)*3.0
    ax.annotate('',xy=(94,5),xytext=(13,5),arrowprops={'arrowstyle':'->','lw':.8,'color':INK})
    ax.text(12,2,'Low P',fontsize=7,ha='right')
    for xx,h in zip(xs,HOURS):
        ax.plot([xx,xx],[4.3,5.7],color=INK,lw=.5);ax.text(xx,1,str(h),ha='center',fontsize=6.5)
    ax.text(97,1,'h',ha='right',fontsize=6.5)
    for yy,g,col in [(12,'WT',WT),(20,'dof',MUT)]:
        ax.text(12,yy,g,fontsize=8,va='center',ha='right',color=col)
        for xx in xs:
            for dx in [-1.7,0,1.7]:ax.add_patch(plt.Circle((xx+dx,yy),.65,facecolor=col,edgecolor='white',lw=.3))
    for j,xx in enumerate(xs):
        bx=xx+4.1
        kind='B' if j==0 else 'G'
        ax.plot([bx-.6,bx,bx,bx-.6],[12,12,20,20],color=BGI[kind],lw=.7)
        ax.text(bx+1,16,kind,va='center',fontsize=7,fontweight='bold',color=BGI[kind])
    ax.annotate('',xy=(89,26),xytext=(17,26),arrowprops={'arrowstyle':'->','lw':.6,'color':'#828D96'})
    ax.text(21,24.3,'subtract B',fontsize=6.3,va='bottom',color='#64747E')
    for xx in xs[1:]:
        ax.add_patch(Rectangle((xx-3,28),6,4,facecolor=pale(BGI['I'],.12),edgecolor=BGI['I'],lw=.5))
        ax.text(xx,30,'I',va='center',ha='center',fontweight='bold',fontsize=7,color=BGI['I'])
    for inds,lab in [([1,2],'Early mean'),([3,4],'Late mean')]:
        lo,hi=xs[inds[0]]-3,xs[inds[1]]+3
        ax.plot([lo,lo,hi,hi],[33,34,34,33],color=INK,lw=.6)
        ax.text((lo+hi)/2,35,lab,ha='center',va='top',fontsize=7,fontweight='bold')
    ax.text(53,42,'I(t) = G(t) - B',ha='center',fontsize=8)

def main_fate(fig):
    ms=fate_display()
    for i,m in enumerate(MODS):
        x=25+(i%3)*58;y=78+(i//3)*27
        text(fig,x,y-8,f'{m[3:]}  n={int(ms.loc[m,"n_core"])}',fontsize=7,fontweight='bold',color=MC[m])
        a=fate_curve(fig,(x,y,47,17.5),m)
        if i%3:a.set_yticklabels([])
        if i<6:a.set_xticklabels([])
        a.tick_params(labelsize=6.2)
        if i%3==0:a.set_ylabel('Z',fontsize=6.5,labelpad=2)
        if i>=6:a.set_xlabel('Time (h)',fontsize=6.5,labelpad=1)
        strip=axmm(fig,x,y-4,47,2.5);strip.set_xlim(0,100);strip.set_ylim(0,1);strip.axis('off');left=0
        for c,col in [('conserved_high',POS),('conserved_low',pale(POS)),('nonconserved_high',NEG),('nonconserved_low',pale(NEG))]:
            n=int(ms.loc[m,c]);pct=100*n/ms.loc[m,'n_core']
            strip.add_patch(Rectangle((left,0),pct,1,facecolor=col,edgecolor='white',lw=.25))
            if pct>=7:strip.text(left+pct/2,.5,str(n),ha='center',va='center',fontsize=6,color=INK if c.endswith('low') else 'white')
            left+=pct
    handles=[Line2D([],[],color=WT,lw=.85,label='WT'),Patch(facecolor=POS,label='Conserved'),
             Patch(facecolor=pale(POS),label='Conserved, low u'),Patch(facecolor=NEG,label='Nonconserved'),
             Patch(facecolor=pale(NEG),label='Nonconserved, low u')]
    fig.legend(handles=handles,loc='center',bbox_to_anchor=(.52,1-159/H),ncol=5,frameon=False,fontsize=6.1,handlelength=1.1,columnspacing=1.1)

def module_effects(fig,rect,numbers=True):
    x,y,w,h=rect;med=read('model/module_medians.tsv');dd=read('model/module_support.tsv').set_index('module').loc[MODS]
    cs=['B_0','I_3','I_6','I_12','I_24','I_WINDOW_late']
    mat=med.pivot(index='hard_module',columns='contrast',values='posterior_mean').reindex(index=MODS,columns=cs)
    a=axmm(fig,x+20,y,w-47,h);heat(a,mat,DIVERGE,-1,1)
    a.set_yticks(np.arange(9)+.5,[f'{m[3:]} ({int(dd.loc[m,"n_model"])})' for m in MODS],fontsize=6.1)
    a.set_xticks(np.arange(6)+.5,['B0','I3','I6','I12','I24','IL'],fontsize=6.1)
    for tick in a.get_xticklabels():tick.set_color(BGI[tick.get_text()[0]])
    if numbers:
        for i in range(9):
            for j in range(6):a.text(j+.5,i+.5,f'{mat.iloc[i,j]:+.2f}',ha='center',va='center',fontsize=6)
    a.axvline(1,color=INK,lw=.5);a.axvline(5,color=INK,lw=.5)
    b=axmm(fig,x+w-22,y,20,h)
    b.barh(np.arange(9)+.5,-100*dd.negative/dd.n_model,color=EFFECT_NEG,height=.7)
    b.barh(np.arange(9)+.5,100*dd.positive/dd.n_model,color=EFFECT_POS,height=.7)
    # Label outward bar ends; percentages share the existing (%) axis unit.
    for i,row in enumerate(dd.itertuples()):
        for sign,count,direction in [(-1,row.negative,'negative'),(1,row.positive,'positive')]:
            pct=100*count/row.n_model
            b.annotate(f'{pct:.1f}',(sign*pct,i+.5),xytext=(sign*2,0),
                       textcoords='offset points',ha='right' if sign<0 else 'left',
                       va='center',fontsize=6,color=INK,annotation_clip=False,
                       clip_on=False,gid=f'E_support_{row.Index}_{direction}')
    b.axvline(0,color=INK,lw=.5);b.set_ylim(9,0);b.set_xlim(-85,85);b.set_yticks([]);b.set_xticks([-80,0,80],['80','0','80']);b.tick_params(labelsize=6)
    b.spines[['top','right','left']].set_visible(False)
    return a,b

def go_slot(fig):
    d=read('go/main_terms.tsv');terms=d.GO_acc.drop_duplicates().tolist()
    assert d.term_type.eq('P').all(), 'Main GO panel is BP only'
    a=axmm(fig,60,173,29,40);norm=Normalize(-np.log10(.05),8)
    # Classical dot-plot grid: every module/term pair sits on an intersection.
    for xx in range(9):a.axvline(xx,color='#D9E0E5',lw=.35,zorder=0)
    for yy in range(len(terms)):a.axhline(yy,color='#E3E8EC',lw=.3,zorder=0)
    for j,t in enumerate(terms):
        for i,m in enumerate(MODS):
            q=d[(d.GO_acc==t)&(d.module==m)]
            if len(q) and q.iloc[0].FDR<.05:
                r=q.iloc[0];a.scatter(i,j,s=8+.6*r.queryitem,c=[plt.get_cmap('YlGnBu')(norm(-np.log10(r.FDR)))],ec=INK,lw=.2,zorder=3)
    dd=d.drop_duplicates('GO_acc').set_index('GO_acc').loc[terms]
    labels=dd.display_label.tolist()
    a.set_xticks(range(9),[m[3:] for m in MODS],rotation=90,fontsize=6);a.xaxis.tick_top()
    a.set_yticks(range(len(terms)),labels,fontsize=6)
    a.set_xlim(-.5,8.5);a.set_ylim(len(terms)-.5,-.5);a.spines[:].set_visible(False);a.tick_params(length=0,pad=2)
    for i,m in enumerate(MODS):a.get_xticklabels()[i].set_color(MC[m])
    colorbar(fig,42.25,217,COLORBAR_W,1.3,plt.get_cmap('YlGnBu'),(-np.log10(.05),8),[2,5,8],'-log10 BY FDR (8+)')
    lg=axmm(fig,65,216,24,6);lg.set_xlim(0,29);lg.set_ylim(0,6);lg.axis('off')
    for x,n in [(4,3),(13,10),(23,30)]:
        lg.scatter(x,4,s=8+.6*n,color='#89AFBD',ec=INK,lw=.2);lg.text(x,1,str(n),ha='center',va='center',fontsize=6)
    text(fig,77,224,'GO hits',fontsize=6,ha='center')

def build():
    fig=page()
    for s,x,y in [('A',15,15),('B',95,15),('C',15,66),('D',15,164),('E',15,232),('F',94,164)]:letter(fig,x,y,s)
    pca(fig,(26,22,57,31));design(fig);main_fate(fig);go_slot(fig)
    module_effects(fig,(13,240,77,29),False)
    text(fig,72,235,'-',ha='center',fontsize=7,color=EFFECT_NEG);text(fig,85,235,'+',ha='center',fontsize=7,color=EFFECT_POS)
    colorbar(fig,39.25,274,COLORBAR_W,1.3,DIVERGE,(-1,1),[-1,0,1],'Median posterior effect')
    text(fig,78,277,'Late support\n(%)',ha='center',fontsize=6.1)
    expression_panel(fig,(94,167,100,113),'phosphate',False)
    text(fig,105,282,'N: noncore   MO: outside WT dynamic input',fontsize=6.1)
    with output('Figure1_main_A4.pdf') as pdf:commit(pdf,fig,'Figure1 fragments C9; WT core membership >= 0.4')

if __name__=='__main__':
    build()
    (PACKAGE_ROOT/'metadata/Figure1_font_artists.json').write_text(json.dumps(TEXT_AUDIT,indent=2),encoding='utf-8')
