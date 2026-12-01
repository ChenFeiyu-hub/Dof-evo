from plotenv import plot_data, plot_output, register_faces
"""Render S14 and S15 as editable A4 vector PDFs using the prepared release tables."""
import argparse
import json
import os
from pathlib import Path

import pandas as pd
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

ROOT=plot_data()
S14 = 'Supplementary_Figure_S14_phosphate_anchor_network_stability.pdf'
S15 = 'Supplementary_Figure_S15_phosphate_prior_response_scope.pdf'
INK, SUB, LIGHT = '#243746', '#4E626C', '#D6DEDF'
NEG, ZERO, POS = '#BE7097', '#FAFAF8', '#4B9D98'
DOF, PSR, SHARED = '#A33E70', '#B48C42', '#7C6B9C'
BGI = {'B':'#7A6A9B', 'GL':'#6D8794', 'IL':'#B8864B'}
PROJECT = {'dof':DOF, 'psr1':PSR, 'both':SHARED}
FOCAL = ['CrDOF','CrPSR1','CrPTC1','CrPTB7','CrPTB2','CrPHO1']
BLACK, UNTEST = '#19313D', '#D9DDDF'
FONT = {'normal':'Arial', 'bold':'Arial-Bold', 'italic':'Arial-Italic', 'bi':'Arial-BoldItalic'}


def fonts(folder):
    register_faces(folder, FONT.values())

def blend(left, right, fraction):
    rgb = lambda c: [int(c[i:i+2],16) for i in (1,3,5)]
    return '#' + ''.join(f'{round(a+(b-a)*fraction):02X}' for a,b in zip(rgb(left),rgb(right)))


class Page:
    """All positions in millimetres from the upper left of the final A4 page."""
    def __init__(self, target, title):
        self.c = canvas.Canvas(str(target),pagesize=A4,pageCompression=1,invariant=1,initialFontName=FONT['normal'],lang='en')
        self.c.setTitle(title); self.c.setAuthor('CrDOF transcriptome study')

    def label(self, x, y, s, size=8, face='normal', color=INK, align='left'):
        if size < 6: raise ValueError('Publication text must be at least 6 pt')
        c = self.c; c.setFillColor(colors.HexColor(color)); c.setFont(FONT[face],size)
        fn = {'left':c.drawString,'center':c.drawCentredString,'right':c.drawRightString}[align]
        # Arial baseline adjusted to optically centre each label vertically.
        fn(x*mm,A4[1]-y*mm-size*.335,str(s))

    def line(self, x1,y1,x2,y2, color=LIGHT, width=.48, dash=None):
        c=self.c; c.saveState(); c.setStrokeColor(colors.HexColor(color)); c.setLineWidth(width)
        if dash: c.setDash(dash)
        c.line(x1*mm,A4[1]-y1*mm,x2*mm,A4[1]-y2*mm); c.restoreState()

    def rect(self, x,y,w,h, fill, stroke=None, width=.32):
        c=self.c; c.setFillColor(colors.HexColor(fill))
        if stroke:
            c.setStrokeColor(colors.HexColor(stroke)); c.setLineWidth(width)
        c.rect(x*mm,A4[1]-(y+h)*mm,w*mm,h*mm,stroke=int(bool(stroke)),fill=1)

    def disk(self,x,y,r,fill=None,stroke=None,width=.8):
        c=self.c
        if fill: c.setFillColor(colors.HexColor(fill))
        if stroke: c.setStrokeColor(colors.HexColor(stroke)); c.setLineWidth(width)
        c.circle(x*mm,A4[1]-y*mm,r*mm,fill=int(bool(fill)),stroke=int(bool(stroke)))

    def diamond(self,x,y,r,fill,stroke):
        c=self.c; c.setFillColor(colors.HexColor(fill)); c.setStrokeColor(colors.HexColor(stroke)); c.setLineWidth(.9)
        a=c.beginPath(); a.moveTo(x*mm,A4[1]-(y-r)*mm); a.lineTo((x+r)*mm,A4[1]-y*mm)
        a.lineTo(x*mm,A4[1]-(y+r)*mm); a.lineTo((x-r)*mm,A4[1]-y*mm); a.close()
        c.drawPath(a,stroke=1,fill=1)

    def panel(self, letter, y, title):
        self.label(16.1,y,letter,10.6,'bold'); self.label(23.6,y,title,9.2,'bold')

    def title(self, number, title):
        self.label(16.1,18.2,number,10.8,'bold'); self.label(28.2,18.2,title,10.8,'bold')

    def end(self):
        self.c.showPage(); self.c.save()


def project_label(p, x, y, project, size=8.2, contrast=False):
    if project=='both':
        p.label(x,y,'Both projects',size,'bold',INK,'center'); return
    parent,mutant=('WT','Crdof') if project=='dof' else ('C30','Crpsr1')
    if contrast:
        parts=[(mutant,'italic',PROJECT[project]),(' vs '+parent,'normal',INK)]
    else:
        parts=[(parent+' + ','normal',INK),(mutant,'italic',PROJECT[project])]
    widths=[pdfmetrics.stringWidth(value,FONT[face],size)/mm for value,face,col in parts]
    left=x-sum(widths)/2
    for (value,face,col),width in zip(parts,widths):
        p.label(left,y,value,size,face,col);left+=width


def network_counts(p,data,info):
    p.panel('A',31,'Selection of anchor-associated gene pairs')
    for x,value,label in [(16.7,f"{info['eligible_anchors']} / {info['registered_anchors']}",'Eligible / fixed anchors'),
            (60.8,f"{info['eligible_genes']:,}",'Eligible genes'),(104.7,f"{info['screened_pairs']:,}",'Pairs screened'),
            (151.3,f"{info['candidate_pairs']:,}",'Pairs entering stability tests')]:
        p.label(x,41.6,value,11,'bold'); p.label(x,47.3,label,7.05,color=SUB)
    p.line(16.6,52.8,193.1,52.8)
    p.label(16.7,58.1,'Edge set',7.1,'bold'); p.label(66.8,58.1,'Total',7.1,'bold',align='right')
    p.label(78,58.1,'Composition within each edge set',7.1,'bold')
    d=pd.read_csv(data/'S14_edge_counts.tsv',sep='\t').set_index('stage')
    for stage,yy,title in [('qualifying',65.5,'All qualifying'),('displayed',76.0,'Shown in Fig. 3A')]:
        row=d.loc[stage]; total=row['total']; p.label(16.7,yy,title,8.1); p.label(66.8,yy,f'{total:,}',8.15,'bold',align='right')
        xx=78.0; w=115.0
        for name,col in [('dof_experiment',DOF),('shared',SHARED),('psr1_experiment',PSR)]:
            count=int(row[name]); span=w*count/total
            p.rect(xx,yy-3.2,span,6.4,blend('#FFFFFF',col,.45)); p.label(xx+span/2,yy,f'{count:,}',7.35,'bold',BLACK,'center')
            xx+=span
            if xx<192.97:p.line(xx,yy-3.2,xx,yy+3.2,'#FFFFFF',.64)
    for x,col,title in [(78,DOF,'DOF project only'),(119.3,SHARED,'Both projects'),(153,PSR,'PSR1 project only')]:
        p.rect(x,84.9,2.8,2.8,blend('#FFFFFF',col,.45));p.label(x+4.2,86.3,title,7.1,color=SUB)


def stability_plot(p,data):
    shared=pd.read_csv(data/'S14_shared_pairs.tsv.gz',sep='\t')
    q=pd.read_csv(data/'S14_shared_distribution.tsv',sep='\t').set_index(['project','metric'])
    focal=pd.read_csv(data/'S14_six_genes_all_pairs.tsv',sep='\t')
    pair=focal[focal[['source_label','target_label']].isin(['CrPTB2','CrPHO1']).all(axis=1)].set_index('project')
    p.panel('B',99.3,f"Dependence on time for the {len(shared):,} shared associations")
    for proj,x0 in [('dof',29.3),('psr1',117.4)]:
        w=69.4; top=114.6; h=45.8; xlo=.694; xhi=1.006; ylo=-1.02; yhi=1.02
        xx=lambda v:x0+(v-xlo)*w/(xhi-xlo)
        yy=lambda v:top+(yhi-v)*h/(yhi-ylo)
        project_label(p,x0+w/2,108.0,proj,8.75)
        for v in [-1,-.5,0,.5,1]:
            if v==0:p.line(x0,yy(v),x0+w,yy(v),'#B8C3C5',.48,[2,2])
            else:p.line(x0,yy(v),x0+w,yy(v),'#E3E8E8',.34)
            p.line(x0-.8,yy(v),x0,yy(v),SUB,.43)
            p.label(x0-1.8,yy(v),f'{v:g}',7.0,color=SUB,align='right')
        p.line(x0,top,x0,top+h,SUB);p.line(x0,top+h,x0+w,top+h,SUB)
        p.line(xx(.7),yy(.7),xx(1),yy(1),'#859499',.65,[3,2])
        for v in [.7,.8,.9,1]:
            p.line(xx(v),top+h,xx(v),top+h+.9,SUB,.43);p.label(xx(v),top+h+3.3,f'{v:.1f}',7.1,color=SUB,align='center')
        c=p.c;c.saveState();c.setFillColor(colors.HexColor(PROJECT[proj]));c.setFillAlpha(.52)
        for before,after in shared[[proj+'_r',proj+'_within_cell_r']].itertuples(index=False,name=None):
            if not (.7<=before<=1 and -1<=after<=1):raise ValueError('A pair lies outside plot axes')
            c.circle(xx(before)*mm,A4[1]-yy(after)*mm,.79,stroke=0,fill=1)
        c.restoreState()
        p.diamond(xx(pair.at[proj,'r']),yy(pair.at[proj,'within_cell_r']),1.35,'#FFFFFF',BLACK)
        before=q.loc[(proj,'r'),'median'];after=q.loc[(proj,'within_cell_r'),'median']
        p.label(x0+w/2,175.4,f'Medians  {before:.3f}  →  {after:.3f}',7.65,'bold',INK,'center')
    c=p.c;c.saveState();c.translate(17.5*mm,A4[1]-(114.6+45.8/2)*mm);c.rotate(90)
    c.setFont(FONT['normal'],7.55);c.setFillColor(colors.HexColor(INK));c.drawCentredString(0,0,'Genotype × time means removed (r)');c.restoreState()
    p.label(106.6,169.0,'Genotype means removed (r)',7.65,align='center')
    p.diamond(53.6,183.3,1.12,'#FFFFFF',BLACK);p.label(56.0,183.3,'CrPTB2–CrPHO1',7.2,'italic')
    p.line(112,183.3,118,183.3,'#859499',.67,[3,2]);p.label(120,183.3,'Equal correlations',7.2,color=SUB)


def screen_symbol(p,x,y,state):
    if state=='passed':p.disk(x,y,.70,BLACK)
    elif state=='tested_not_passed':p.disk(x,y,.68,None,BLACK,.63)
    elif state=='not_screened':
        p.line(x-.54,y-.54,x+.54,y+.54,SUB,.58);p.line(x-.54,y+.54,x+.54,y-.54,SUB,.58)
    else:raise ValueError(state)


def focal_matrix(p,data):
    p.panel('C',196.2,'Pairwise correlations among six focal genes')
    d=pd.read_csv(data/'S14_six_genes_all_pairs.tsv',sep='\t'); pairs={}
    for a in d.itertuples(index=False):pairs[(frozenset([a.source_label,a.target_label]),a.project)]=a
    x0=38.5; y0=209.6; w=14.85; h=10.5
    for j,label in enumerate(FOCAL):p.label(x0+(j+.5)*w,205.4,label,7.45,'italic',align='center')
    for i,label in enumerate(FOCAL):
        p.label(x0-1.8,y0+(i+.5)*h,label,8.0,'italic',align='right')
        for j,other in enumerate(FOCAL):
            x=x0+j*w;y=y0+i*h
            if j==i:
                p.rect(x+.13,y+.13,w-.26,h-.26,'#F1F3F3');p.line(x+3.9,y+h-2.7,x+w-3.9,y+2.7,'#B6C2C4',.5);continue
            proj='dof' if j>i else 'psr1'; row=pairs[(frozenset([label,other]),proj)]
            col=blend(ZERO,NEG if row.r<0 else POS,abs(row.r));p.rect(x+.13,y+.13,w-.26,h-.26,col)
            screen_symbol(p,x+2.45,y+h/2,row.screen_state);p.label(x+w*.60,y+h/2,f'{row.r:.2f}',7.5,'normal',BLACK,'center')
    lx=138.1
    p.label(lx,209.5,'Project',7.7,'bold');p.label(lx,216.2,'Upper triangle',7.15,color=SUB);p.label(lx+29.8,216.2,'DOF',7.7,'bold',DOF)
    p.label(lx,221.7,'Lower triangle',7.15,color=SUB);p.label(lx+29.8,221.7,'PSR1',7.7,'bold',PSR)
    p.label(lx,232.2,'Stability test',7.7,'bold')
    for k,(st,label) in enumerate([('passed','Passed'),('tested_not_passed','Tested, did not pass'),('not_screened','Not tested')]):
        yy=238.7+k*5.45;screen_symbol(p,lx+1,yy,st);p.label(lx+4,yy,label,7.25)
    p.label(lx,260.6,'Pearson r',7.7,'bold');bar_w=48.0
    for i in range(120):
        t=(i+.5)/120; col=blend(ZERO,NEG if t<.5 else POS,abs(2*t-1));p.rect(lx+bar_w*i/120,264.1,bar_w/120+.012,2.6,col)
    for v,t in [('-1',0),('0',.5),('+1',1)]:p.label(lx+bar_w*t,270.1,v,7.1,color=SUB,align='center')


def s14(data,dest):
    info=json.loads((data/'analysis_scopes.json').read_text())['network']
    p=Page(dest/S14,'S14 | Stability and time dependence of phosphate-anchor coexpression');p.title('S14','Stability and time dependence of phosphate-anchor coexpression')
    network_counts(p,data,info);stability_plot(p,data);focal_matrix(p,data);p.end()


def scope_summary(p,data):
    p.panel('A',31,'Detected genes in the Figure 3 subset and the complete prior')
    df=pd.read_csv(data/'S15_scope_counts.tsv',sep='\t').set_index(['project','contrast','scope'])
    specs=[('dof',42.5),('psr1',94.4),('both',146.1)]
    max_count=int(df.detected.max())
    for project,x in specs:
        project_label(p,x+21.2,41.3,project,8.55,contrast=True);p.line(x+.3,44.8,x+42.2,44.8,PROJECT[project],.81)
        for k,(scope,short) in enumerate([('figure3','Fig. 3 (21)'),('all_prior','All (45)')]):
            cx=x+10.0+22.6*k;p.label(cx,49.3,short,7.0,color=SUB,align='center')
            for i,contrast in enumerate(BGI):
                y=57.6+9.0*i; val=df.loc[(project,contrast,scope)]
                p.label(cx,y,f'{val.detected} / {val.n_testable}',8.3,'bold' if project=='both' else 'normal',INK,'center')
                p.rect(cx-8,y+2.45,16,1.1,'#E9EDEE')
                if val.detected>0:p.rect(cx-8,y+2.45,16*val.detected/max_count,1.1,blend('#FFFFFF',PROJECT[project],.76))
    p.label(17.0,49.3,'Contrast',7.0,'bold')
    for i,contrast in enumerate(BGI):
        y=57.6+i*9.0;p.rect(16.8,y-1.65,.95,3.3,BGI[contrast]);p.label(19.2,y,contrast,8.5,'bold',BGI[contrast])
    p.label(16.9,85.0,'Labels give detected / testable genes. Bar length gives the detected count on a common scale.',7.45,color=SUB)


def state_cell(p,x,y,w,h,state):
    if state=='positive': bg=POS
    elif state=='negative':bg=NEG
    elif state=='unavailable':bg=UNTEST
    elif state=='not_detected':bg='#F2F4F3'
    else:raise ValueError(state)
    p.rect(x,y,w,h,bg)
    cx=x+w/2;cy=y+h/2
    if state in ['positive','negative']:
        p.line(cx-.74,cy,cx+.74,cy,BLACK,.8)
        if state=='positive':p.line(cx,cy-.74,cx,cy+.74,BLACK,.8)
    if state=='unavailable':
        p.line(cx-.9,cy+.96,cx+.9,cy-.96,'#687780',.62)


def prior_matrix(p,data):
    df=pd.read_csv(data/'S15_all45_gene_contrasts.tsv',sep='\t');p.panel('B',98.2,'Direction of genetic effects across all 45 phosphate-prior genes')
    pos={'figure3':16.7,'additional':108.1}; cw=8.25; gap=2.25
    for scope,title in [('figure3','Figure 3 subset'),('additional','Additional prior genes')]:
        x=pos[scope]; sub=df[df.scope.eq(scope)]; genes=sub[['gene','label','row','focal','self_locus']].drop_duplicates().sort_values('row')
        p.label(x,108.4,f'{title}  ({len(genes)})',8.7,'bold');p.line(x,112.0,x+85.1,112.0,LIGHT,.64)
        origin=x+32.3; p.label(origin-2.25,128.2,'Gene',7.05,'bold',align='right')
        index=sub.set_index(['gene','project','contrast'])
        for j,project in enumerate(('dof','psr1')):
            start=origin+j*(3*cw+gap)
            p.label(start+1.5*cw,118.0,'Crdof' if project=='dof' else 'Crpsr1',8.25,'italic',PROJECT[project],'center');p.line(start+.35,121.1,start+3*cw-.35,121.1,PROJECT[project],.85)
            for k,contrast in enumerate(BGI):
                cx=start+(k+.5)*cw;p.label(cx,126.1,contrast,7.35,'bold',BGI[contrast],'center');p.line(cx-cw*.39,128.6,cx+cw*.39,128.6,BGI[contrast],.63)
        for row in genes.itertuples(index=False):
            yy=133.2+(row.row-1)*5.3+(1.3 if row.self_locus else 0)
            if row.self_locus:p.line(x+1,yy-3.55,x+85.0,yy-3.55,'#B2BFC3',.58)
            p.label(origin-2.25,yy,row.label,8.1,'bi' if row.focal else 'italic',INK,'right')
            for j,project in enumerate(('dof','psr1')):
                for k,contrast in enumerate(BGI):
                    left=origin+j*(3*cw+gap)+k*cw+.22
                    state_cell(p,left,yy-2.19,cw-.44,4.38,index.at[(row.gene,project,contrast),'state'])
    p.line(16.7,261.3,193.3,261.3,LIGHT,.5)
    for x,state,name in [(17,'positive','Positive'),(52,'negative','Negative'),(87,'not_detected','Testable, not detected'),(150,'unavailable','Not testable')]:
        state_cell(p,x,267.6,5,3.9,state);p.label(x+6.8,269.55,name,7.5)
    p.label(17,277.4,'The 17 GL detections in the PSR1 project include CrPSR1 itself. CrVTCL2 has no matching annotation.',7.1,color=SUB)


def s15(data,dest):
    p=Page(dest/S15,'S15 | Mutant effects across the 45 curated phosphate-related genes');p.title('S15','Mutant effects across the 45 curated phosphate-related genes')
    scope_summary(p,data);prior_matrix(p,data);p.end()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data',type=Path,default=ROOT/'data')
    ap.add_argument('--out',type=Path,default=plot_output()/'output/pdf')
    ap.add_argument('--fonts',type=Path)
    ap.add_argument('--figure',required=True,choices=['S14','S15'])
    args=ap.parse_args()
    fonts(args.fonts)
    args.out.mkdir(parents=True,exist_ok=True)
    {'S14':s14, 'S15':s15}[args.figure](args.data,args.out)

if __name__=='__main__': main()
