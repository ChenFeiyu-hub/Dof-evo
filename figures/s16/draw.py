from plotenv import plot_data, plot_output, register_faces
"""Render the two supplementary figures from the independent plotting tables."""
import argparse
import csv
import os
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

ROOT=plot_data()
DATA=ROOT/'data'
OUT=plot_output()/'output/pdf'
S16='Supplementary_Figure_S16_candidate_effects_and_mashr_sensitivity.pdf'
S17='Supplementary_Figure_S17_extended_P1BS_context_and_coverage.pdf'
INK,SUB,LIGHT='#243746','#4E626C','#D3DDDF'
DOF,PSR,SHARED='#A33E70','#B48C42','#7C6B9C'
BASE,LATE='#7A6A9B','#B8864B'
WAAAG,P1BS='#315F9E','#C18A28'
CDS,UTR,WINDOW='#526D7B','#AFC8D4','#E3EFF6'
ALL,MASKED='#566F7B','#AC741F'
GREY='#61767E'
FONTS={'r':'Arial','b':'Arial-Bold','i':'Arial-Italic','bi':'Arial-BoldItalic'}
GENES=['CrPTC1','CrPTB7','CrPTB2','CrPHO1']
PROJECTS=['dof','psr1']
REGS=[('upstream_3_5kb','Upstream 3–5 kb'),('upstream_1_3kb','Upstream 1–3 kb'),
      ('upstream_0_1kb','Upstream 0–1 kb'),('five_prime_UTR','5′ UTR'),('intron','Intron'),
      ('CDS','CDS'),('three_prime_UTR','3′ UTR'),('genic_unclassified','Unclassified body'),
      ('downstream_0_1kb','Downstream 0–1 kb'),('downstream_1_3kb','Downstream 1–3 kb'),
      ('boundary_spanning','Crosses a boundary'),('full_context','All regions (union)')]
FILTERS=['all_contexts','no_CDS_no_neighbor_overlap']

def tables(name):
    with (DATA/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def number(x):return f'{x:g}'.replace('-','−')
def hx(s):return colors.HexColor(s)
def bandcol(c,f):
    return '#'+''.join(f'{round(255+(int(c[j:j+2],16)-255)*f):02X}' for j in [1,3,5])
def fonts(folder):
    register_faces(folder, FONTS.values())

def xpos(x,lo,hi,a,b): return a+(b-a)*(x-lo)/(hi-lo)

class Page:
    """Geometry is measured in mm from the top left; font size is in pt."""
    def __init__(self,name,title):
        self.c=canvas.Canvas(str(OUT/name),pagesize=A4,pageCompression=1,invariant=1,
                             initialFontName=FONTS['r'],lang='en')
        self.c.setTitle(title);self.c.setAuthor('CrDOF transcriptome study')
    def txt(self,x,y,s,size=8,face='r',color=INK,align='l'):
        if size<6:raise ValueError('Below 6 pt')
        c=self.c; c.setFillColor(hx(color));c.setFont(FONTS[face],size)
        {'l':c.drawString,'c':c.drawCentredString,'r':c.drawRightString}[align](
            x*mm,A4[1]-y*mm-.335*size,str(s))
    def line(self,x1,y1,x2,y2,color=LIGHT,w=.5,dash=()):
        c=self.c;c.saveState();c.setStrokeColor(hx(color));c.setLineWidth(w)
        if dash:c.setDash(dash)
        c.line(x1*mm,A4[1]-y1*mm,x2*mm,A4[1]-y2*mm);c.restoreState()
    def rect(self,x,y,w,h,fill):
        self.c.setFillColor(hx(fill))
        self.c.rect(x*mm,A4[1]-(y+h)*mm,w*mm,h*mm,fill=1,stroke=0)
    def dot(self,x,y,r,col,fill='#FFFFFF',lw=.85):
        c=self.c;c.setFillColor(hx(fill));c.setStrokeColor(hx(col));c.setLineWidth(lw)
        c.circle(x*mm,A4[1]-y*mm,r*mm,stroke=1,fill=1)
    def diamond(self,x,y,r,col,fill=None,lw=.7):
        c=self.c;c.setStrokeColor(hx(col));c.setFillColor(hx(fill or col));c.setLineWidth(lw)
        u=c.beginPath()
        for i,(a,b) in enumerate([(x,y-r),(x+r,y),(x,y+r),(x-r,y)]):
            (u.moveTo if i==0 else u.lineTo)(a*mm,A4[1]-b*mm)
        u.close();c.drawPath(u,fill=1,stroke=1)
    def cross(self,x,y,r,col,lw=.83):
        self.line(x-r,y-r,x+r,y+r,col,lw);self.line(x-r,y+r,x+r,y-r,col,lw)
    def interval(self,x1,x2,m,y,col,fitted):
        self.line(x1,y,x2,y,col,1.05 if fitted else .79)
        for x in [x1,x2]:self.line(x,y-.72,x,y+.72,col,.77 if fitted else .58)
        if fitted:self.diamond(m,y,1.03,col)
        else:self.dot(m,y,.80,col)
    def title(self,n,t):self.txt(16.1,18.2,n,10.8,'b');self.txt(28.2,18.2,t,10.8,'b')
    def panel(self,n,y,t):self.txt(16.1,y,n,10.6,'b');self.txt(23.6,y,t,9.2,'b')
    def end(self):self.c.showPage();self.c.save()

def project(p,x,y,proj):
    g,wt,col=('Crdof','WT',DOF) if proj=='dof' else ('Crpsr1','C30',PSR)
    size=8.6
    bits=[(g,'i',col),(' vs '+wt,'r',INK)]
    widths=[pdfmetrics.stringWidth(s,FONTS[f],size)/mm for s,f,_ in bits]
    left=x-sum(widths)/2
    for (s,f,col),w in zip(bits,widths):
        p.txt(left,y,s,size,f,col);left+=w

def typeset(p,x,y,pieces,center=False):
    """Render the 2 in log base 2 at a lowered baseline using real Arial digits."""
    widths=[pdfmetrics.stringWidth(s,FONTS['r'],size)/mm for s,size,dy in pieces]
    x=x-sum(widths)/2 if center else x
    for (s,size,dy),w in zip(pieces,widths):
        p.txt(x,y+dy,s,size);x+=w

def draw16():
    p=Page(S16,'Four phosphate candidates: genetic effects and posterior sensitivity')
    p.title('S16','Genetic effects and posterior support for four phosphate candidates')
    p.panel('A',31,'Baseline and late effects before and after shrinkage')
    p.interval(17,25,21,40.6,GREY,False)
    p.txt(27.7,40.6,'DESeq2 estimate and 95% Wald CI',7.65)
    p.interval(103.1,111.1,107.1,40.6,INK,True)
    p.txt(113.8,40.6,'mashr mean and 95% credible interval',7.65)
    rows=tables('S16A_selected_intervals.tsv')
    lookup={(r['label'],r['project']):r for r in rows}
    for contrast,head,names,lo,hi,ticks,ytop,Y,axis,title,col in [
        ('B',53,GENES[:2],-3,1,[-3,-2,-1,0,1],69,[76,92],101,'B    Baseline mutant–parent difference (0 h)',BASE),
        ('IL',118.8,GENES[2:],-11,1,[-10,-8,-6,-4,-2,0],134.8,[141.8,157.8],166.8,'Late I    Change in the mutant–parent difference (12 and 24 h vs 0 h)',LATE)]:
        p.line(16.5,head-2.5,16.5,head+2.5,col,2.05);p.txt(19.8,head,title,8.7,'b')
        for k,proj in enumerate(PROJECTS):
            left,right=[(48.5,111.5),(129.1,192.1)][k]
            xx=lambda v:xpos(v,lo,hi,left,right)
            project(p,(left+right)/2,head+9.2,proj)
            for tick in ticks:
                x=xx(tick)
                p.line(x,ytop-1.1,x,axis,'#A8B6BC' if tick==0 else '#E2E8E9',.66 if tick==0 else .43,(2.4,1.5) if tick==0 else ())
                p.line(x,axis,x,axis+1,SUB,.5)
                p.txt(x,axis+3.95,number(tick),7.2,'r',SUB,'c')
            p.line(left,axis,right,axis,'#84969D',.55)
            for g,y in zip(names,Y):
                if k==0:p.txt(16.75,y,g,8.75,'i')
                r=lookup[g,proj]
                assert r['contrast']==contrast
                for fitted,d,keys in [(False,-2.1,['wald_lo','wald_hi','unshrunk_log2']),(True,2.1,['q025','q975','posterior_mean'])]:
                    vals=[float(r[v]) for v in keys]
                    if not all(lo<=v<=hi for v in vals):raise ValueError('Truncated forest interval')
                    col2=(DOF if proj=='dof' else PSR) if fitted else GREY
                    p.interval(*(xx(v) for v in vals),y+d,col2,fitted)
    typeset(p,120,178,[('Genetic effect (log',8.1,0),('2',7,.68),(' scale)',8.1,0)],center=True)
    p.panel('B',193,'Late response shared by both mutants: sensitivity to the covariance prior')
    typeset(p,16.6,202.7,[('Sign: both late I effects < 0.     Size: both late I effects < −log',7.8,0),
                          ('2',7,.65),('(1.5), approximately −0.585.',7.8,0)])
    joint={(r['label'],r['criterion'],r['variant']):float(r['joint_probability'])
           for r in tables('S16B_joint_probabilities.tsv')}
    left,right=74.0,145.8
    xx=lambda v:xpos(v,.90,1,left,right)
    for x,txt in [(16.65,'Gene'),(42.6,'Criterion')]:p.txt(x,214.8,txt,7.75,'b')
    p.txt((left+right)/2,214.8,'Joint posterior probability',7.85,'b',INK,'c')
    p.dot(155.4,214.8,.75,GREY);p.txt(158,214.8,'Preset',7.8,'b')
    p.diamond(176.1,214.8,.9,SHARED);p.txt(178.7,214.8,'Adaptive',7.8,'b')
    p.line(16.7,219.4,193.2,219.4)
    for v in [.90,.925,.95,.975,1.0]:
        p.line(xx(v),222.5,xx(v),266.4,'#DFE6E6',.45)
    for gene,metric,y in [(GENES[2],'Sign',228.0),(GENES[2],'Size',239.0),
                          (GENES[3],'Sign',251.8),(GENES[3],'Size',262.8)]:
        if metric=='Sign':p.txt(16.65,y,gene,8.65,'i')
        p.txt(42.6,y,metric,8.15)
        a,b=joint[gene,metric,'canonical'],joint[gene,metric,'adaptive']
        p.line(xx(a),y-1.5,xx(b),y+1.5,'#96A4AA',.7)
        p.dot(xx(a),y-1.5,.85,GREY)
        p.diamond(xx(b),y+1.5,1,SHARED)
        p.txt(162.1,y,f'{a:.4f}',8.15,'r',INK,'c');p.txt(184.0,y,f'{b:.4f}',8.15,'b',INK,'c')
    p.line(16.7,245.2,193.2,245.2,'#E5EBED',.42)
    p.line(left,270,right,270,'#87969E',.55)
    for v in [.90,.925,.95,.975,1.0]:
        p.line(xx(v),270,xx(v),271,SUB,.5)
        p.txt(xx(v),274.1,f'{v:.3f}',7.1,'r',SUB,'c')
    p.end()

MAP_L,FIVE,THREE,FLANK_PER_KB=47.,94.5,162.3,9.5
MAP_R=THREE+3*FLANK_PER_KB
def base_x(relative,span):
    if relative<=0:return FIVE+relative*FLANK_PER_KB/1000
    if relative>=span:return THREE+(relative-span)*FLANK_PER_KB/1000
    return FIVE+(THREE-FIVE)*relative/span
def loc_text(sites):
    groups=[]
    for s in sites:
        r=s['region']
        region=('Upstream' if r.startswith('upstream') else 'Downstream' if r.startswith('downstream')
                else '3′ UTR' if r=='three_prime_UTR' else 'Intron '+s['intron_numbers'] if r=='intron' else r)
        if not groups or groups[-1][0]!=region:groups.append((region,[]))
        groups[-1][1].append(f"{int(s['relative_gene5_start0']):+,}".replace('-','−'))
    return '     ·     '.join(name+': '+', '.join(values) for name,values in groups)
def mark(p,x,y,cls):
    if cls=='no_overlap':p.diamond(x,y,1.10,P1BS)
    elif cls=='other_gene':p.diamond(x,y,1.10,'#A97626','#FFFFFF',.93)
    elif cls=='any_CDS':p.cross(x,y,1.0,'#50646E',1.0)
    else:raise ValueError(cls)
def spread(centres):
    groups=[]
    for i,x in enumerate(centres):
        if not groups or x-centres[groups[-1][-1]]>=3.05:groups.append([])
        groups[-1].append(i)
    result=list(centres)
    for ix in groups:
        if len(ix)>1:
            mid=sum(centres[i] for i in ix)/len(ix)
            for rank,i in enumerate(ix):result[i]=mid+3.0*(rank-(len(ix)-1)/2)
    return result

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fonts',type=Path,default=None)
    args=parser.parse_args();fonts(args.fonts);OUT.mkdir(parents=True,exist_ok=True)
    draw16()
    print(S16)
