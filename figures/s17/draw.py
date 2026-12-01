from plotenv import plot_data, plot_output, register_faces
"""Draw the 21 Figure 3C P1BS tracks as a single vector page."""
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
PDF='Supplementary_Figure_S17_P1BS_Figure3C_map.pdf'
INK,SUB,GRID='#243746','#4E626C','#D1DBDE'
GOLD,OPEN,CROSS='#C18A28','#A87624','#50646E'
CDS,UTR,WINDOW='#526D7B','#AEC9D6','#DFEDF6'
FACES={'r':'Arial','b':'Arial-Bold','i':'Arial-Italic','bi':'Arial-BoldItalic'}
MODULE=dict(zip([f'M{i:02d}' for i in range(1,10)],
    ['#617CA2','#6F9B83','#BF9251','#9981AF','#559BA6','#A5795C','#727F9E','#AE5579','#468F89']))
MODULE['MO']='#BBC5CC'
Y0,PITCH=45.9,10.38
LEFT,FIVE,THREE,SCALE=52.4,93.4,145.85,8.2
RIGHT=THREE+3*SCALE
COUNTS=[176.5,184.1,191.4]

def table(n):
    with (DATA/n).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def yes(x):return str(x).lower()=='true'
def mix(col,strength):
    return '#'+''.join(f'{round(255+(int(col[n:n+2],16)-255)*strength):02X}' for n in (1,3,5))
def register(folder):
    register_faces(folder, FACES.values())

def sx(v,span):
    if v<=0:return FIVE+v*SCALE/1000
    if v>=span:return THREE+(v-span)*SCALE/1000
    return FIVE+(THREE-FIVE)*v/span
def fan(xx):
    # The stem foot stays on the true coordinate; only closely spaced heads move.
    groups=[]
    for i,x in enumerate(xx):
        if not groups or x-xx[groups[-1][-1]]>=2.55:groups.append([])
        groups[-1].append(i)
    px=xx.copy()
    for it in groups:
        if len(it)>1:
            avg=sum(xx[k] for k in it)/len(it)
            for j,k in enumerate(it):px[k]=avg+(j-(len(it)-1)/2)*2.48
    return px
def signed(n):return f'{int(n):+,}'.replace('-','−')

class Page:
    def __init__(self,target):
        self.c=canvas.Canvas(str(target),pagesize=A4,pageCompression=1,invariant=1,
                             initialFontName=FACES['r'],lang='en')
        self.c.setAuthor('CrDOF transcriptome study')
        self.c.setTitle('S17 | P1BS sequence matches in the Figure 3C genes')
    def txt(self,x,y,s,size=8,face='r',color=INK,align='l'):
        if size<7:raise ValueError('Publication text below 7 pt')
        c=self.c;c.setFont(FACES[face],size);c.setFillColor(colors.HexColor(color))
        {'l':c.drawString,'r':c.drawRightString,'c':c.drawCentredString}[align](x*mm,A4[1]-y*mm-size*.335,str(s))
    def line(self,x1,y1,x2,y2,color=GRID,lw=.49,dash=()):
        c=self.c;c.saveState();c.setStrokeColor(colors.HexColor(color));c.setLineWidth(lw)
        if dash:c.setDash(dash)
        c.line(x1*mm,A4[1]-y1*mm,x2*mm,A4[1]-y2*mm);c.restoreState()
    def box(self,x,y,w,h,color):
        self.c.setFillColor(colors.HexColor(color));self.c.rect(x*mm,A4[1]-(y+h)*mm,w*mm,h*mm,fill=1,stroke=0)
    def diamond(self,x,y,r,col,fill=None,lw=.72):
        c=self.c;c.setStrokeColor(colors.HexColor(col));c.setFillColor(colors.HexColor(fill or col));c.setLineWidth(lw)
        path=c.beginPath()
        for i,(xp,yp) in enumerate([(x,y-r),(x+r,y),(x,y+r),(x-r,y)]):
            (path.moveTo if i==0 else path.lineTo)(xp*mm,A4[1]-yp*mm)
        path.close();c.drawPath(path,stroke=1,fill=1)
    def mark(self,x,y,kind,r=.85):
        if kind=='no_overlap':self.diamond(x,y,r,GOLD)
        elif kind=='other_gene':self.diamond(x,y,r,OPEN,'#FFFFFF',.78)
        elif kind=='any_CDS':
            self.line(x-r,y-r,x+r,y+r,CROSS,.83);self.line(x-r,y+r,x+r,y-r,CROSS,.83)
        else:raise ValueError(kind)

def coord_list(p,x,y,calls):
    for j,r in enumerate(calls):
        terms=[('  ·  ','r')] if j else []
        terms+=[(signed(r['relative_gene5_start0']),'b' if yes(r['within_previous_m1500_p200']) else 'r')]
        for word,face in terms:
            p.txt(x,y,word,7.08,face,INK if face=='b' else SUB)
            x+=pdfmetrics.stringWidth(word,FACES[face],7.08)/mm
    if x>RIGHT:raise ValueError('Coordinate text does not fit')

def map_page(p):
    tracks=table('S17_21_genes.tsv');hh=table('S17_46_gene_site_records.tsv');parts=table('S17_gene_structure.tsv')
    p.txt(16.55,18.15,'S17',10.8,'b')
    p.txt(28.4,18.15,'P1BS (GNATATNC) sequence matches',10.8,'b')
    p.txt(37.5,29.0,'Gene',7.65,'b',align='r');p.txt(37.5,34.2,'Body span',7.05,'r',SUB,'r')
    p.txt(44.5,31.6,'Module',7.05,'b',align='c')
    for x,t in [((LEFT+FIVE)/2,'Upstream (kb)'),((FIVE+THREE)/2,'Gene body (scaled)'),((THREE+RIGHT)/2,'Downstream (kb)')]:
        p.txt(x,29.0,t,7.45,'b',align='c')
    p.txt(184,29.0,'P1BS counts',7.5,'b',align='c')
    for x,t in zip(COUNTS,['Near','All','Kept']):p.txt(x,34.2,t,7,'r',SUB,'c')
    for x,t in [(LEFT,'−5'),(FIVE-3*SCALE,'−3'),(FIVE-SCALE,'−1'),(FIVE,'5′'),(THREE,'3′'),
                (THREE+SCALE,'+1'),(RIGHT,'+3')]:
        p.txt(x,34.6,t,7.1,'r',SUB,'c');p.line(x,37.1,x,38.1,'#78909C',.54)
    p.line(LEFT,38.1,RIGHT,38.1,'#92A5AD',.55)
    # Bold corresponds only to the four original candidates; ordering is the original main-figure order.
    cutoff=Y0+3*PITCH+5.5
    p.box(16.4,Y0-4.35,176.9,cutoff-(Y0-4.35),'#F2F6F7')
    p.line(16.4,cutoff,193.3,cutoff,'#C9D6D9',.5)
    for x in [FIVE,THREE]:
        p.line(x,38.8,x,Y0+20*PITCH+3.3,'#C8D4D8',.4,(1.45,1.65))
    for i,r in enumerate(tracks):
        y=Y0+i*PITCH;g=r['gene'];span=int(r['annotated_body_bp']);lab=r['label']
        p.txt(37.5,y-.65,lab,7.95,'bi' if yes(r['focal']) else 'i',align='r')
        p.txt(37.5,y+2.55,f'{span:,} bp',7.0,'r',SUB,'r')
        chip=MODULE[r['mfuzz_module']];noncore=r['membership_class']=='noncore'
        p.box(40.0,y-2.0,9.2,3.85,mix(chip,.15 if noncore else .30))
        p.box(40.0,y-2.0,.65,3.85,mix(chip,.58) if noncore else chip)
        p.txt(44.85,y-.03,r['display_module'],7.15,'r',INK,'c')
        p.box(sx(-1500,span),y-3.55,sx(200,span)-sx(-1500,span),4.64,WINDOW)
        p.line(LEFT,y,RIGHT,y,'#A7B8BF',.72);p.line(FIVE,y,THREE,y,CDS,.79)
        for seg in parts:
            if seg['gene']!=g:continue
            kind=seg['region']
            if kind not in ['CDS','five_prime_UTR','three_prime_UTR','UTR_unspecified','exon_unclassified']:continue
            l=sx(int(seg['relative_start0']),span);ri=sx(int(seg['relative_end0']),span)
            h=1.65 if kind=='CDS' else 1.04
            p.box(l,y-h/2,ri-l,h,CDS if kind=='CDS' else UTR)
        calls=[h for h in hh if h['gene']==g]
        xbase=[sx((int(a['relative_gene5_start0'])+int(a['relative_gene5_end0']))/2,span) for a in calls]
        for site,x,off in zip(calls,xbase,fan(xbase)):
            kind=site['display_class'];cc=CROSS if kind=='any_CDS' else '#9F7A3E'
            p.line(x,y-.17,off,y-2.72,cc,.59)
            p.mark(off,y-2.72,kind)
        coord_list(p,LEFT,y+2.65,calls)
        for x,k in zip(COUNTS,['near_sites','extended_sites','retained_sites']):
            n=int(r[k])
            p.txt(x,y-.1,n,7.9,'b' if k=='near_sites' and n else 'r',INK if n else SUB,'c')
    p.line(16.55,260.4,193.25,260.4)
    y=266.3
    for x,k,s in [(17.6,'no_overlap','Kept (no CDS or other-gene overlap)'),(84.0,'other_gene','Other-gene overlap only'),(147.2,'any_CDS','Any CDS overlap')]:
        p.mark(x,y,k,1.0);p.txt(x+3.0,y,s,7.15)
    y=274.1
    p.box(16.7,y-1.15,4.2,2.3,WINDOW);p.txt(22.3,y,'Near (−1,500 to +200 bp)',7.2)
    p.box(81.2,y-.88,4.15,1.76,CDS);p.txt(87.0,y,'CDS',7.15)
    p.box(97.4,y-.6,4.15,1.2,UTR);p.txt(103.2,y,'UTR',7.15)
    p.txt(193.2,y,'Site start (bp from annotated 5′ end)',7.15,'r',SUB,'r')
    p.c.showPage()

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--fonts',type=Path,default=None)
    arg=ap.parse_args();register(arg.fonts)
    out=plot_output()/'output/pdf';out.mkdir(parents=True,exist_ok=True)
    p=Page(out/PDF);map_page(p);p.c.save();print(PDF)
if __name__=='__main__':main()
