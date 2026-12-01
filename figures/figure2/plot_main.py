"""Render revised Figure 2 A-D; frozen inputs, no fitting or new testing."""
import json
from matplotlib.backends.backend_pdf import PdfPages
import style as S
import main_panels as M

def build():
    f=S.page()
    M.panel_A(f);M.composition(f);M.gene_heat(f);M.candidates(f)
    return f

def main():
    f=build()
    out=S.PACKAGE_ROOT/'output/pdf/Figure2.pdf'
    with PdfPages(out,metadata={'Title':'Figure 2: baseline and temporal links between Crdof and Crpsr1'})as pdf:
        S.commit(pdf,f,'Figure 2 main A-D')
    for filename,payload in [('Figure2_font_artists.json',S.TEXT_AUDIT),('Figure2_plotted_data.json',M.AUDIT)]:
        (S.PACKAGE_ROOT/'metadata'/filename).write_text(json.dumps(payload,indent=2),encoding='utf-8')
    print(out)

if __name__=='__main__':main()
