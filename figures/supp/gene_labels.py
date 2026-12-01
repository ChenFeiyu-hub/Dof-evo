from plotenv import plot_data, plot_output, plot_font
"""Display-only Chlamydomonas naming, reusable by later Figure 2/3 renderers.

Never call these helpers on join keys, gene-list IDs, or fitting inputs.
"""
import re

LOCUS_ID = re.compile(r'^Cre(?:\d+|Cp|Mt)\.g\d+(?:[.\w-]*)?$')
MUTANT_RE = re.compile(r'(?<![\w])(?:Crdof|crdof|dof)(?![\w])')

def gene_label(symbol):
    """Prefix gene symbols with Cr, keeping existing Cr symbols/locus IDs."""
    s = str(symbol).strip()
    if not s or s.lower() in {'nan', 'na', 'none'}:
        return s
    if LOCUS_ID.fullmatch(s) or s.startswith('Cr'):
        return s
    return 'Cr' + s

def style_mutant_text(artist):
    """Display-only italic Crdof; retain original data keys and gene symbols."""
    s = artist.get_text()
    if not MUTANT_RE.search(s):
        return
    # A second application must not add nested math delimiters.
    if r'\mathit{Crdof}' in s:
        return
    if s.strip() in {'dof', 'crdof', 'Crdof'}:
        artist.set_text('Crdof')
        artist.set_fontstyle('italic')
    else:
        artist.set_text(MUTANT_RE.sub(lambda m: r'$\mathit{Crdof}$', s))

def format_figure_mutants(fig):
    from matplotlib.text import Text
    for t in fig.findobj(Text):
        if t.get_visible() and t.get_text().strip():
            style_mutant_text(t)
