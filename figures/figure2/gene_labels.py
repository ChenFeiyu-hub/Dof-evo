"""Display-only Chlamydomonas naming, reusable by later Figure 2/3 renderers.

Never call these helpers on join keys, gene-list IDs, or fitting inputs.
"""
import re

LOCUS_ID = re.compile(r'^Cre(?:\d+|Cp|Mt)\.g\d+(?:[.\w-]*)?$')
MUTANT_RE = re.compile(r'(?<![\w])(?:Crdof|crdof|dof|Crpsr1|crpsr1|psr1)(?![\w])')

def gene_label(symbol):
    """Prefix gene symbols with Cr, keeping existing Cr symbols/locus IDs."""
    s = str(symbol).strip()
    if not s or s.lower() in {'nan', 'na', 'none'}:
        return s
    if LOCUS_ID.fullmatch(s) or s.startswith('Cr'):
        return s
    return 'Cr' + s

def style_mutant_text(artist):
    """Italic Crdof/Crpsr1 in standalone and mixed text; gene keys unchanged."""
    s = artist.get_text()
    if not MUTANT_RE.search(s):
        return
    if s.strip() in {'Crdof','dof','crdof','psr1','crpsr1','Crpsr1'}:
        artist.set_text('Crdof'if s.strip()in{'Crdof','dof','crdof'}else'Crpsr1')
        artist.set_fontstyle('italic')
    else:
        # Leave existing math spans intact; safe to apply again during QA.
        parts=re.split(r'(\$[^$]*\$)',s)
        def replacement(m):
            lab='Crdof'if m.group(0)in{'Crdof','dof','crdof'}else'Crpsr1'
            return r'$\mathit{'+lab+r'}$'
        artist.set_text(''.join(p if p.startswith('$')else MUTANT_RE.sub(replacement,p)for p in parts))

def format_figure_mutants(fig):
    from matplotlib.text import Text
    from matplotlib.ticker import FuncFormatter
    # Axis formatters regenerate tick text on every draw. Update their output,
    # not only the transient Text artists, so renaming survives PDF rendering.
    def format_tick_string(s):
        parts=re.split(r'(\$[^$]*\$)',str(s))
        def repl(m):
            lab='Crdof'if m.group(0)in{'Crdof','dof','crdof'}else'Crpsr1'
            return r'$\mathit{'+lab+r'}$'
        return ''.join(part if part.startswith('$')else MUTANT_RE.sub(repl,part)for part in parts)
    for ax in fig.axes:
        for axis in [ax.xaxis,ax.yaxis]:
            for which in ['major','minor']:
                labels=getattr(axis,'get_'+which+'ticklabels')()
                if not any(MUTANT_RE.search(t.get_text())for t in labels):continue
                old=getattr(axis,'get_'+which+'_formatter')()
                new=FuncFormatter(lambda value,pos=None,formatter=old:format_tick_string(formatter(value,pos)))
                getattr(axis,'set_'+which+'_formatter')(new)
    for t in fig.findobj(Text):
        if t.get_visible() and t.get_text().strip():
            style_mutant_text(t)
