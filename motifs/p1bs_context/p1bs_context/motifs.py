"""Fixed consensus models and exact-pattern audit; no de-novo discovery."""
import math
import re
from collections import Counter
from pathlib import Path
from .common import BASES, revcomp

CONSENSUS = {"P1BS": "GNATATNC"}
ALLOWED = {**{b:b for b in BASES}, "N":"ACGT"}
REGEX = {"P1BS": r"G[ACGT]ATAT[ACGT]C"}


def exact_sites(seq):
    for motif, regex in REGEX.items():
        for m in re.finditer("(?=(" + regex + "))", seq):
            word = m.group(1)
            yield dict(motif_id=motif, start1=m.start()+1, stop1=m.start()+len(word),
                       strand_relative_to_gene='both', word_gene_orientation=word,
                       matched_sequence=word)


def is_exact(motif, word):
    return motif in REGEX and re.fullmatch(REGEX[motif], word) is not None


def symmetric_background(counts, pseudo=0.5):
    counts = Counter(counts)
    total = sum(counts[b] for b in BASES) + 4*pseudo
    if total <= 4*pseudo:
        raise ValueError("Background has no canonical nucleotides")
    at = (counts["A"]+counts["T"]+2*pseudo)/(2*total)
    cg = (counts["C"]+counts["G"]+2*pseudo)/(2*total)
    return dict(A=at, C=cg, G=cg, T=at)


def consensus_pwm(pattern, bg, smoothing=0.01):
    # Synthetic model, not observed binding frequencies. N is score-neutral.
    rows = []
    for char in pattern:
        allowed = ALLOWED[char]
        denom = sum(bg[b] for b in allowed)
        rows.append([(1-smoothing)*bg[b]/denom + smoothing*bg[b] if b in allowed else smoothing*bg[b] for b in BASES])
    return rows


def write_meme(path, models, bg):
    lines = ["MEME version 4", "", "ALPHABET= ACGT", "", "strands: + -", "",
             "Background letter frequencies", " ".join(f"{b} {bg[b]:.12g}" for b in BASES), ""]
    for ident, rows, alt in models:
        lines += ["MOTIF " + ident + " " + alt,
                  f"letter-probability matrix: alength= 4 w= {len(rows)} nsites= 1"]
        lines += [" ".join(f"{x:.12g}" for x in row) for row in rows]
        lines += [""]
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text("\n".join(lines) + "\n", encoding="ascii")


def write_background(path, bg):
    Path(path).write_text("# Symmetric order-0 background; ambiguous bases excluded\n" +
                          "\n".join(f"{b} {bg[b]:.12g}" for b in BASES)+"\n", encoding="ascii")


def attainable_diagnostics(bg, p_display=0.05):
    out = []
    for name, pat in CONSENSUS.items():
        # Probability of a compatible word on one strand, not a FIMO q-value.
        prob = math.prod(sum(bg[b] for b in ALLOWED[c]) for c in pat)
        out.append(dict(motif_id=name, consensus=pat, width=len(pat),
                        exact_word_probability_one_strand=prob,
                        default_1e4_below_exact_word_probability=1e-4 < prob,
                        reporting_p_threshold=p_display, synthetic_model=True))
    return out
