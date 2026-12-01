"""GFF parser and interval index reused from promoter FIMO 0.1.0.

Extended-context extraction uses context.extended_window, not the legacy
5-prime-window helper retained below for provenance.
"""
import bisect
import re
from collections import defaultdict
from urllib.parse import unquote
from .common import op, gene_id, revcomp


class IntervalIndex:
    def __init__(self, rows):
        self.rows = sorted(rows)
        self.starts = [x[0] for x in self.rows]
        self.maxends = []
        for x in self.rows:
            self.maxends.append(max(x[1], self.maxends[-1] if self.maxends else x[1]))

    def overlap(self, a, b):
        lo = bisect.bisect_right(self.maxends, a)
        hi = bisect.bisect_left(self.starts, b)
        return [x for x in self.rows[lo:hi] if x[1] > a]


def merge_intervals(rows):
    out = []
    for a, b in sorted(rows):
        if out and a <= out[-1][1]:
            out[-1] = (out[-1][0], max(b, out[-1][1]))
        else:
            out.append((a, b))
    return out


def parse_gff(path):
    genes, tx, children = {}, {}, defaultdict(list)
    cds = defaultdict(list)
    with op(path) as f:
        for line in f:
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.rstrip().split("\t")
            if len(cols) != 9:
                raise ValueError("GFF must have 9 columns")
            chrom, _, kind, start, end, _, strand, _, raw = cols
            attrs = {k: unquote(v) for k, v in (x.split("=", 1) for x in raw.split(";") if "=" in x)}
            a, b = int(start) - 1, int(end)
            if not 0 <= a < b:
                raise ValueError("Invalid GFF coordinates")
            if kind == "gene":
                g = gene_id(attrs["ID"])
                if g in genes or strand not in ("+", "-"):
                    raise ValueError("Duplicate gene or invalid strand: " + g)
                genes[g] = dict(gene=g, chrom=chrom, gene_start0=a, gene_end0=b, gene_strand=strand)
            elif kind in ("mRNA", "transcript"):
                tx[attrs["ID"]] = dict(gene=gene_id(attrs.get("Parent", "")), a=a, b=b,
                                     primary=attrs.get("longest") == "1", chrom=chrom, strand=strand)
            elif kind in ("exon", "CDS", "five_prime_UTR", "three_prime_UTR", "UTR"):
                for parent in attrs.get("Parent", "").split(","):
                    children[parent].append((a, b, kind))
                if kind == "CDS":
                    cds[chrom].append((a, b))
    by_gene = defaultdict(list)
    for tid, t in tx.items():
        by_gene[t["gene"]].append((tid, t))
    neighbors = defaultdict(list)
    features = {}
    for g, r in genes.items():
        neighbors[r["chrom"]].append((r["gene_start0"], r["gene_end0"], g))
        selected = sorted(by_gene[g], key=lambda x: (not x[1]["primary"], -(x[1]["b"]-x[1]["a"]), x[0]))
        tid = selected[0][0] if selected else ""
        r["primary_transcript"] = tid
        r["transcript_rule"] = ("longest_tag" if selected[0][1]["primary"] else "longest_annotated_fallback") if selected else "none"
        if selected and (selected[0][1]["chrom"] != r["chrom"] or selected[0][1]["strand"] != r["gene_strand"]):
            raise ValueError("Transcript and gene disagree: " + tid)
        pieces = list(children.get(tid, []))
        spans = merge_intervals([(a, b) for a, b, k in pieces if k == "exon"] or [(a, b) for a, b, k in pieces])
        pieces += [(x[1], y[0], "intron") for x, y in zip(spans, spans[1:]) if x[1] < y[0]]
        features[g] = pieces
    return genes, {c: IntervalIndex(merge_intervals(v)) for c, v in cds.items()}, {c: IntervalIndex(v) for c, v in neighbors.items()}, features


def extract_window(g, genome, upstream, downstream, mask=None):
    chromseq = genome[g["chrom"]]
    strand = g["gene_strand"]
    anchor = g["gene_start0"] if strand == "+" else g["gene_end0"]
    reqa, reqb = (anchor-upstream, anchor+downstream) if strand == "+" else (anchor-downstream, anchor+upstream)
    a, b = max(0, reqa), min(len(chromseq), reqb)
    if not a < b:
        raise ValueError("Empty gene window: " + g["gene"])
    seq = re.sub("[^ACGT]", "N", chromseq[a:b].upper())
    masked = 0
    if mask is not None:
        chars = list(seq)
        for x, y in mask.overlap(a, b):
            x, y = max(x, a), min(y, b)
            masked += y-x
            chars[x-a:y-a] = "N"*(y-x)
        seq = "".join(chars)
    if strand == "-":
        seq = revcomp(seq)
    rel = a-anchor if strand == "+" else anchor-b
    meta = dict(g, start0=a, end0=b, anchor0=anchor, relative_start=rel, relative_end=rel+len(seq),
                requested_upstream=upstream, requested_downstream=downstream,
                chromosome_clipped=(a != reqa or b != reqb), sequence_bp=len(seq),
                valid_ACGT_bp=sum(seq.count(x) for x in "ACGT"), masked_CDS_bp=masked)
    return meta, seq


def genomic_site(meta, start1, end1, strand):
    a, b = int(meta["start0"]), int(meta["end0"])
    if not 1 <= start1 <= end1 <= b-a or strand not in ("+", "-", "both"):
        raise ValueError("Invalid FIMO coordinates/strand")
    if meta["gene_strand"] == "+":
        x, y, gs = a+start1-1, a+end1, strand
    else:
        x, y = b-end1, b-start1+1
        gs = {"+": "-", "-": "+", "both": "both"}[strand]
    ra, rb = int(meta["relative_start"])+start1-1, int(meta["relative_start"])+end1
    zone = "upstream" if rb <= 0 else "downstream" if ra >= 0 else "crosses_gene_5prime"
    return dict(genomic_start0=x, genomic_end0=y, genomic_start1=x+1, genomic_end1=y,
                relative_start=ra, relative_end=rb, motif_genomic_strand=gs, region_zone=zone)


def feature_context(meta, coords, cds, neighbors, features):
    a, b = coords["genomic_start0"], coords["genomic_end0"]
    overlap = lambda x, y: min(y, b) > max(x, a)
    own = sorted({k for x, y, k in features.get(meta["gene"], []) if overlap(x, y) and k != "exon"})
    owncds = "CDS" in own
    allcds = bool(cds.get(meta["chrom"], IntervalIndex([])).overlap(a, b))
    other = [g for x, y, g in neighbors.get(meta["chrom"], IntervalIndex([])).overlap(a, b) if g != meta["gene"]]
    return dict(primary_transcript_feature=";".join(own) or "none_or_unannotated",
                own_primary_CDS_overlap=owncds, any_annotated_CDS_overlap=allcds,
                neighbor_gene_overlap=";".join(sorted(set(other))))
