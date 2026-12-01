"""Strand-aware extended gene contexts and exact, non-overlapping denominators.

All intervals use genomic 0-based half-open coordinates. Density denominators
are valid 8-mer START positions, not the length of concatenated introns.
"""
import re
from collections import defaultdict
from .common import revcomp
from .sequence import IntervalIndex, merge_intervals

WIDTH = 8
REGIONS = ('upstream_3_5kb', 'upstream_1_3kb', 'upstream_0_1kb',
           'five_prime_UTR', 'intron', 'CDS', 'three_prime_UTR',
           'UTR_unspecified', 'exon_unclassified', 'genic_unclassified',
           'downstream_0_1kb', 'downstream_1_3kb', 'boundary_spanning')
FILTERS = ('all_contexts', 'no_neighbor_overlap', 'no_CDS_no_neighbor_overlap')


def intersect(left, right):
    left, right = merge_intervals(left), merge_intervals(right)
    out, i, j = [], 0, 0
    while i < len(left) and j < len(right):
        a, b = max(left[i][0], right[j][0]), min(left[i][1], right[j][1])
        if a < b:
            out.append((a, b))
        if left[i][1] < right[j][1]:
            i += 1
        else:
            j += 1
    return out


def subtract(intervals, excluded):
    intervals, excluded = merge_intervals(intervals), merge_intervals(excluded)
    out, j = [], 0
    for a, b in intervals:
        while j < len(excluded) and excluded[j][1] <= a:
            j += 1
        k, pos = j, a
        while k < len(excluded) and excluded[k][0] < b:
            x, y = excluded[k]
            if pos < x:
                out.append((pos, min(x, b)))
            pos = max(pos, y)
            if pos >= b:
                break
            k += 1
        if pos < b:
            out.append((pos, b))
    return out


def length(intervals):
    return sum(b-a for a, b in intervals)


def valid_start_intervals(runs):
    return [(a, b-WIDTH+1) for a, b in runs if b-a >= WIDTH]


def acgt_runs(seq, offset=0):
    return [(offset+m.start(), offset+m.end()) for m in re.finditer('[ACGT]+', seq)]


def extended_window(gene, chromosome_length, upstream=5000, downstream=3000):
    a, b = gene['gene_start0'], gene['gene_end0']
    if gene['gene_strand'] == '+':
        left, right, five, three = a-upstream, b+downstream, a, b
    else:
        left, right, five, three = a-downstream, b+upstream, b, a
    return dict(gene, window_start0=max(0, left), window_end0=min(chromosome_length, right),
                gene5prime_boundary0=five, gene3prime_boundary0=three,
                gene_span_bp=b-a, upstream_bp_requested=upstream, downstream_bp_requested=downstream,
                chromosome_clipped=left < 0 or right > chromosome_length)


def relative_interval(gene, a, b, anchor='gene5prime_boundary0'):
    origin = gene[anchor]
    return (a-origin, b-origin) if gene['gene_strand'] == '+' else (origin-b, origin-a)


def absolute_interval(gene, a, b):
    origin = gene['gene5prime_boundary0']
    return (origin+a, origin+b) if gene['gene_strand'] == '+' else (origin-b, origin-a)


def partition(gene, features):
    """Every base has one region; adjacent exons never become fake sequence."""
    wa, wb = gene['window_start0'], gene['window_end0']
    gs, ge = gene['gene_start0'], gene['gene_end0']
    size = ge-gs
    bounds = {wa, wb, gs, ge}
    for rel in (-3000, -1000, size+1000):
        x, _ = absolute_interval(gene, rel, rel)
        if wa < x < wb:
            bounds.add(x)
    for a, b, _ in features:
        bounds.update(x for x in (a, b) if gs < x < ge)
    points = sorted(bounds)
    out = []
    for a, b in zip(points, points[1:]):
        ra, rb = relative_interval(gene, a, b)
        if rb <= 0:
            label = 'upstream_0_1kb' if ra >= -1000 else 'upstream_1_3kb' if ra >= -3000 else 'upstream_3_5kb'
        elif ra >= size:
            label = 'downstream_0_1kb' if rb <= size+1000 else 'downstream_1_3kb'
        else:
            present = {k for x, y, k in features if x <= a and b <= y}
            label = next((k for k in ('CDS', 'five_prime_UTR', 'three_prime_UTR', 'UTR', 'intron', 'exon') if k in present), 'genic_unclassified')
            label = {'UTR':'UTR_unspecified', 'exon':'exon_unclassified'}.get(label, label)
        if out and out[-1][2] == label and out[-1][1] == a:
            out[-1] = (out[-1][0], b, label)
        else:
            out.append((a, b, label))
    assert length([(a, b) for a, b, _ in out]) == wb-wa
    return out


def blocked_intervals(ctx, rule):
    if rule == 'all_contexts':
        return []
    blocked = [(a, b) for a, b, g in ctx['neighbors'] if g != ctx['gene']]
    if rule == 'no_CDS_no_neighbor_overlap':
        blocked += [(a, b) for a, b in ctx['all_cds']]
    elif rule != 'no_neighbor_overlap':
        raise ValueError('Unknown filter: '+rule)
    return merge_intervals(blocked)


def denominators(meta, seq_genomic, ctx, rule):
    """Return per-region genomic start intervals and canonical base coverage."""
    runs = subtract(acgt_runs(seq_genomic, meta['window_start0']), blocked_intervals(ctx, rule))
    full = valid_start_intervals(runs)
    regions = {r:[] for r in REGIONS}
    for a, b, r in ctx['segments']:
        regions[r].append((a, b))
    starts, bases = {}, {}
    for r in REGIONS[:-1]:
        fragments = intersect(runs, regions[r])
        starts[r] = valid_start_intervals(fragments)
        bases[r] = length(fragments)
    starts['boundary_spanning'] = subtract(full, [v for rows in starts.values() for v in rows])
    bases['boundary_spanning'] = 'NA'
    starts['full_context'] = full
    bases['full_context'] = length(runs)
    assert sum(length(starts[r]) for r in REGIONS) == length(full)
    return starts, bases


def site_context(gene, a, b, word_forward, ctx):
    ra, rb = relative_interval(gene, a, b)
    da, db = relative_interval(gene, a, b, 'gene3prime_boundary0')
    overlapping = sorted({r for x, y, r in ctx['segments'] if x < b and y > a})
    complete = [r for x, y, r in ctx['segments'] if x <= a and b <= y]
    category = complete[0] if len(complete) == 1 else 'boundary_spanning'
    other = sorted({g for x, y, g in ctx['neighbors'] if g != gene['gene'] and x < b and y > a})
    all_cds = any(x < b and y > a for x, y in ctx['all_cds'])
    features = ctx['features']
    own_cds = any(x < b and y > a and k == 'CDS' for x, y, k in features)
    introns = sorted([(x, y) for x, y, k in features if k == 'intron'], reverse=gene['gene_strand']=='-')
    cds = [(x, y) for x, y, k in features if k == 'CDS']
    atg = (min(x for x, y in cds) if gene['gene_strand'] == '+' else max(y for x, y in cds)) if cds else None
    word = word_forward if gene['gene_strand'] == '+' else revcomp(word_forward)
    return dict(region=category, regions_overlapped=';'.join(overlapping),
        relative_gene5_start0=ra, relative_gene5_end0=rb,
        relative_gene3_start0=da, relative_gene3_end0=db,
        relative_ATG_start0=(a-atg if gene['gene_strand'] == '+' else atg-b) if atg is not None else 'NA',
        word_gene_orientation=word, own_primary_CDS_overlap=own_cds,
        any_annotated_CDS_overlap=all_cds, neighbor_gene_overlap=';'.join(other),
        no_neighbor_overlap=not other, no_CDS_no_neighbor_overlap=not other and not all_cds,
        intron_numbers=';'.join(str(i+1) for i, (x,y) in enumerate(introns) if x < b and y > a),
        within_previous_m1500_p200=ra >= -1500 and rb <= 200,
        primary_transcript=gene['primary_transcript'])


def gene_counts(registry, metas, contexts, genome, sites):
    """Gene-context counts plus deduplicated region-union denominators."""
    by_gene = defaultdict(list)
    for h in sites:
        by_gene[h['gene']].append(h)
    rows, union_starts = [], defaultdict(list)
    for g in registry:
        meta = metas.get(g['gene'])
        for rule in FILTERS:
            if meta:
                seq = genome[meta['chrom']][meta['window_start0']:meta['window_end0']]
                starts, bases = denominators(meta, seq, contexts[g['gene']], rule)
            for region in (*REGIONS, 'full_context'):
                hs = [h for h in by_gene[g['gene']] if (region == 'full_context' or h['region'] == region)
                      and (rule == 'all_contexts' or h[rule])]
                valid = length(starts[region]) if meta else None
                n = len(hs) if valid else 'NA'
                row = dict(gene=g['gene'], label=g.get('label',''), module=g.get('display_module',g.get('module','')),
                    main_scope=g['main_scope'], sequence_status=g['sequence_status'], filter=rule, region=region,
                    valid_8mer_starts=valid if valid is not None else 'NA',
                    canonical_bp=bases[region] if meta else 'NA', exact_loci=n,
                    loci_per_1000_valid_starts=1000*len(hs)/valid if valid else 'NA')
                if meta:
                    for h in hs:
                        assert any(a <= h['genomic_start0'] < b for a,b in starts[region]), 'Hit outside denominator'
                    for scope in ('all_prior', 'main21') if g['main_scope'] else ('all_prior',):
                        union_starts[(scope, rule, region, meta['chrom'])].extend(starts[region])
                rows.append(row)
    aggregate = []
    for scope in ('all_prior', 'main21'):
        genes = {g['gene'] for g in registry if scope == 'all_prior' or g['main_scope']}
        for rule in FILTERS:
            for region in (*REGIONS, 'full_context'):
                selected = [r for r in rows if r['gene'] in genes and r['filter'] == rule and r['region'] == region]
                evaluable = [r for r in selected if r['valid_8mer_starts'] != 'NA' and r['valid_8mer_starts'] > 0]
                hs = [h for h in sites if h['gene'] in genes and (region == 'full_context' or h['region'] == region)
                      and (rule == 'all_contexts' or h[rule])]
                unique = len({h['locus_id'] for h in hs})
                v = sum(length(merge_intervals(z)) for (s,f,r,ch),z in union_starts.items() if (s,f,r)==(scope,rule,region))
                n_positive = sum(r['exact_loci'] > 0 for r in evaluable)
                aggregate.append(dict(scope=scope, filter=rule, region=region, registered_genes=len(genes),
                    available_genes=sum(r['sequence_status']=='available' for r in selected),
                    evaluable_genes=len(evaluable), genes_with_exact_site=n_positive,
                    percent_genes_with_site=100*n_positive/len(evaluable) if evaluable else 'NA',
                    gene_context_exact_loci=len(hs), unique_genomic_exact_loci=unique if v else 'NA',
                    gene_context_valid_8mer_starts=sum(r['valid_8mer_starts'] for r in evaluable),
                    unique_genomic_valid_8mer_starts=v,
                    unique_loci_per_1000_valid_starts=1000*unique/v if v else 'NA',
                    region_union_counts_not_additive_across_regions=True))
    return rows, aggregate
