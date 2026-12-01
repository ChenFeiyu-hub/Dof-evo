"""Prepare a P1BS atlas in the actual Figure 3C row order; no new FIMO or q values."""
import argparse
import collections
import csv
import gzip
import json
import math
import re
from pathlib import Path

MER=re.compile(r'(?=(G[ACGT]ATAT[ACGT]C))')

def tab(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def write(path,rows):
    rows=list(rows)
    if not rows:raise ValueError('Table has no records: '+str(path))
    with Path(path).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)
def js(path):return json.loads(Path(path).read_text(encoding='utf-8-sig'))
def dump(path,obj):Path(path).write_text(json.dumps(obj,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
def yes(v):return str(v).lower()=='true'
def check(v,msg):
    if not v:raise ValueError(msg)
def index(rows,cols):
    d={tuple(r[k] for k in cols):r for r in rows}
    check(len(d)==len(rows),'Duplicate key: '+repr(cols))
    return d
def fasta(path):
    r={};g=None
    with gzip.open(path,'rt',encoding='ascii') as inp:
        for line in inp:
            if line.startswith('>'):
                g=line[1:].split()[0];check(g not in r,'Duplicate FASTA identifier');r[g]=[]
            elif line.strip():r[g].append(line.strip().upper())
    return {g:''.join(seq) for g,seq in r.items()}
def within(a,b,lo=-1500,hi=200):return a>=lo and b<=hi
def precise(a,b):return math.isclose(float(a),float(b),rel_tol=2e-10,abs_tol=2e-12)

def build(proximal, extended, sources, DATA):
    DATA.mkdir(parents=True,exist_ok=True)
    main=tab(sources/'data/figure_rows.tsv');order=[r['gene'] for r in main];mset=set(order)
    reg=tab(extended/'prepared/gene_registry.tsv');avail={r['gene'] for r in reg if r['sequence_status']=='available'}
    mainids={r['gene'] for r in reg if yes(r['main_scope'])}
    check(len(order)==len(mset)==21 and [r['gene'] for r in main]==order and mainids==mset,'Figure 3C membership/order mismatch')
    check(mset<=avail and len(avail)==44 and len(reg)==45,'Unanticipated analysis scope')
    wm=index(tab(extended/'prepared/gene_windows.tsv'),['gene'])
    parent_sites=tab(extended/'results/P1BS_gene_contexts_all45.tsv');idx=index(parent_sites,['gene','locus_id'])
    sampled=js(extended/'RUN_SUMMARY.json')
    check(sampled['PASS'] and sampled['actual_fimo_executed'] and sampled['requested_upstream']==5000 and sampled['requested_downstream_from_gene3prime']==3000 and sampled['complete_gene_bodies'],'Extension scan not final')
    regions=tab(extended/'prepared/structure_segments.tsv')
    whole=tab(extended/'results/P1BS_unique_loci.tsv');raw_loci=index(whole,['locus_id'])
    check(len(idx)==77 and len(raw_loci)==69,'Unexpected extended counts')
    check(all(not yes(r['nuclear_context_q_at_most_005']) and not yes(r['uniform_q_at_most_005']) for r in whole),'Extended FIMO q results changed')
    prev=index(tab(extended/'prepared/previous_window_comparison.tsv'),['gene'])
    near=index([s for s in tab(proximal/'results/figure3_sites_all45.tsv') if s['gene'] in mset and s['sequence_rule']=='raw' and s['motif_id']=='P1BS'],['gene','chrom','genomic_start0','genomic_end0'])
    original={(r['gene'],int(r['relative_start']),int(r['relative_end'])) for r in tab(sources/'inputs/promoter_exact_sites.tsv') if r['gene'] in mset and r['sequence_rule']=='raw' and r['motif_id']=='P1BS'}
    oldset={(r['gene'],int(r['relative_start']),int(r['relative_end'])) for r in near.values()}
    check(oldset==original,'Proximal FIMO export disagrees with the actual Figure 3C marks')
    seq=fasta(extended/'prepared/gene_windows.fa.gz');check(mset<=set(seq),'FASTA scope')
    in_main=collections.defaultdict(list)
    for r in parent_sites:
        if r['gene'] in mset:in_main[r['locus_id']].append(r['label'])
    tracks=[];hits=[];features=[];nfast=0
    for row,name in enumerate(main,1):
        g=name['gene']; lab=name['label']; win=wm[g,]
        check(win['label']==lab and yes(win['main_scope']) and not yes(win['chromosome_clipped']),'Unexpected gene-window metadata')
        start,end=int(win['gene_start0']),int(win['gene_end0']); span=end-start
        rel=lambda a,b: (a-start,b-start) if win['gene_strand']=='+' else (end-b,end-a)
        a,b=rel(int(win['window_start0']),int(win['window_end0']));check((a,b)==(-5000,span+3000),'Flanks differ from requested range')
        s=seq[g];check(len(s)==b-a,'Sequence/window length mismatch')
        found={m.start()+a:m.group(1) for m in MER.finditer(s)}
        hs=sorted((r for r in parent_sites if r['gene']==g),key=lambda r:int(r['relative_gene5_start0']))
        check(found=={int(r['relative_gene5_start0']):r['word_gene_orientation'] for r in hs},'Independent exact word scan: '+lab)
        nfast+=len(found)
        keys=[(int(r['relative_gene5_start0']),int(r['relative_gene5_end0'])) for r in hs]
        near_n=kept=kn=0; outcomes=[]
        for h,(x,y) in zip(hs,keys):
            check((x,y)==rel(int(h['genomic_start0']),int(h['genomic_end0'])) and y==x+8,'Strand, width or coordinate changed')
            nearhit=within(x,y);ok=yes(h['no_CDS_no_neighbor_overlap'])
            cat='any_CDS' if yes(h['any_annotated_CDS_overlap']) else 'other_gene' if h['neighbor_gene_overlap'] else 'no_overlap'
            check(ok==(cat=='no_overlap') and nearhit==yes(h['within_previous_m1500_p200']),'Wrong overlap/window classification')
            nr=near.get((g,h['chrom'],h['genomic_start0'],h['genomic_end0']))
            check(nearhit==(nr is not None) and nearhit==((g,x,y) in original),'Missed/extra proximal hit: '+lab)
            if nr:
                check(nr['word_gene_orientation']==h['word_gene_orientation'] and nr['neighbor_gene_overlap']==h['neighbor_gene_overlap']
                      and yes(nr['any_annotated_CDS_overlap'])==yes(h['any_annotated_CDS_overlap']),'Near/extended source annotation differs')
            uniq=raw_loci[h['locus_id'],]
            check(uniq['word_genomic_forward']==h['word_genomic_forward'] and all(precise(uniq[c],h[c]) for c in
                ['nuclear_context_p_value','nuclear_context_native_q_value','uniform_p_value','uniform_native_q_value']),'Wrong FIMO family')
            near_n+=int(nearhit); kept+=int(ok); kn+=int(ok and nearhit);outcomes.append(str(x))
            hits.append(dict(figure_row=row,**h,display_class=cat,main21_context_count=len(in_main[h['locus_id']]),
                main21_context_labels='|'.join(in_main[h['locus_id']]),
                proximal_original_p=(nr['fimo_p'] if nr else 'NA'),proximal_original_q=(nr['fimo_native_q'] if nr else 'NA')))
        check(yes(prev[g,]['locus_sets_identical']) and int(prev[g,]['current_same_window_loci'])==near_n,'Old-scan audit differs')
        tracks.append(dict(figure_row=row,gene=g,label=lab,display_module=name['display_module'],
            mfuzz_module=name['module'],membership_class=name['membership_class'],membership=name['max_membership'] or 'NA',
            focal=yes(name['focal']),chrom=win['chrom'],strand=win['gene_strand'],annotated_body_bp=span,
            primary_transcript=win['primary_transcript'],upstream_bp=-a,downstream_bp=b-span,assessable=True,
            near_sites=near_n,extended_sites=len(hs),retained_sites=kept,retained_near_sites=kn,
            exact_starts_from_5prime_bp='|'.join(outcomes) or 'none'))
        for r in regions:
            if r['gene']==g:
                x,y=rel(int(r['start0']),int(r['end0']))
                features.append(dict(figure_row=row,gene=g,label=lab,region=r['region'],relative_start0=x,relative_end0=y))
    leaf=[]
    for key,labels in in_main.items():
        site=raw_loci[key,]
        leaf.append(dict(**site,main21_context_count=len(labels),
            main21_context_labels='|'.join(labels),retained_main21_context_labels='|'.join(
                h['label'] for h in hits if h['locus_id']==key and yes(h['no_CDS_no_neighbor_overlap'])) or 'none'))
    leaf.sort(key=lambda h:(h['chrom'],int(h['genomic_start0'])))
    write(DATA/'S17_21_genes.tsv',tracks);write(DATA/'S17_46_gene_site_records.tsv',hits)
    write(DATA/'S17_42_unique_loci.tsv',leaf);write(DATA/'S17_gene_structure.tsv',features)
    write(DATA/'S17_proximal_crosswalk.tsv',[r for r in hits if yes(r['within_previous_m1500_p200'])])
    near_count=sum(t['near_sites'] for t in tracks)
    near_genes=[t['label'] for t in tracks if t['near_sites']]
    check((len(tracks),len(hits),nfast,len(leaf),len(near_genes),near_count)==(21,46,46,42,4,4),'Unexpected figure population')
    sm=dict(main_rows=len(tracks),window_relative_to='annotated_gene_5prime',previous_window=[-1500,200],
        extended_genes_plus_flanks_bp=[5000,3000],consensus='GNATATNC',
        independent_FASTA_checks=len(tracks),exact_contexts=nfast,unique_genomic_loci=len(leaf),
        loci_in_two_main21_contexts=[k for k,v in in_main.items() if len(v)>1],
        genes_with_match=sum(bool(t['extended_sites']) for t in tracks),genes_with_retained_match=sum(bool(t['retained_sites']) for t in tracks),
        unique_loci_retained=len({h['locus_id'] for h in hits if yes(h['no_CDS_no_neighbor_overlap'])}),near_genes=near_genes,near_retained_genes=[t['label'] for t in tracks if t['retained_near_sites']],
        no_match=[t['label'] for t in tracks if not t['extended_sites']],q_le_005_extended=0)
    dump(DATA/'S17_audit_summary.json',sm)
    print(f"{len(tracks)} Figure 3C rows; {near_count} proximal marks; {nfast} extended sequence records, {len(leaf)} different loci.")

if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    for arg in ('promoter','extended','figure3','out'):
        ap.add_argument('--'+arg,required=True,type=Path)
    args=ap.parse_args()
    inputs=[p.resolve(strict=True) for p in (args.promoter,args.extended,args.figure3)]
    dest=args.out.resolve()
    if any(dest==p or dest.is_relative_to(p) or p.is_relative_to(dest) for p in inputs):
        ap.error('Use a separate output directory')
    build(*inputs,dest)
