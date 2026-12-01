"""P1BS only: unique genomic interval scans, annotated gene-context exports."""
import datetime
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tarfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from . import __version__
from .common import ROOT, BASES, fasta, load_json, op, read_tsv, save_json, truth, write_fasta, write_tsv, revcomp
from .sequence import IntervalIndex, merge_intervals, parse_gff
from .motifs import consensus_pwm, exact_sites, is_exact, symmetric_background, write_background, write_meme, attainable_diagnostics
from .context import extended_window, partition, site_context, gene_counts

LOCUS_FIELDS = ['locus_id','sequence_id','chrom','genomic_start0','genomic_end0','genomic_start1','genomic_end1',
                'motif_id','word_genomic_forward','motif_orientation','scan_start1','scan_stop1']
SITE_FIELDS = LOCUS_FIELDS + ['gene','label','module','main_scope','gene_strand','region','regions_overlapped',
    'relative_gene5_start0','relative_gene5_end0','relative_gene3_start0','relative_gene3_end0','relative_ATG_start0',
    'word_gene_orientation','own_primary_CDS_overlap','any_annotated_CDS_overlap','neighbor_gene_overlap',
    'no_neighbor_overlap','no_CDS_no_neighbor_overlap','intron_numbers','within_previous_m1500_p200','primary_transcript']


def resolve_config(path):
    c = load_json(path)
    if c.get('schema') != 2 or c.get('version') != __version__:
        raise ValueError('Use motifs.py extended with a new output directory for this scan.')
    if (c.get('upstream'), c.get('downstream')) != (5000,3000) or c.get('motif') != 'P1BS':
        raise ValueError('This release fixes P1BS and 5 kb upstream + full body + 3 kb downstream.')
    for k in ('genome','gff','prior'):
        if not Path(c[k]).is_file():
            raise FileNotFoundError(c[k])
    if not 0 < float(c['reporting_p']) <= 1 or int(c['workers']) < 1:
        raise ValueError('Invalid reporting threshold or worker count')
    return c


def input_stats(c):
    return {k:dict(path=str(Path(c[k]).resolve()), bytes=Path(c[k]).stat().st_size,
                   mtime_ns=Path(c[k]).stat().st_mtime_ns) for k in ('genome','gff','prior')}


def check_contract(out,c):
    out = Path(out).resolve()
    old = out/'provenance/config.json'
    if old.exists() and load_json(old) != c:
        raise ValueError('Configuration changed: use a new result directory.')
    stats = input_stats(c)
    sp = out/'provenance/reference_inputs.json'
    if sp.exists() and load_json(sp) != stats:
        raise ValueError('An input path/size/mtime changed: use a new result directory.')
    out.mkdir(parents=True,exist_ok=True)
    save_json(old,c)
    save_json(sp,stats)
    return out


def run_command(command, logfile):
    logfile.parent.mkdir(parents=True,exist_ok=True)
    env = dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    with logfile.open('w',encoding='utf-8') as f:
        f.write('COMMAND_ARGUMENTS_JSON '+json.dumps(command)+'\n')
        f.flush()
        p = subprocess.run(command,stdout=f,stderr=subprocess.STDOUT,env=env)
    if p.returncode:
        raise RuntimeError(f'Command exited {p.returncode}: {logfile}')
    txt = logfile.read_text(encoding='utf-8',errors='replace')
    if re.search(r'discard(?:ed|ing)|dropped|storage limit|maximum.*(?:reached|exceeded)',txt,re.I):
        raise RuntimeError('Possible FIMO score truncation: '+str(logfile))


def fimo_rows(path):
    with op(path) as f:
        header = next((s.rstrip().split('\t') for s in f if s.strip() and not s.startswith('#')),[])
    required = {'motif_id','sequence_name','start','stop','strand','score','p-value','q-value','matched_sequence'}
    if not required <= set(header):
        raise ValueError('Expected MEME 5 FIMO TSV with q-values: '+str(path))
    return read_tsv(path)


def preflight(c,out):
    out = check_contract(out,c)
    exe = shutil.which(c['fimo'])
    if not exe:
        raise RuntimeError('fimo executable missing. Activate crdof-cis or install environment.yml.')
    p = subprocess.run([exe,'--version'],capture_output=True,text=True)
    version = (p.stdout+p.stderr).strip()
    if p.returncode or not re.search(r'5\.\d+',version):
        raise RuntimeError('This release requires MEME FIMO 5.x; got '+version)
    dest = out/'validation/fimo_smoke'
    dest.mkdir(parents=True,exist_ok=True)
    sequences = dict(positive='CCCGGATATACCCCGCATATGCCCC',negative='C'*30,
                     ambiguous='GGATNTACCCCC',edge='GAATATTC')
    write_fasta(dest/'sequences.fa',sequences.items())
    bg = dict.fromkeys(BASES,.25)
    write_background(dest/'background.txt',bg)
    write_meme(dest/'P1BS.meme',[('P1BS',consensus_pwm('GNATATNC',bg),'synthetic_consensus')],bg)
    command = [exe,'--oc',str(dest/'fimo'),'--bfile',str(dest/'background.txt'),
               '--motif-pseudo','0','--motif','P1BS','--thresh','0.05','--max-stored-scores','10000',
               str(dest/'P1BS.meme'),str(dest/'sequences.fa')]
    run_command(command,dest/'fimo.log')
    expected = {(sid,h['start1'],h['stop1']) for sid,s in sequences.items() for h in exact_sites(s)}
    got = set()
    for r in fimo_rows(dest/'fimo/fimo.tsv'):
        if r['motif_id'] != 'P1BS':
            raise RuntimeError('Unexpected motif in smoke output')
        score,pv,qv = float(r['score']),float(r['p-value']),float(r['q-value'])
        if not math.isfinite(score) or not 0<=pv<=1 or not 0<=qv<=1:
            raise RuntimeError('Missing or invalid smoke FIMO values')
        if is_exact('P1BS',r['matched_sequence']):
            got.add((r['sequence_name'],int(r['start']),int(r['stop'])))
    if got != expected:
        raise RuntimeError('Actual FIMO smoke did not recover the expected exact sites')
    report = dict(PASS=True,actual_fimo_executed=True,fimo_executable=exe,version=version,
                  expected_loci=len(expected),observed_loci=len(got),python=sys.version)
    save_json(out/'provenance/preflight.json',report)
    print('Preflight PASS: real FIMO P1BS scan, coordinates and q-values.',flush=True)
    return report


def _union_windows(rows):
    bychr = defaultdict(list)
    for m in rows:
        bychr[m['chrom']].append((m['window_start0'],m['window_end0']))
    return {ch:merge_intervals(v) for ch,v in bychr.items()}


def _map_exact(loci,metas,contexts):
    index = defaultdict(list)
    for g,m in metas.items():
        index[m['chrom']].append((m['window_start0'],m['window_end0'],g))
    index = {ch:IntervalIndex(v) for ch,v in index.items()}
    mapped = []
    for h in loci:
        a,b = h['genomic_start0'],h['genomic_end0']
        for left,right,g in index[h['chrom']].overlap(a,b):
            if not left <= a < b <= right:
                continue
            m = metas[g]
            mapped.append(dict(h,gene=g,label=m['label'],module=m['module'],main_scope=m['main_scope'],
                gene_strand=m['gene_strand'],**site_context(m,a,b,h['word_genomic_forward'],contexts[g])))
    return mapped


def prepare(c,out):
    out = check_contract(out,c)
    if (out/'prepared/complete.json').exists():
        print('Prepared checkpoint found; config and reference metadata unchanged.',flush=True)
        return load_json(out/'prepared/complete.json')
    dest = out/'prepared'
    dest.mkdir(exist_ok=True)
    print('Reading genome and annotations; preparing upstream + complete body + downstream.',flush=True)
    genome = {ch:re.sub('[^ACGT]','N',seq) for ch,seq in fasta(c['genome']).items()}
    genes,cds,neighbors,features = parse_gff(c['gff'])
    prior = read_tsv(c['prior'])
    if not prior or len({r['gene'] for r in prior}) != len(prior):
        raise ValueError('Empty or duplicate prior gene registry')
    registry,metas,contexts,plotsegments,feature_rows = [],{},{},[],[]
    for p in prior:
        g = genes.get(p['gene'])
        status = 'annotation_missing' if g is None else 'chromosome_missing' if g['chrom'] not in genome else 'available'
        main_scope = truth(p.get('any_direct_DEG',False))
        registry.append(dict(p,main_scope=main_scope,sequence_status=status))
        if status != 'available':
            continue
        if g['gene_end0'] > len(genome[g['chrom']]):
            raise ValueError('GFF gene exceeds reference chromosome: '+g['gene'])
        m = extended_window(g,len(genome[g['chrom']]),c['upstream'],c['downstream'])
        m.update(label=p.get('label',p.get('symbol','')),module=p.get('display_module',p.get('module','')),main_scope=main_scope)
        metas[g['gene']] = m
        seg = partition(m,features[g['gene']])
        ctx = dict(gene=g['gene'],segments=seg,features=features[g['gene']],
                   all_cds=cds.get(g['chrom'],IntervalIndex([])).overlap(m['window_start0'],m['window_end0']),
                   neighbors=neighbors.get(g['chrom'],IntervalIndex([])).overlap(m['window_start0'],m['window_end0']))
        contexts[g['gene']] = ctx
        for a,b,r in seg:
            plotsegments.append(dict(gene=g['gene'],chrom=g['chrom'],start0=a,end0=b,region=r,gene_strand=g['gene_strand']))
        for a,b,k in features[g['gene']]:
            feature_rows.append(dict(gene=g['gene'],chrom=g['chrom'],start0=a,end0=b,feature=k,
                primary_transcript=g['primary_transcript'],gene_strand=g['gene_strand']))
    if not metas:
        raise ValueError('No available prior genes')
    union = _union_windows(metas.values())
    scan_meta, scan_sequences, loci = [],{},[]
    for ch in sorted(union):
        for a,b in union[ch]:
            sid = f'interval{len(scan_meta)+1:04d}'
            seq = genome[ch][a:b]
            scan_sequences[sid] = seq
            scan_meta.append(dict(sequence_id=sid,chrom=ch,start0=a,end0=b,sequence_bp=b-a))
            for h in exact_sites(seq):
                x,y = a+h['start1']-1,a+h['stop1']
                loci.append(dict(locus_id=f'{ch}:{x+1}-{y}:P1BS',sequence_id=sid,chrom=ch,
                    genomic_start0=x,genomic_end0=y,genomic_start1=x+1,genomic_end1=y,
                    motif_id='P1BS',word_genomic_forward=h['word_gene_orientation'],motif_orientation='both',
                    scan_start1=h['start1'],scan_stop1=h['stop1']))
    sites = _map_exact(loci,metas,contexts)
    assert len({h['locus_id'] for h in loci}) == len(loci)
    assert len({(h['gene'],h['locus_id']) for h in sites}) == len(sites)
    write_tsv(dest/'gene_registry.tsv',registry)
    write_tsv(dest/'gene_windows.tsv',metas.values())
    write_tsv(dest/'scan_intervals.tsv',scan_meta)
    write_tsv(dest/'structure_segments.tsv',plotsegments)
    write_tsv(dest/'primary_transcript_features.tsv',feature_rows,
              ['gene','chrom','start0','end0','feature','primary_transcript','gene_strand'])
    save_json(dest/'gene_contexts.json',contexts)
    write_fasta(dest/'unique_intervals.fa',scan_sequences.items())
    write_fasta(dest/'gene_windows.fa.gz',[(g,genome[m['chrom']][m['window_start0']:m['window_end0']]
        if m['gene_strand']=='+' else revcomp(genome[m['chrom']][m['window_start0']:m['window_end0']])) for g,m in metas.items()])
    write_tsv(dest/'exact_loci.tsv',loci,LOCUS_FIELDS)
    write_tsv(dest/'exact_gene_contexts.tsv',sites,SITE_FIELDS)
    mapped_ids = {h['locus_id'] for h in sites}
    write_tsv(dest/'union_boundary_only_loci.tsv',[h for h in loci if h['locus_id'] not in mapped_ids],LOCUS_FIELDS)
    gene_stats,region_stats = gene_counts(registry,metas,contexts,genome,sites)
    write_tsv(dest/'gene_region_counts.tsv',gene_stats)
    write_tsv(dest/'region_distribution.tsv',region_stats)
    print('Estimating symmetric background from the unique union of all nuclear gene contexts.',flush=True)
    bgwindows = [extended_window(g,len(genome[g['chrom']]),c['upstream'],c['downstream']) for g in genes.values()
                 if re.fullmatch(r'Cre\d+\.g\d+',g['gene']) and g['chrom'] in genome]
    bgcounts = Counter()
    bg_union = _union_windows(bgwindows)
    for ch,iv in bg_union.items():
        for a,b in iv:
            bgcounts.update(genome[ch][a:b])
    backgrounds = dict(nuclear_context=symmetric_background(bgcounts),uniform=dict.fromkeys(BASES,.25))
    jobs,diagnostics = [],[]
    for name,bg in backgrounds.items():
        write_background(dest/(name+'.background.txt'),bg)
        write_meme(dest/(name+'.meme'),[('P1BS',consensus_pwm('GNATATNC',bg),'synthetic_consensus_not_empirical')],bg)
        diagnostics.extend(dict(background=name,**r) for r in attainable_diagnostics(bg,c['reporting_p']))
        jobs.append(dict(job=name,background=name,motif_id='P1BS',fasta='prepared/unique_intervals.fa',
            motif_file='prepared/'+name+'.meme',background_file='prepared/'+name+'.background.txt',
            reporting_p=c['reporting_p'],motif_pseudo=0,model_type='synthetic_consensus',
            q_scope='P1BS:all_unique_extended_intervals_of_available_prior_genes:both_strands'))
    write_tsv(dest/'short_motif_threshold_diagnostics.tsv',diagnostics)
    save_json(dest/'jobs.json',jobs)
    save_json(dest/'background_provenance.json',dict(background_gene_contexts=len(bgwindows),
        unique_union_bp=sum(b-a for rows in bg_union.values() for a,b in rows),counts=bgcounts,
        frequencies=backgrounds,order=0,symmetrized=True,overlaps_counted_once=True,
        limitation='Order-0 sequence background; not a matched gene-set enrichment test.'))
    previous = read_tsv(ROOT/'inputs/previous_window_P1BS_sites.tsv')
    old = defaultdict(set)
    for h in previous:
        if h['sequence_rule']=='raw':
            old[h['gene']].add((int(h['genomic_start0']),int(h['genomic_end0'])))
    comparison = []
    for g in registry:
        current = {(h['genomic_start0'],h['genomic_end0']) for h in sites if h['gene']==g['gene'] and h['within_previous_m1500_p200']}
        comparison.append(dict(gene=g['gene'],label=g.get('label',''),sequence_status=g['sequence_status'],
            previous_exact_loci=len(old[g['gene']]),current_same_window_loci=len(current) if g['gene'] in metas else 'NA',
            locus_sets_identical=current==old[g['gene']] if g['gene'] in metas else 'NA'))
    write_tsv(dest/'previous_window_comparison.tsv',comparison)
    report = dict(PREPARE_PASS=True,actual_fimo_executed=False,prior_genes=len(registry),
        main_genes=sum(r['main_scope'] for r in registry),available_genes=len(metas),
        requested_upstream=5000,requested_downstream_from_gene3prime=3000,complete_gene_bodies=True,
        unique_scan_intervals=len(scan_meta),unique_scan_bp=sum(len(s) for s in scan_sequences.values()),
        exact_unique_loci=len(loci),exact_gene_context_rows=len(sites),union_boundary_only_loci=len(loci)-len(mapped_ids),
        previous_window_mismatches=sum(r['locus_sets_identical'] is False for r in comparison),
        q_values_not_yet_computed=True)
    save_json(dest/'complete.json',report)
    print(f"Prepare PASS: {len(metas)}/{len(registry)} genes; {len(loci)} unique exact P1BS loci; {len(sites)} gene-context mappings.",flush=True)
    return report


def compute(c,out):
    out = check_contract(out,c)
    preflight(c,out)
    prepare(c,out)
    jobs = load_json(out/'prepared/jobs.json')
    bp = sum(int(r['sequence_bp']) for r in read_tsv(out/'prepared/scan_intervals.tsv'))
    exe = shutil.which(c['fimo'])
    def one(job):
        dest = out/'fimo'/job['job']
        done = dest/'complete.json'
        if done.exists():
            if not (dest/'output/fimo.tsv').is_file():
                raise RuntimeError('Completed scan is missing its FIMO TSV')
            return load_json(done)
        dest.mkdir(parents=True,exist_ok=True)
        # Store more than ALL strand-specific positions, not only expected hits.
        limit = max(10000,2*bp+1024)
        command = [exe,'--oc',str(dest/'output'),'--bfile',str(out/job['background_file']),
                   '--motif','P1BS','--motif-pseudo','0','--thresh',str(job['reporting_p']),
                   '--max-stored-scores',str(limit),str(out/job['motif_file']),str(out/job['fasta'])]
        save_json(dest/'job.json',dict(job,command=command,max_stored_scores=limit,scan_sharded=False))
        print('FIMO '+job['job'],flush=True)
        run_command(command,dest/'fimo.log')
        rows = fimo_rows(dest/'output/fimo.tsv')
        report = dict(job=job['job'],completed=True,reported_rows=len(rows),max_stored_scores=limit)
        save_json(done,report)
        return report
    with ThreadPoolExecutor(max_workers=min(c['workers'],len(jobs))) as pool:
        reports = list(pool.map(one,jobs))
    write_tsv(out/'provenance/job_summary.tsv',reports)
    summarize(c,out)


def summarize(c,out):
    out = check_contract(out,c)
    jobs = load_json(out/'prepared/jobs.json')
    scans = {r['sequence_id']:r for r in read_tsv(out/'prepared/scan_intervals.tsv')}
    sequences = fasta(out/'prepared/unique_intervals.fa')
    exact = read_tsv(out/'prepared/exact_loci.tsv')
    expected = {h['locus_id'] for h in exact}
    annotated,lookup,audits = [],defaultdict(list),[]
    for job in jobs:
        dest = out/'fimo'/job['job']
        if not (dest/'complete.json').exists():
            raise RuntimeError('Incomplete FIMO job: '+job['job'])
        observed = set()
        for raw in fimo_rows(dest/'output/fimo.tsv'):
            if raw['motif_id'] != 'P1BS' or raw['strand'] not in ('+','-'):
                raise ValueError('Unexpected motif/strand in FIMO TSV')
            m = scans[raw['sequence_name']]
            start,stop = int(raw['start']),int(raw['stop'])
            seq = sequences[raw['sequence_name']]
            if not 1 <= start <= stop <= len(seq) or stop-start+1 != 8:
                raise ValueError('Invalid FIMO coordinates/width')
            word = seq[start-1:stop]
            match = word if raw['strand']=='+' else revcomp(word)
            if match != raw['matched_sequence'].upper():
                raise ValueError('FIMO matched sequence differs from extracted reference')
            x,y = int(m['start0'])+start-1,int(m['start0'])+stop
            lid = f"{m['chrom']}:{x+1}-{y}:P1BS"
            score,pv,qv = float(raw['score']),float(raw['p-value']),float(raw['q-value'])
            if not math.isfinite(score) or not 0<=pv<=1 or not 0<=qv<=1:
                raise ValueError('Invalid FIMO score/p/q')
            isexact = is_exact('P1BS',match)
            row = dict(job=job['job'],locus_id=lid,sequence_id=raw['sequence_name'],chrom=m['chrom'],
                genomic_start0=x,genomic_end0=y,strand_genomic=raw['strand'],matched_sequence=match,
                motif_id='P1BS',score=score,p_value=pv,native_q_value=qv,exact_consensus=isexact,
                p_below_1e4=pv<1e-4,q_at_most_005=qv<=.05,q_scope=job['q_scope'],model_type=job['model_type'])
            annotated.append(row)
            if isexact:
                if lid not in expected:
                    raise RuntimeError('FIMO exact site disagrees with independent matcher')
                observed.add(lid)
                lookup[(job['job'],lid)].append(row)
        audits.append(dict(job=job['job'],expected_exact_unique_loci=len(expected),
            fimo_reported_exact_unique_loci=len(observed),exact_loci_below_reporting_threshold=len(expected-observed),
            exact_inventory_keeps_all_candidates=True))
    rawfields = ['job','locus_id','sequence_id','chrom','genomic_start0','genomic_end0','strand_genomic',
        'matched_sequence','motif_id','score','p_value','native_q_value','exact_consensus','p_below_1e4',
        'q_at_most_005','q_scope','model_type']
    write_tsv(out/'results/fimo_all_reported_rows.tsv.gz',annotated,rawfields)
    extras = []
    def attach(row):
        r = dict(row)
        for job in jobs:
            tag = job['job']
            hits = lookup[(tag,r['locus_id'])]
            # P1BS degenerate consensus is reverse-complement symmetric; report
            # paired rows once without giving the motif a biological direction.
            if hits and (len(hits)!=2 or {h['strand_genomic'] for h in hits}!={'+','-'}):
                raise RuntimeError('Expected both symmetric strand rows at P1BS locus')
            if hits and any(not math.isclose(hits[0][k],h[k],rel_tol=1e-7,abs_tol=1e-9) for h in hits for k in ('score','p_value','native_q_value')):
                raise RuntimeError('Unexpected asymmetric scores for symmetric P1BS model')
            for name,value in [('reported',bool(hits)),('score',hits[0]['score'] if hits else 'NA'),
                ('p_value',hits[0]['p_value'] if hits else 'NA'),('native_q_value',hits[0]['native_q_value'] if hits else 'NA'),
                ('p_below_1e4',hits[0]['p_below_1e4'] if hits else 'NA'),
                ('q_at_most_005',hits[0]['q_at_most_005'] if hits else 'NA')]:
                r[tag+'_'+name] = value
                if tag+'_'+name not in extras:
                    extras.append(tag+'_'+name)
        r['evidence'] = 'exact_reference_sequence_candidate;synthetic_PWM_score;not_binding_or_enrichment_validation'
        return r
    scored = [attach(h) for h in exact]
    # Fill schema even in a biologically valid empty exact-match result.
    if not exact:
        dummy = attach({'locus_id':'__empty_schema_only__'})
    write_tsv(out/'results/P1BS_unique_loci.tsv',scored,LOCUS_FIELDS+extras+['evidence'])
    mapped = [attach(h) for h in read_tsv(out/'prepared/exact_gene_contexts.tsv')]
    fields = SITE_FIELDS+extras+['evidence']
    write_tsv(out/'results/P1BS_gene_contexts_all45.tsv',mapped,fields)
    write_tsv(out/'results/P1BS_gene_contexts_main21.tsv',[r for r in mapped if truth(r['main_scope'])],fields)
    write_tsv(out/'results/P1BS_gene_contexts_no_CDS_no_neighbor.tsv',
              [r for r in mapped if truth(r['no_CDS_no_neighbor_overlap'])],fields)
    anchors = {r['gene'] for r in read_tsv(ROOT/'inputs/anchor_evidence_summary.tsv')}
    write_tsv(out/'results/anchor_sites.tsv',[r for r in mapped if r['gene'] in anchors],fields)
    write_tsv(out/'results/exact_vs_fimo_audit.tsv',audits)
    for name in ('gene_registry.tsv','gene_windows.tsv','structure_segments.tsv','primary_transcript_features.tsv',
                 'gene_region_counts.tsv','region_distribution.tsv','previous_window_comparison.tsv'):
        shutil.copyfile(out/'prepared'/name,out/'results'/name)
    prep = load_json(out/'prepared/complete.json')
    thresholds = []
    for job in jobs:
        rows = [r for r in scored if r[job['job']+'_reported']]
        thresholds.append(dict(job=job['job'],exact_unique_loci=len(exact),reported_exact_loci=len(rows),
            exact_loci_p_below_1e4=sum(r[job['job']+'_p_below_1e4'] for r in rows),
            exact_loci_q_at_most_005=sum(r[job['job']+'_q_at_most_005'] for r in rows),
            note='Native q-values from this full union scan; do not compare q directly to earlier shorter scans.'))
    write_tsv(out/'results/threshold_summary.tsv',thresholds)
    report = dict(prep,PASS=True,actual_fimo_executed=True,q_values_not_yet_computed=False,
        fimo_jobs=len(jobs),fimo_reported_rows=len(annotated),scope='P1BS only; supplementary sequence distribution',
        native_q_scope='Each background separately; unique genomic interval union; both strands; no subset recomputation',
        missing_is_not_zero=True,neighbor_overlap_not_target_assignment=True,enrichment_test=False,
        binding_validation=False,code_version=__version__)
    save_json(out/'RUN_SUMMARY.json',report)
    validate_results(out)
    print('Integration PASS: full-body coordinates, unique scans, exact/FIMO agreement, missingness and region denominators.',flush=True)


def validate_results(out):
    out = Path(out)
    report = load_json(out/'RUN_SUMMARY.json')
    if not report.get('PASS') or not report.get('actual_fimo_executed'):
        raise RuntimeError('Result is not a completed FIMO run')
    unique = read_tsv(out/'results/P1BS_unique_loci.tsv')
    mapped = read_tsv(out/'results/P1BS_gene_contexts_all45.tsv')
    if len(unique) != len({r['locus_id'] for r in unique}):
        raise AssertionError('Duplicate genomic locus')
    if len(mapped) != len({(r['gene'],r['locus_id']) for r in mapped}):
        raise AssertionError('Duplicate gene-context mapping')
    uid = {r['locus_id'] for r in unique}
    if any(r['locus_id'] not in uid or r['motif_id']!='P1BS' for r in mapped):
        raise AssertionError('Unknown locus or unexpected motif')
    for r in read_tsv(out/'results/gene_region_counts.tsv'):
        if r['sequence_status'] != 'available' and r['exact_loci'] != 'NA':
            raise AssertionError('Missing sequence encoded as a negative result')
        if r['valid_8mer_starts'] not in ('NA','0') and int(r['exact_loci']) > int(r['valid_8mer_starts']):
            raise AssertionError('More hits than eligible starts')
    save_json(out/'validation/integration.json',dict(PASS=True,unique_loci=len(unique),gene_context_rows=len(mapped)))

