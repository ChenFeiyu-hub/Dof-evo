import csv
import datetime
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from .common import ROOT, BASES, fasta, load_json, op, read_tsv, save_json, truth, write_fasta, write_tsv
from .motifs import (CONSENSUS, attainable_diagnostics, consensus_pwm, exact_sites, is_exact,
                     read_meme_inventory, select_meme, symmetric_background, write_background, write_meme)
from .sequence import IntervalIndex, extract_window, feature_context, genomic_site, parse_gff

SITE_FIELDS = ["gene", "sequence_id", "sequence_rule", "chrom", "gene_strand", "motif_id", "start1", "stop1",
               "strand_relative_to_gene", "word_gene_orientation", "matched_sequence", "genomic_start0", "genomic_end0",
               "genomic_start1", "genomic_end1", "relative_start", "relative_end", "motif_genomic_strand", "region_zone",
               "primary_transcript_feature", "own_primary_CDS_overlap", "any_annotated_CDS_overlap", "neighbor_gene_overlap"]


def resolve_config(path):
    c = load_json(path)
    if int(c.get("schema", 0)) != 1:
        raise ValueError("Unknown configuration schema")
    for k in ("upstream", "downstream"):
        c[k] = int(c[k])
    if c["upstream"] <= 0 or c["downstream"] < 0:
        raise ValueError("Invalid upstream/downstream interval")
    for k in ("genome", "gff", "prior"):
        if not Path(c[k]).is_file():
            raise FileNotFoundError(c[k])
    if c.get("motif_db"):
        inv = {r["motif_id"]:r for r in read_meme_inventory(c["motif_db"])}
        if not c.get("motif_ids") or set(c["motif_ids"])-set(inv):
            raise ValueError("Supply valid explicit --motif-ids; run inventory first")
        if set(c["motif_ids"]) & set(CONSENSUS):
            raise ValueError("Empirical motif IDs must differ from consensus IDs")
    if not 0 < c["consensus_reporting_p"] <= 1 or not 0 < c["empirical_reporting_p"] <= 1:
        raise ValueError("Invalid FIMO reporting cutoff")
    return c


def check_contract(out, c):
    out = Path(out)
    saved = out/"provenance/config.json"
    if saved.exists() and load_json(saved) != c:
        raise ValueError("Configuration differs from this output directory. Use a new --out; do not mix scans.")
    out.mkdir(parents=True, exist_ok=True)
    save_json(saved, c)
    return out


def run_command(command, logpath):
    logpath.parent.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    with logpath.open("w", encoding="utf-8") as log:
        log.write("COMMAND_ARGUMENTS_JSON " + json.dumps(command) + "\n")
        log.flush()
        p = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, env=env)
    if p.returncode:
        raise RuntimeError(f"Command failed ({p.returncode}); see {logpath}")
    txt = logpath.read_text(encoding="utf-8", errors="replace")
    # The max-stored bound is also larger than all candidate positions.
    if re.search(r"discard(?:ed|ing)|dropped|storage limit|maximum.*(?:reached|exceeded)", txt, re.I):
        raise RuntimeError(f"Potential truncated FIMO score storage; inspect {logpath}")
    return txt


def fimo_rows(path):
    rows = read_tsv(path)
    required = {"motif_id", "sequence_name", "start", "stop", "strand", "score", "p-value", "q-value", "matched_sequence"}
    with op(path) as f:
        header = next((line.rstrip().split("\t") for line in f if line.strip() and not line.startswith("#")), [])
    if not required <= set(header):
        raise ValueError("Expected MEME 5 FIMO TSV with q-values: " + str(path))
    return rows


def preflight(c, out):
    out = check_contract(out, c)
    exe = shutil.which(c["fimo"])
    if not exe:
        raise RuntimeError("Cannot find executable fimo. Activate the MEME Suite environment.")
    p = subprocess.run([exe, "--version"], capture_output=True, text=True)
    version = (p.stdout + p.stderr).strip()
    if p.returncode or not re.search(r"\d+\.\d+", version):
        raise RuntimeError("fimo --version failed: " + version)
    # Run actual short consensus models, not just executable discovery.
    smoke = out/"validation/fimo_smoke"
    smoke.mkdir(parents=True, exist_ok=True)
    bg = dict.fromkeys(BASES, 0.25)
    write_background(smoke/"background.txt", bg)
    write_meme(smoke/"motifs.meme", [(m, consensus_pwm(pat, bg), "synthetic_consensus") for m, pat in CONSENSUS.items()], bg)
    sequences = {"positive": "CCCCAAAAGCCCTAAAGCCCCTTTTCCCGCATATGCCCC", "negative": "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC"}
    write_fasta(smoke/"sequences.fa", sequences.items())
    command = [exe, "--oc", str(smoke/"fimo"), "--bfile", str(smoke/"background.txt"),
               "--motif-pseudo", "0", "--thresh", "0.05", "--max-stored-scores", "10000",
               str(smoke/"motifs.meme"), str(smoke/"sequences.fa")]
    run_command(command, smoke/"fimo.log")
    rows = fimo_rows(smoke/"fimo/fimo.tsv")
    detected = {(r["sequence_name"], r["motif_id"], int(r["start"]), int(r["stop"])) for r in rows if is_exact(r["motif_id"], r["matched_sequence"])}
    expected = {(name, r["motif_id"], r["start1"], r["stop1"]) for name, seq in sequences.items() for r in exact_sites(seq)}
    if detected != expected:
        raise RuntimeError("FIMO smoke exact-site set mismatch; see validation/fimo_smoke")
    for r in rows:
        if r["q-value"] in ("", "NA", "nan"):
            raise RuntimeError("FIMO smoke returned missing q-values")
    report = dict(PASS=True, fimo_executable=exe, version=version, expected_exact_loci=len(expected),
                  observed_exact_loci=len(detected), actual_fimo_executed=True, python=sys.version,
                  scope="WAAAG/P1BS synthetic smoke; not biological validation")
    save_json(out/"provenance/preflight.json", report)
    print("Preflight PASS: actual FIMO short-motif scan, q-value output and expected positions.", flush=True)
    return report


def prepare(c, out):
    out = check_contract(out, c)
    if (out/"prepared/complete.json").exists():
        print("Prepared input checkpoint exists; configuration matches.", flush=True)
        return
    dest = out/"prepared"
    dest.mkdir(exist_ok=True)
    save_json(out/"provenance/reference_inputs.json", {
        k:dict(path=c[k], bytes=Path(c[k]).stat().st_size,
               modified_utc=datetime.datetime.fromtimestamp(Path(c[k]).stat().st_mtime, datetime.timezone.utc).isoformat())
        for k in ("genome", "gff", "prior")})
    if c.get("motif_db"):
        empirical = select_meme(c["motif_db"], c["motif_ids"], dest/"selected_empirical.meme")
        write_tsv(dest/"empirical_motif_registry.tsv", empirical)
        save_json(dest/"empirical_provenance.json", dict(source_database=c["motif_db"],
            selected_ids=c["motif_ids"], native_matrix_blocks_preserved=True,
            limitation="Cross-species/family support unless experimentally established for CrDOF or CrPSR1"))
    print("Reading the reference FASTA and GFF; no DEG/Mfuzz refit.", flush=True)
    genome = fasta(c["genome"])
    genes, cds, neighbors, features = parse_gff(c["gff"])
    prior = read_tsv(c["prior"])
    if len({r["gene"] for r in prior}) != len(prior):
        raise ValueError("Prior registry contains duplicate genes")
    counts = {rule:Counter() for rule in ("raw", "CDS_masked")}
    bggenes = 0
    for g in genes.values():
        # Nuclear annotation only: do not use chloroplast/mitochondrial composition.
        if not re.fullmatch(r"Cre\d+\.g\d+", g["gene"]) or g["chrom"] not in genome:
            continue
        bggenes += 1
        for rule in counts:
            mask = cds.get(g["chrom"], IntervalIndex([])) if rule == "CDS_masked" else None
            _, seq = extract_window(g, genome, c["upstream"], c["downstream"], mask)
            counts[rule].update(seq)
    backgrounds = {r:symmetric_background(v) for r, v in counts.items()}
    inventory, registry, hits, contexts, sequences = [], [], [], {}, {r:{} for r in counts}
    for i, p in enumerate(prior, 1):
        g = genes.get(p["gene"])
        status = "annotation_missing" if g is None else "chromosome_missing" if g["chrom"] not in genome else "available"
        registry.append(dict(p, sequence_status=status, main_scope=truth(p.get("any_direct_DEG", False))))
        if status != "available":
            continue
        sid = f"seq{i:04d}"
        for rule in counts:
            mask = cds.get(g["chrom"], IntervalIndex([])) if rule == "CDS_masked" else None
            meta, seq = extract_window(g, genome, c["upstream"], c["downstream"], mask)
            meta.update(sequence_id=sid, sequence_rule=rule, symbol=p.get("label", p.get("symbol", "")),
                        module=p.get("module", ""), main_scope=truth(p.get("any_direct_DEG", False)))
            inventory.append(meta)
            sequences[rule][sid] = seq
            contexts[p["gene"]] = dict(cds=cds.get(g["chrom"], IntervalIndex([])).overlap(meta["start0"], meta["end0"]),
                neighbors=neighbors.get(g["chrom"], IntervalIndex([])).overlap(meta["start0"], meta["end0"]),
                features=features.get(p["gene"], []))
            for h in exact_sites(seq):
                co = genomic_site(meta, h["start1"], h["stop1"], h["strand_relative_to_gene"])
                hits.append(dict(gene=p["gene"], sequence_id=sid, sequence_rule=rule, chrom=g["chrom"],
                    gene_strand=g["gene_strand"], **h, **co, **feature_context(meta, co, cds, neighbors, features)))
    if not inventory:
        raise ValueError("No prior genes could be extracted")
    write_tsv(dest/"gene_registry.tsv", registry)
    write_tsv(dest/"sequence_metadata.tsv", inventory)
    write_tsv(dest/"exact_sites.tsv", hits, SITE_FIELDS)
    save_json(dest/"feature_context.json", contexts)
    diagnostics, jobs = [], []
    for rule in counts:
        write_fasta(dest/(rule+".fa"), sequences[rule].items())
        for bgname, bg in (("promoter", backgrounds[rule]), ("uniform", dict.fromkeys(BASES, .25))):
            tag = rule + "_" + bgname
            bgfile = dest/(tag+".background.txt")
            mf = dest/(tag+".meme")
            write_background(bgfile, bg)
            write_meme(mf, [(m, consensus_pwm(pat, bg), "synthetic_consensus_not_empirical") for m, pat in CONSENSUS.items()], bg)
            diagnostics += [dict(sequence_rule=rule, background=bgname, **r) for r in attainable_diagnostics(bg, c["consensus_reporting_p"])]
            if max(r["exact_word_probability_one_strand"] for r in diagnostics[-2:]) >= c["consensus_reporting_p"]:
                print("NOTICE: some exact matches may fall outside the FIMO display cutoff; exact inventory remains complete.", flush=True)
            job = dict(job="consensus_"+tag, sequence_rule=rule, background=bgname, model_type="synthetic_consensus",
                       motif_file=str(mf.resolve()), background_file=str(bgfile.resolve()),
                       fasta=str((dest/(rule+".fa")).resolve()), motif_ids=list(CONSENSUS),
                       reporting_p=c["consensus_reporting_p"], motif_pseudo=0,
                       scan_scope="all_available_genes_in_frozen_45_prior", bg=bg)
            jobs.append(job)
            if c.get("motif_db"):
                jobs.append(dict(job, job="empirical_"+tag, model_type="cross_species_database_PWM",
                                 motif_file=str((dest/"selected_empirical.meme").resolve()), motif_ids=c["motif_ids"],
                                 reporting_p=c["empirical_reporting_p"], motif_pseudo=.1))
    write_tsv(dest/"short_motif_threshold_diagnostics.tsv", diagnostics)
    save_json(dest/"jobs.json", jobs)
    save_json(dest/"background_provenance.json", dict(nuclear_gene_windows=bggenes, raw_counts=counts,
        frequencies=backgrounds, symmetrized=True, order=0, pseudocount_per_base=.5,
        upstream=c["upstream"], downstream=c["downstream"], overlapping_windows_counted_per_gene=True))
    legacy_audit(c, out, hits, inventory, sequences)
    save_json(dest/"complete.json", dict(prior_genes=len(prior), main_genes=sum(r["main_scope"] for r in registry),
        available_genes=sum(r["sequence_status"] == "available" for r in registry),
        region="annotated_gene_5prime", relative_interval=[-c["upstream"], c["downstream"]],
        coordinates="0-based half-open; first downstream base is [0,1); upstream last base [-1,0)",
        exact_sites=len(hits), fimo_jobs=len(jobs), background_gene_windows=bggenes))
    print(f"Prepared {len(prior)} prior genes; {len(inventory)//2} available; {sum(r['main_scope'] for r in registry)} in main scope; {len(jobs)} FIMO jobs.", flush=True)


def legacy_audit(c, out, hits, inventory, sequences):
    old = read_tsv(ROOT/"inputs/previous_upstream_exact_sites.tsv")
    oldseq = fasta(ROOT/"inputs/previous_upstream_raw.fa.gz")
    rows = []
    for r in inventory:
        if r["sequence_rule"] != "raw":
            continue
        g = r["gene"]
        seq = sequences["raw"][r["sequence_id"]]
        left, right = max(-1500, r["relative_start"]), min(0, r["relative_end"])
        current = seq[left-r["relative_start"]:right-r["relative_start"]]
        comparable = c["upstream"] >= 1500 and g in oldseq
        sequence_same = current == oldseq.get(g, "") if comparable else "not_comparable"
        for motif in CONSENSUS:
            prev = sorted((int(h["relative_start"]), int(h["relative_end"])) for h in old if h["gene"] == g and h["motif_id"] == motif)
            new = sorted((h["relative_start"], h["relative_end"]) for h in hits if h["gene"] == g and h["sequence_rule"] == "raw" and h["motif_id"] == motif and h["relative_start"] >= -1500 and h["relative_end"] <= 0)
            same = prev == new if comparable else "not_comparable"
            rows.append(dict(gene=g, motif_id=motif, comparable=comparable, upstream_sequence_identical=sequence_same,
                             upstream_sites_identical=same, old_count=len(prev), current_upstream_count=len(new)))
    write_tsv(out/"prepared/previous_upstream_comparison.tsv", rows)
    # Report actual sequence/coordinate differences; do not replace the current reference or checksum transfers.
    mismatch = [r for r in rows if r["comparable"] and (not r["upstream_sequence_identical"] or not r["upstream_sites_identical"])]
    if mismatch:
        print(f"WARNING: {len(mismatch)} motif/gene upstream comparisons differ from frozen Figure3; inspect previous_upstream_comparison.tsv.", flush=True)


def compute(c, out):
    out = check_contract(out, c)
    preflight(c, out)
    prepare(c, out)
    jobs = load_json(out/"prepared/jobs.json")
    exe = shutil.which(c["fimo"])
    def one(job):
        jd = out/"fimo"/job["job"]
        if (jd/"complete.json").exists():
            if not (jd/"output/fimo.tsv").is_file():
                raise RuntimeError("Completed job missing fimo.tsv: " + str(jd))
            return load_json(jd/"complete.json")
        jd.mkdir(parents=True, exist_ok=True)
        seq = fasta(job["fasta"])
        # Even if every position on both strands passes, the score store cannot fill.
        upper_bound = 2*sum(len(s) for s in seq.values())*len(job["motif_ids"])+1024
        maxstored = max(c["max_stored_scores"], upper_bound)
        command = [exe, "--oc", str(jd/"output"), "--bfile", job["background_file"],
                   "--motif-pseudo", str(job["motif_pseudo"]), "--thresh", str(job["reporting_p"]),
                   "--max-stored-scores", str(maxstored)]
        for mid in job["motif_ids"]:
            command += ["--motif", mid]
        command += [job["motif_file"], job["fasta"]]
        save_json(jd/"job.json", dict(job, command=command, max_stored_scores=maxstored,
                                     all_position_upper_bound=upper_bound, sharded=False))
        print("FIMO " + job["job"], flush=True)
        run_command(command, jd/"fimo.log")
        rows = fimo_rows(jd/"output/fimo.tsv")
        result = dict(job=job["job"], rows=len(rows), max_stored_scores=maxstored, completed=True)
        save_json(jd/"complete.json", result)
        return result
    with ThreadPoolExecutor(max_workers=min(c["workers"], len(jobs))) as pool:
        results = list(pool.map(one, jobs))
    write_tsv(out/"provenance/job_summary.tsv", results)
    summarize(c, out)


def summarize(c, out):
    out = check_contract(out, c)
    jobs = load_json(out/"prepared/jobs.json")
    reg = read_tsv(out/"prepared/gene_registry.tsv")
    meta = {(r["sequence_rule"], r["sequence_id"]):r for r in read_tsv(out/"prepared/sequence_metadata.tsv")}
    contexts = load_json(out/"prepared/feature_context.json")
    exact = read_tsv(out/"prepared/exact_sites.tsv")
    seqs = {rule:fasta(out/"prepared"/(rule+".fa")) for rule in ("raw", "CDS_masked")}
    annotations = {r["gene"]:r for r in reg}
    annotated = []
    for job in jobs:
        path = out/"fimo"/job["job"]
        if not (path/"complete.json").exists():
            raise RuntimeError("Incomplete FIMO job: " + job["job"])
        for raw in fimo_rows(path/"output/fimo.tsv"):
            r = meta[(job["sequence_rule"], raw["sequence_name"])]
            start, stop = int(raw["start"]), int(raw["stop"])
            co = genomic_site(r, start, stop, raw["strand"])
            word = seqs[job["sequence_rule"]][raw["sequence_name"]][start-1:stop]
            from .common import revcomp
            expected = revcomp(word) if raw["strand"] == "-" else word
            if expected != raw["matched_sequence"].upper():
                raise RuntimeError("FIMO matched sequence disagrees with extracted reference")
            pval, qval = float(raw["p-value"]), float(raw["q-value"])
            if not (0 <= pval <= 1 and 0 <= qval <= 1):
                raise ValueError("Invalid/missing FIMO p/q")
            ctx = contexts[r["gene"]]
            fc = feature_context(r, co, {r["chrom"]:IntervalIndex(ctx["cds"])},
                                 {r["chrom"]:IntervalIndex(ctx["neighbors"])}, {r["gene"]:ctx["features"]})
            annotated.append(dict(job=job["job"], model_type=job["model_type"], background=job["background"],
                gene=r["gene"], label=annotations[r["gene"]].get("label", ""), module=r.get("module", ""),
                main_scope=truth(r["main_scope"]), sequence_id=r["sequence_id"], sequence_rule=job["sequence_rule"],
                chrom=r["chrom"], gene_strand=r["gene_strand"], motif_id=raw["motif_id"],
                start1=start, stop1=stop, strand_relative_to_gene=raw["strand"], word_gene_orientation=word,
                matched_sequence=expected, score=float(raw["score"]), p_value=pval, q_value_native_FIMO=qval,
                p_below_1e4=pval < 1e-4, q_at_most_005=qval <= .05,
                exact_consensus=is_exact(raw["motif_id"], expected) if job["model_type"] == "synthetic_consensus" else "not_applicable",
                native_q_scan_scope=job["job"]+":all_available_prior_genes:motif="+raw["motif_id"],
                **co, **fc))
    fields = ["job", "model_type", "background", "gene", "label", "module", "main_scope", "sequence_id", "sequence_rule", "chrom", "gene_strand", "motif_id", "start1", "stop1", "strand_relative_to_gene", "word_gene_orientation", "matched_sequence", "score", "p_value", "q_value_native_FIMO", "p_below_1e4", "q_at_most_005", "exact_consensus", "native_q_scan_scope"] + SITE_FIELDS[11:]
    # Remove columns already present; preserve deterministic order for empty scans too.
    fields = list(dict.fromkeys(fields))
    write_tsv(out/"results/fimo_sites_all.tsv.gz", annotated, fields)
    exact_lookup = defaultdict(list)
    for h in exact:
        exact_lookup[(h["gene"], h["sequence_rule"], h["motif_id"])].append(h)
    fimo_lookup = defaultdict(list)
    for h in annotated:
        fimo_lookup[(h["job"], h["gene"], h["motif_id"])].append(h)
    summary = []
    for job in jobs:
        widths = {m:len(pattern) for m, pattern in CONSENSUS.items()} if job['model_type'] == 'synthetic_consensus' else {r['motif_id']:r['width'] for r in read_meme_inventory(job['motif_file'])}
        for g in reg:
            for motif in job["motif_ids"]:
                hs = fimo_lookup[(job["job"], g["gene"], motif)]
                exact_h = exact_lookup[(g["gene"], job["sequence_rule"], motif)]
                loci = {(h["genomic_start0"], h["genomic_end0"]) for h in hs}
                row = dict(gene=g["gene"], label=g.get("label", ""), module=g.get("module", ""),
                    main_scope=truth(g["main_scope"]), sequence_status=g["sequence_status"],
                    job=job["job"], model_type=job["model_type"], sequence_rule=job["sequence_rule"],
                    background=job["background"], motif_id=motif,
                    fimo_reported_loci=len(loci), fimo_p_below_1e4_loci=len({(h["genomic_start0"],h["genomic_end0"]) for h in hs if h["p_below_1e4"]}),
                    fimo_q_at_most_005_loci=len({(h["genomic_start0"],h["genomic_end0"]) for h in hs if h["q_at_most_005"]}),
                    best_reported_p=min((h["p_value"] for h in hs), default="NA"),
                    best_reported_native_q=min((h["q_value_native_FIMO"] for h in hs), default="NA"))
                for name, a, b in (("upstream_200", -200, 0), ("upstream_500", -500, 0),
                                  ("upstream_1500", -1500, 0), ("downstream_200", 0, 200),
                                  ("full_requested", -c["upstream"], c["downstream"])):
                    row["exact_"+name] = sum(a <= int(h["relative_start"]) and int(h["relative_end"]) <= b for h in exact_h) if job["model_type"] == "synthetic_consensus" else "not_applicable"
                row["exact_crosses_5prime"] = sum(h["region_zone"] == "crosses_gene_5prime" for h in exact_h) if job["model_type"] == "synthetic_consensus" else "not_applicable"
                gm = next((r for (rule, sid), r in meta.items() if rule == job["sequence_rule"] and r["gene"] == g["gene"]), None)
                width = widths[motif]
                sequence = seqs[job['sequence_rule']][gm['sequence_id']] if gm else ''
                valid_windows = sum(max(0, len(m.group())-width+1) for m in re.finditer('[ACGT]+', sequence))
                row.update(sequence_bp=gm['sequence_bp'] if gm else 'NA',
                           valid_ACGT_bp=gm['valid_ACGT_bp'] if gm else 'NA',
                           valid_windows_one_strand=valid_windows if gm else 'NA',
                           chromosome_clipped=gm['chromosome_clipped'] if gm else 'NA')
                if gm and valid_windows == 0:
                    row['sequence_status'] = 'no_valid_windows_for_motif'
                if g["sequence_status"] != "available":
                    for k in list(row):
                        if k.startswith(("fimo_", "exact_", "best_")):
                            row[k] = "NA"
                if gm and valid_windows == 0:
                    for k in list(row):
                        if k.startswith(('fimo_', 'exact_', 'best_')):
                            row[k] = 'NA'
                summary.append(row)
    write_tsv(out/"results/gene_summary_all.tsv", summary)
    write_tsv(out/"results/gene_summary_main21.tsv", [r for r in summary if r["main_scope"]], list(summary[0]))
    figure_sites = []
    for h in exact:
        if h["sequence_rule"] != "raw":
            continue
        g = annotations[h["gene"]]
        f = [r for r in fimo_lookup[("consensus_raw_promoter", h["gene"], h["motif_id"])]
             if r["start1"] == int(h["start1"]) and r["stop1"] == int(h["stop1"]) and r["exact_consensus"]]
        best = min(f, key=lambda x:x["p_value"]) if f else None
        figure_sites.append(dict(h, label=g.get("label", ""), module=g.get("module", ""), main_scope=truth(g["main_scope"]),
            fimo_reported=bool(best), fimo_score=best["score"] if best else "NA", fimo_p=best["p_value"] if best else "NA",
            fimo_native_q=best["q_value_native_FIMO"] if best else "NA",
            evidence="exact_reference_sequence_match;synthetic_PWM_score;not_binding_validation"))
    figfields = SITE_FIELDS + ["label", "module", "main_scope", "fimo_reported", "fimo_score", "fimo_p", "fimo_native_q", "evidence"]
    write_tsv(out/"results/figure3_sites_all45.tsv", figure_sites, figfields)
    write_tsv(out/"results/figure3_sites_main21.tsv", [r for r in figure_sites if r["main_scope"]], figfields)
    anchors = {r["gene"] for r in read_tsv(ROOT/"inputs/anchor_evidence_summary.tsv")}
    write_tsv(out/"results/anchor_sites.tsv", [r for r in figure_sites if r["gene"] in anchors], figfields)
    write_tsv(out/"results/anchor_summary.tsv", [r for r in summary if r["gene"] in anchors], list(summary[0]))
    exact_fimo_audit = []
    for job in jobs:
        if job["model_type"] != "synthetic_consensus":
            continue
        for motif in CONSENSUS:
            es = {(h["gene"], int(h["start1"]), int(h["stop1"])) for h in exact if h["sequence_rule"] == job["sequence_rule"] and h["motif_id"] == motif}
            fs = {(h["gene"], h["start1"], h["stop1"]) for h in annotated if h["job"] == job["job"] and h["motif_id"] == motif and h["exact_consensus"]}
            if fs-es:
                raise RuntimeError("FIMO consensus audit has a coordinate/matcher inconsistency")
            exact_fimo_audit.append(dict(job=job["job"], motif_id=motif, exact_loci=len(es),
                fimo_reported_exact_loci=len(fs), exact_loci_outside_fimo_report=len(es-fs),
                all_exact_loci_retained_in_figure_data=True))
    write_tsv(out/"results/exact_vs_fimo_audit.tsv", exact_fimo_audit)
    report = dict(PASS=True, prior_genes=len(reg), main_genes=sum(truth(r["main_scope"]) for r in reg),
                  available_genes=sum(r["sequence_status"] == "available" for r in reg),
                  reference_region=[-c["upstream"], c["downstream"]],
                  q_values="native FIMO; separate scan/motif families; no subset recomputation or cross-job pooling",
                  missing_sequence_is_not_zero=True, enrichment_test=False, binding_validation=False,
                  exact_sites_in_primary_raw=len(figure_sites), fimo_reported_rows=len(annotated), jobs=len(jobs))
    save_json(out/"RUN_SUMMARY.json", report)
    print("PASS: coordinates, exact/FIMO comparison, missingness, separate background and masking summaries.", flush=True)

