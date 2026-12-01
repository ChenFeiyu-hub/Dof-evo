"""Strand-aware DAP peak/promoter intersection, adapted from the contributing author."""

from __future__ import annotations

import argparse

import bisect

import csv

import gzip

import json

import re

import sys

import traceback

from collections import Counter, defaultdict, deque

from dataclasses import dataclass

from datetime import datetime

from pathlib import Path

from typing import Iterable

UPSTREAM = 2000

DOWNSTREAM = 500

NONCODING_TERMS = (
    "rna", "lnc", "linc", "mirna", "trna", "rrna", "snrna", "snorna",
    "antisense", "noncoding", "non_coding", "novel_transcribed_region",
)

TAIR10_LENGTHS = {
    "Chr1": 30427671,
    "Chr2": 19698289,
    "Chr3": 23459830,
    "Chr4": 18585056,
    "Chr5": 26975502,
    "ChrC": 154478,
    "ChrM": 366924,
}

@dataclass(frozen=True)
class Gene:
    chrom: str
    start0: int
    end0: int
    strand: str
    gene_id: str
    name: str
    gene_type: str
    feature_type: str
    tss0: int
    tss_gff1: int
    promoter_start0: int
    promoter_end0: int

@dataclass
class GffData:
    genes: list[Gene]
    chromosome_lengths: dict[str, int]
    data_lines: int
    bad_lines: int
    fallback_lines: int
    excluded_features: Counter
    included_types: Counter

def open_text(path: Path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="strict", newline="")
    return path.open("r", encoding="utf-8", errors="strict", newline="")

def parse_attrs(text: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for item in text.strip().split(";"):
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
            attrs[key] = value
        elif " " in item:
            key, value = item.split(" ", 1)
            attrs[key] = value.strip().strip('"')
    return attrs

def classify_gene(feature: str, attrs: dict[str, str]) -> tuple[bool, str]:
    f = feature.lower()
    biotype = (attrs.get("biotype") or attrs.get("gene_biotype") or attrs.get("locus_type") or "").lower()
    if f in {"transposable_element_gene", "pseudogene"}:
        return False, "EXCLUDED_" + f.upper()
    if f == "ncrna_gene":
        return True, "NONCODING_GENE"
    if f != "gene":
        return False, "EXCLUDED_NON_GENE_FEATURE"
    if "transpos" in biotype:
        return False, "EXCLUDED_TRANSPOSON_GENE"
    if "pseudogene" in biotype:
        return False, "EXCLUDED_PSEUDOGENE"
    if biotype == "protein_coding" or not biotype:
        return True, "PROTEIN_CODING"
    if any(term in biotype for term in NONCODING_TERMS):
        return True, "NONCODING_GENE"
    return True, "OTHER_GENE"

def iter_gff_lines(path: Path):
    with gzip.open(path, "rb") as handle:
        for raw in handle:
            fallback = False
            try:
                line = raw.decode("utf-8")
            except UnicodeDecodeError:
                # Araport11 has a small number of mixed/undefined legacy bytes
                # in descriptive free text. Replacement is restricted to the
                # failed line; its ASCII GFF columns and ID/Parent keys remain
                # intact, and the complete line is retained for parsing.
                line = raw.decode("cp1252", errors="replace")
                fallback = True
            yield line.rstrip("\r\n"), fallback

def parse_gff(path: Path, assembly_key: str) -> GffData:
    allowed_chromosomes = {
        "TAIR10": {f"Chr{i}" for i in range(1, 6)},
        "B73V4": {str(i) for i in range(1, 11)},
        "B73V5": {f"chr{i}" for i in range(1, 11)},
    }[assembly_key]
    raw_genes: list[tuple] = []
    lengths: dict[str, int] = {}
    data_lines = bad_lines = fallback_lines = 0
    excluded = Counter()
    included = Counter()
    for line, fallback in iter_gff_lines(path):
        fallback_lines += int(fallback)
        if not line:
            continue
        if line.startswith("##sequence-region"):
            parts = line.split()
            if len(parts) >= 4:
                try:
                    lengths[parts[1]] = int(parts[3])
                except ValueError:
                    pass
            continue
        if line.startswith("#"):
            continue
        data_lines += 1
        cols = line.split("\t")
        if len(cols) != 9:
            bad_lines += 1
            continue
        chrom, _, feature, start_s, end_s, _, strand, _, attr_s = cols
        try:
            start1, end1 = int(start_s), int(end_s)
        except ValueError:
            bad_lines += 1
            continue
        attrs = parse_attrs(attr_s)
        if feature == "chromosome":
            lengths[chrom] = max(lengths.get(chrom, 0), end1)
        keep, gene_type = classify_gene(feature, attrs)
        if not keep:
            if feature in {"gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"}:
                excluded[gene_type] += 1
            continue
        if chrom not in allowed_chromosomes:
            excluded["EXCLUDED_OUTSIDE_PLANNED_CHROMOSOMES"] += 1
            continue
        # Ensembl v4 uses ID=gene:Zm... as an internal GFF namespace while
        # also providing the explicit canonical gene_id=Zm... attribute.
        # Prefer that declared gene_id; do not derive IDs by prefix editing.
        gene_id = attrs.get("gene_id") or attrs.get("ID") or ""
        if not gene_id or strand not in {"+", "-"}:
            excluded["EXCLUDED_MISSING_ID_OR_STRAND"] += 1
            continue
        name = attrs.get("symbol") or attrs.get("Name") or gene_id
        start0, end0 = start1 - 1, end1
        raw_genes.append((chrom, start0, end0, strand, gene_id, name, gene_type, feature))
        included[gene_type] += 1

    if assembly_key == "TAIR10":
        lengths.update(TAIR10_LENGTHS)
    missing_lengths = sorted({g[0] for g in raw_genes if g[0] not in lengths})
    if missing_lengths:
        raise ValueError(f"Missing chromosome lengths for {assembly_key}: {missing_lengths[:10]}")
    genes: list[Gene] = []
    for chrom, start0, end0, strand, gene_id, name, gene_type, feature in raw_genes:
        chrom_len = lengths[chrom]
        if strand == "+":
            tss0 = start0
            tss_gff1 = start0 + 1
            promoter_start0 = max(0, start0 - UPSTREAM)
            promoter_end0 = min(chrom_len, start0 + DOWNSTREAM)
        else:
            tss0 = end0
            tss_gff1 = end0
            promoter_start0 = max(0, end0 - DOWNSTREAM)
            promoter_end0 = min(chrom_len, end0 + UPSTREAM)
        if promoter_start0 >= promoter_end0:
            raise ValueError(f"Invalid promoter for {gene_id}: {promoter_start0}-{promoter_end0}")
        genes.append(Gene(chrom, start0, end0, strand, gene_id, name, gene_type, feature,
                          tss0, tss_gff1, promoter_start0, promoter_end0))
    return GffData(genes, lengths, data_lines, bad_lines, fallback_lines, excluded, included)

def make_promoter_index(genes: Iterable[Gene]):
    by_chrom: dict[str, list[Gene]] = defaultdict(list)
    for gene in genes:
        by_chrom[gene.chrom].append(gene)
    indexes = {}
    for chrom, items in by_chrom.items():
        items.sort(key=lambda g: (g.promoter_start0, g.promoter_end0, g.gene_id))
        indexes[chrom] = (items, [g.promoter_start0 for g in items])
    return indexes

def overlap_bp(a0: int, a1: int, b0: int, b1: int) -> int:
    return max(0, min(a1, b1) - max(a0, b0))

def mapping_records(source_id: str, mapping: dict):
    raw = mapping["raw"].get(source_id)
    if raw is None:
        return [{
            "final_id": "", "mapping_type": "SOURCE_NOT_IN_MAPPING", "eligible": "NO",
            "reason": "Source v4 Gene ID is absent from the official mapping.",
            "source_outdegree": 0, "target_indegree": 0, "exists_v5": "NOT_APPLICABLE",
        }]
    targets = raw["targets"]
    if not targets:
        return [{
            "final_id": "", "mapping_type": "UNMAPPED_EMPTY_TARGET", "eligible": "NO",
            "reason": "Source v4 Gene ID is present but its target cell is empty.",
            "source_outdegree": 0, "target_indegree": 0, "exists_v5": "NOT_APPLICABLE",
        }]
    mtype = mapping["source_type"][source_id]
    records = []
    for target in sorted(targets):
        exists = target in mapping["v5_gene_ids"]
        indegree = len(mapping["target_sources"][target])
        eligible = mtype == "ONE_TO_ONE" and exists
        if not exists:
            reason = "Official target ID is absent from the validated B73v5 GFF."
        elif mtype != "ONE_TO_ONE":
            reason = f"Global official mapping component is {mtype}; ambiguous relations are retained outside the main network."
        else:
            reason = "Global one-to-one official mapping and target exists in the validated B73v5 GFF."
        records.append({
            "final_id": target, "mapping_type": mtype, "eligible": "YES" if eligible else "NO",
            "reason": reason, "source_outdegree": len(targets), "target_indegree": indegree,
            "exists_v5": "YES" if exists else "NO",
        })
    return records

def annotate_one(row: dict[str, str], gff: GffData, chrom_map: dict[str, str], mapping: dict | None):
    peak_path = Path(row["Peak_file"])
    index = make_promoter_index(gff.genes)
    evidence: list[dict] = []
    stats = Counter()
    unknown_chroms = Counter()
    hit_peak_ids = set()
    multi_hit_max = 0
    per_peak_target_counts = Counter()
    opener = gzip.open if peak_path.suffix.lower() == ".gz" else open
    with opener(peak_path, "rt", encoding="utf-8", errors="strict", newline="") as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip() or line.startswith(('#', 'track', 'browser')):
                continue
            stats["total_peak_rows"] += 1
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 3:
                stats["invalid_peak_rows"] += 1
                continue
            chrom_raw = cols[0]
            try:
                start0, end0 = int(cols[1]), int(cols[2])
            except ValueError:
                stats["invalid_peak_rows"] += 1
                continue
            if start0 < 0 or end0 <= start0:
                stats["invalid_peak_rows"] += 1
                continue
            stats["valid_peak_rows"] += 1
            peak_id = cols[3] if len(cols) > 3 and cols[3] else f"{peak_path.name}:line{line_no}"
            peak_strand = cols[5] if len(cols) > 5 else "."
            chrom = chrom_map.get(chrom_raw)
            if chrom is None or chrom not in index:
                stats["unmapped_chromosome_peaks"] += 1
                unknown_chroms[chrom_raw] += 1
                continue
            stats["mapped_chromosome_peaks"] += 1
            genes, starts = index[chrom]
            lo = bisect.bisect_left(starts, max(0, start0 - (UPSTREAM + DOWNSTREAM)))
            hi = bisect.bisect_left(starts, end0)
            hits = [gene for gene in genes[lo:hi] if gene.promoter_end0 > start0 and gene.promoter_start0 < end0]
            if hits:
                hit_peak_ids.add(peak_id)
                stats["hit_peaks"] += 1
                per_peak_target_counts[peak_id] = len({g.gene_id for g in hits})
                multi_hit_max = max(multi_hit_max, per_peak_target_counts[peak_id])
            else:
                stats["no_hit_peaks"] += 1
            for gene in hits:
                ov = overlap_bp(start0, end0, gene.promoter_start0, gene.promoter_end0)
                if ov <= 0:
                    raise AssertionError("Non-overlap passed interval test")
                maps = mapping_records(gene.gene_id, mapping) if mapping else [{
                    "final_id": gene.gene_id, "mapping_type": "DIRECT_SAME_ASSEMBLY", "eligible": "YES",
                    "reason": "Peak and annotation use the final target assembly.", "source_outdegree": 1,
                    "target_indegree": 1, "exists_v5": "YES",
                }]
                for m in maps:
                    evidence.append({
                        "Species": row["Species"], "TF_ID": row["TF_reference_ID"], "TF_name": row["TF"],
                        "TF_reference_symbol": row["Reference_gene_symbol"], "Target_source_ID": gene.gene_id,
                        "Target_final_ID": m["final_id"], "Target_gene_name": gene.name,
                        "Target_gene_type": gene.gene_type, "Dataset": row["Dataset"],
                        "Sample_or_Replicate": row["Replicate"], "Evidence_source": "PROMOTER_OVERLAP",
                        "Genome_assembly": row["Genome_assembly"], "Annotation_version": row["Annotation_version"],
                        "Peak_file": str(peak_path), "Peak_ID": peak_id, "Peak_chrom_original": chrom_raw,
                        "Peak_chrom_annotation": chrom, "Peak_start0": start0, "Peak_end0": end0,
                        "Peak_strand": peak_strand, "Gene_strand": gene.strand, "Gene_start0": gene.start0,
                        "Gene_end0": gene.end0, "TSS_GFF_1based": gene.tss_gff1,
                        "TSS_0based_boundary": gene.tss0, "Promoter_start0": gene.promoter_start0,
                        "Promoter_end0": gene.promoter_end0, "Overlap_bp": ov,
                        "Mapping_type": m["mapping_type"], "Main_network_eligible": m["eligible"],
                        "Mapping_reason": m["reason"],
                    })
    stats["peak_gene_source_relations"] = len({(e["Peak_ID"], e["Target_source_ID"]) for e in evidence})
    stats["evidence_rows_after_mapping_expansion"] = len(evidence)
    stats["unique_source_targets"] = len({e["Target_source_ID"] for e in evidence})
    stats["unique_final_targets_eligible"] = len({e["Target_final_ID"] for e in evidence if e["Main_network_eligible"] == "YES" and e["Target_final_ID"]})
    stats["max_source_targets_per_peak"] = multi_hit_max
    return evidence, stats, unknown_chroms
