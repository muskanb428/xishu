#!/usr/bin/env python3
"""
rna_novel_biology_events_with_gtf.py

Adds optional GTF-based annotations to RNA-only event discovery:
  - region class: exonic / intronic / UTR / splice-site / intergenic
  - nearest gene (by distance to gene span) plus gene_id/gene_name/strand
  - integrates annotations into per-RNA TSV and multi-RNA TSV

This keeps the comparative RNA vs DNA logic (SNV/INS/DEL, optional softclips/junctions),
and adds a lightweight GTF index without extra dependencies.

Requirements:
  - pysam
  - BAMs indexed
  - reference FASTA indexed
  - optional GTF (plain text or .gz)

Example:
  python rna_novel_biology_events_with_gtf.py \
    --dna DNA.bam \
    --rna RNA_brain.bam RNA_liver.bam \
    --ref genome.fa \
    --gtf annotations.gtf.gz \
    --outdir out \
    --include-softclips --include-junctions --bed
"""

from __future__ import annotations

import argparse
import gzip
import math
import os
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Tuple

import pysam


# ----------------------------
# Data structures
# ----------------------------

@dataclass(frozen=True)
class EventKey:
    chrom: str
    pos1: int               # 1-based anchor position
    etype: str              # SNV, INS, DEL, SOFTCLIP, JUNCTION
    ref: str
    alt: str
    extra: str = ""         # softclip: "L:len" / "R:len"; junction: "donor-acceptor:strand"


@dataclass
class EventStats:
    # Evidence
    rna_depth: int = 0
    rna_alt: int = 0
    rna_alt_frac: float = 0.0

    dna_depth: int = 0
    dna_alt: int = 0
    dna_alt_frac: float = 0.0

    # QC / annotations
    avg_mapq: float = 0.0
    avg_baseq: float = 0.0
    alt_fwd: int = 0
    alt_rev: int = 0
    alt_readpos_mean: float = 0.0
    alt_readpos_end_frac: float = 0.0
    context: str = ""
    fisher_p: float = 1.0
    qual_phred: float = 0.0
    editing_hint: str = ""
    notes: str = ""

    # GTF annotations
    region: str = ""                 # EXON, UTR, SPLICE_SITE, INTRON, INTERGENIC
    gene_id: str = ""
    gene_name: str = ""
    gene_strand: str = ""
    nearest_gene_id: str = ""
    nearest_gene_name: str = ""
    nearest_gene_strand: str = ""
    dist_to_nearest_gene: int = 0    # 0 if within gene, else bp to nearest edge


# ----------------------------
# Small math helpers
# ----------------------------

def clamp(x: float, lo: float, hi: float) -> float:
    return lo if x < lo else hi if x > hi else x


def safe_div(n: float, d: float) -> float:
    return 0.0 if d == 0 else (n / d)


def phred_from_p(p: float, cap: float = 200.0) -> float:
    p = clamp(p, 1e-300, 1.0)
    return float(clamp(-10.0 * math.log10(p), 0.0, cap))


def log_choose(n: int, k: int) -> float:
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_exact_two_sided(a: int, b: int, c: int, d: int) -> float:
    r1 = a + b
    r2 = c + d
    c1 = a + c
    c2 = b + d
    n = r1 + r2
    if n == 0:
        return 1.0

    amin = max(0, c1 - r2)
    amax = min(c1, r1)

    def log_hypergeom_prob(x: int) -> float:
        return log_choose(c1, x) + log_choose(c2, r1 - x) - log_choose(n, r1)

    logp_obs = log_hypergeom_prob(a)

    p = 0.0
    for x in range(amin, amax + 1):
        lp = log_hypergeom_prob(x)
        if lp <= logp_obs + 1e-12:
            p += math.exp(lp)
    return clamp(p, 0.0, 1.0)


# ----------------------------
# IO helpers
# ----------------------------

def bam_label(path: str) -> str:
    base = os.path.basename(path)
    for ext in (".bam", ".cram"):
        if base.endswith(ext):
            return base[: -len(ext)]
    return base


def require_indexed_bam(path: str) -> None:
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    bai = path + ".bai"
    csi = os.path.splitext(path)[0] + ".csi"
    if not (os.path.exists(bai) or os.path.exists(csi)):
        raise FileNotFoundError(f"BAM index not found for {path}. Expected {bai} or {csi}.")


def require_indexed_fasta(path: str) -> None:
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    fai = path + ".fai"
    if not os.path.exists(fai):
        raise FileNotFoundError(f"FASTA index not found for {path}. Expected {fai}.")


# ----------------------------
# GTF indexing and annotation
# ----------------------------

@dataclass
class GeneRec:
    gene_id: str
    gene_name: str
    chrom: str
    start1: int
    end1: int
    strand: str


class GTFIndex:
    """
    Lightweight GTF index for point annotations:
      - gene spans per chrom
      - exon intervals per gene
      - UTR intervals per gene (if present in GTF)
      - splice-site boundaries derived from exon edges per gene

    The point annotation uses a 1-based coordinate.
    """

    def __init__(self, gtf_path: str, splice_window: int = 2):
        self.gtf_path = gtf_path
        self.splice_window = splice_window

        self.genes_by_chrom: Dict[str, List[GeneRec]] = defaultdict(list)

        # gene_id -> info and intervals
        self.gene_info: Dict[str, GeneRec] = {}
        self.exons_by_gene: Dict[str, List[Tuple[int, int]]] = defaultdict(list)  # 1-based inclusive
        self.utrs_by_gene: Dict[str, List[Tuple[int, int]]] = defaultdict(list)  # 1-based inclusive

        # derived after loading
        self._gene_starts_by_chrom: Dict[str, List[int]] = {}
        self._gene_ends_by_chrom: Dict[str, List[int]] = {}

        self._load()
        self._finalize()

    @staticmethod
    def _open_maybe_gz(path: str):
        if path.endswith(".gz"):
            return gzip.open(path, "rt", encoding="utf-8", errors="replace")
        return open(path, "rt", encoding="utf-8", errors="replace")

    @staticmethod
    def _parse_attrs(attr_field: str) -> Dict[str, str]:
        # Typical GTF attributes: key "value";
        # This parser is tolerant and grabs quoted values when present.
        attrs = {}
        for m in re.finditer(r'(\S+)\s+"([^"]*)"\s*;', attr_field):
            attrs[m.group(1)] = m.group(2)
        return attrs

    @staticmethod
    def _merge_intervals(intervals: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
        if not intervals:
            return []
        intervals = sorted(intervals)
        merged = [intervals[0]]
        for s, e in intervals[1:]:
            ps, pe = merged[-1]
            if s <= pe + 1:
                merged[-1] = (ps, max(pe, e))
            else:
                merged.append((s, e))
        return merged

    def _load(self) -> None:
        with self._open_maybe_gz(self.gtf_path) as f:
            for line in f:
                if not line or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9:
                    continue
                chrom, _, feature, start_s, end_s, _, strand, _, attrs_s = parts
                try:
                    start1 = int(start_s)
                    end1 = int(end_s)
                except ValueError:
                    continue
                if start1 > end1:
                    start1, end1 = end1, start1

                attrs = self._parse_attrs(attrs_s)
                gene_id = attrs.get("gene_id", "")
                if not gene_id:
                    continue
                gene_name = attrs.get("gene_name", attrs.get("gene", ""))

                # Gene record from feature "gene" if present, otherwise infer from seen features.
                if feature == "gene":
                    rec = GeneRec(gene_id=gene_id, gene_name=gene_name, chrom=chrom, start1=start1, end1=end1, strand=strand)
                    self.gene_info[gene_id] = rec
                elif gene_id not in self.gene_info:
                    rec = GeneRec(gene_id=gene_id, gene_name=gene_name, chrom=chrom, start1=start1, end1=end1, strand=strand)
                    self.gene_info[gene_id] = rec
                else:
                    # Expand gene span if needed
                    rec = self.gene_info[gene_id]
                    if chrom == rec.chrom:
                        if start1 < rec.start1 or end1 > rec.end1:
                            self.gene_info[gene_id] = GeneRec(
                                gene_id=rec.gene_id,
                                gene_name=rec.gene_name,
                                chrom=rec.chrom,
                                start1=min(rec.start1, start1),
                                end1=max(rec.end1, end1),
                                strand=rec.strand,
                            )

                # Collect intervals
                if feature == "exon":
                    self.exons_by_gene[gene_id].append((start1, end1))
                elif feature in ("UTR", "five_prime_utr", "three_prime_utr", "5UTR", "3UTR"):
                    self.utrs_by_gene[gene_id].append((start1, end1))

    def _finalize(self) -> None:
        # Merge intervals per gene
        for gid in list(self.exons_by_gene.keys()):
            self.exons_by_gene[gid] = self._merge_intervals(self.exons_by_gene[gid])
        for gid in list(self.utrs_by_gene.keys()):
            self.utrs_by_gene[gid] = self._merge_intervals(self.utrs_by_gene[gid])

        # Build per-chrom gene lists sorted by start, then ends list for binary search
        for gid, rec in self.gene_info.items():
            self.genes_by_chrom[rec.chrom].append(rec)
        for chrom in self.genes_by_chrom.keys():
            self.genes_by_chrom[chrom].sort(key=lambda r: r.start1)
            self._gene_starts_by_chrom[chrom] = [r.start1 for r in self.genes_by_chrom[chrom]]
            self._gene_ends_by_chrom[chrom] = [r.end1 for r in self.genes_by_chrom[chrom]]

    @staticmethod
    def _point_in_intervals(pos1: int, intervals: List[Tuple[int, int]]) -> bool:
        # intervals are merged and sorted
        # binary search for rightmost start <= pos1
        lo, hi = 0, len(intervals) - 1
        while lo <= hi:
            mid = (lo + hi) // 2
            s, e = intervals[mid]
            if pos1 < s:
                hi = mid - 1
            elif pos1 > e:
                lo = mid + 1
            else:
                return True
        return False

    @staticmethod
    def _nearest_gene(rec_list: List[GeneRec], pos1: int) -> Tuple[Optional[GeneRec], int]:
        """
        Return (nearest_gene, distance_to_span).
        distance is 0 if inside gene span, else distance to nearest edge.
        """
        if not rec_list:
            return None, 0

        # Binary search by start1 to find insertion point
        starts = [r.start1 for r in rec_list]
        lo, hi = 0, len(starts)
        while lo < hi:
            mid = (lo + hi) // 2
            if starts[mid] <= pos1:
                lo = mid + 1
            else:
                hi = mid
        i = lo  # first gene with start > pos1

        candidates = []
        if i > 0:
            candidates.append(rec_list[i - 1])
        if i < len(rec_list):
            candidates.append(rec_list[i])

        best = None
        best_dist = None
        for r in candidates:
            if r.start1 <= pos1 <= r.end1:
                return r, 0
            if pos1 < r.start1:
                dist = r.start1 - pos1
            else:
                dist = pos1 - r.end1
            if best_dist is None or dist < best_dist:
                best = r
                best_dist = dist
        return best, int(best_dist if best_dist is not None else 0)

    def annotate_point(self, chrom: str, pos1: int) -> Tuple[str, Optional[GeneRec], Optional[GeneRec], int]:
        """
        Returns:
          region, primary_gene (if within gene, else None),
          nearest_gene, dist_to_nearest_gene
        Region precedence:
          SPLICE_SITE > UTR > EXON > INTRON > INTERGENIC
        """
        recs = self.genes_by_chrom.get(chrom, [])
        nearest, dist = self._nearest_gene(recs, pos1)
        if nearest is None:
            return "INTERGENIC", None, None, 0

        # If not inside any gene, report intergenic and nearest
        if dist != 0:
            return "INTERGENIC", None, nearest, dist

        # Inside nearest gene span. Determine finer class.
        gid = nearest.gene_id
        exons = self.exons_by_gene.get(gid, [])
        utrs = self.utrs_by_gene.get(gid, [])

        in_exon = self._point_in_intervals(pos1, exons)
        if in_exon:
            # splice-site check around exon boundaries
            if self.splice_window > 0 and exons:
                for s, e in exons:
                    if abs(pos1 - s) <= self.splice_window or abs(pos1 - e) <= self.splice_window:
                        return "SPLICE_SITE", nearest, nearest, 0
            if utrs and self._point_in_intervals(pos1, utrs):
                return "UTR", nearest, nearest, 0
            return "EXON", nearest, nearest, 0

        # Not in exon but inside gene span
        return "INTRON", nearest, nearest, 0

    def annotate_event(self, k: EventKey, st: EventStats) -> None:
        """
        Annotate using anchor position. For junctions, also considers acceptor and chooses
        a "primary gene" if either end hits.
        """
        if k.etype == "JUNCTION":
            # extra format: "donor-acceptor:strand" with 1-based coords in string
            # We stored pos1 as donor1. Parse acceptor if possible.
            donor1 = k.pos1
            acceptor1 = None
            m = re.match(r"(\d+)-(\d+):([+-])", k.extra)
            if m:
                acceptor1 = int(m.group(2))

            region_d, gene_d, near_d, dist_d = self.annotate_point(k.chrom, donor1)
            if acceptor1 is not None:
                region_a, gene_a, near_a, dist_a = self.annotate_point(k.chrom, acceptor1)

                # Choose primary gene if either end is within a gene.
                if gene_d is not None:
                    region = region_d
                    gene = gene_d
                    near = near_d
                    dist = dist_d
                elif gene_a is not None:
                    region = region_a
                    gene = gene_a
                    near = near_a
                    dist = dist_a
                else:
                    # both intergenic, choose nearer end
                    if dist_a < dist_d:
                        region, gene, near, dist = region_a, gene_a, near_a, dist_a
                    else:
                        region, gene, near, dist = region_d, gene_d, near_d, dist_d

                # Add both-end info into notes for junctions
                st.notes = (st.notes + ";" if st.notes else "") + f"JX_DONOR_REGION={region_d};JX_ACCEPTOR_REGION={region_a}"
            else:
                region, gene, near, dist = region_d, gene_d, near_d, dist_d

        else:
            region, gene, near, dist = self.annotate_point(k.chrom, k.pos1)

        st.region = region

        if gene is not None:
            st.gene_id = gene.gene_id
            st.gene_name = gene.gene_name
            st.gene_strand = gene.strand

        if near is not None:
            st.nearest_gene_id = near.gene_id
            st.nearest_gene_name = near.gene_name
            st.nearest_gene_strand = near.strand
            st.dist_to_nearest_gene = dist
        else:
            st.nearest_gene_id = ""
            st.nearest_gene_name = ""
            st.nearest_gene_strand = ""
            st.dist_to_nearest_gene = 0


# ----------------------------
# DNA cache for fast site lookups
# ----------------------------

class DNACache:
    def __init__(self, dna_bam: pysam.AlignmentFile, ref: pysam.FastaFile, args: argparse.Namespace):
        self.dna_bam = dna_bam
        self.ref = ref
        self.args = args
        self.cache: Dict[Tuple[str, int], dict] = {}

    def get(self, chrom: str, pos0: int) -> dict:
        key = (chrom, pos0)
        if key in self.cache:
            return self.cache[key]

        out = {
            "depth": 0,
            "snv": defaultdict(int),
            "ins": defaultdict(int),
            "del": defaultdict(int),
            "mapq_sum": 0,
            "mapq_n": 0,
            "baseq_sum": 0,
            "baseq_n": 0,
        }

        try:
            it = self.dna_bam.pileup(
                chrom, pos0, pos0 + 1,
                truncate=True,
                stepper="samtools",
                min_base_quality=0,
                ignore_overlaps=False,
                ignore_orphans=True,
            )
        except ValueError:
            self.cache[key] = out
            return out

        ref_base = self.ref.fetch(chrom, pos0, pos0 + 1).upper()
        for col in it:
            if col.reference_pos != pos0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                    continue
                if aln.mapping_quality < self.args.min_mapq:
                    continue
                if aln.is_duplicate and self.args.skip_duplicates:
                    continue

                out["mapq_sum"] += aln.mapping_quality
                out["mapq_n"] += 1

                if pr.is_refskip:
                    continue

                if not pr.is_del and pr.query_position is not None:
                    out["depth"] += 1

                qpos = pr.query_position
                if qpos is None:
                    continue

                if pr.indel != 0:
                    if pr.indel > 0:
                        L = pr.indel
                        ins_seq = aln.query_sequence[qpos + 1: qpos + 1 + L].upper()
                        if ins_seq and len(ins_seq) == L:
                            out["ins"][ins_seq] += 1
                    else:
                        out["del"][-pr.indel] += 1

                if pr.indel == 0 and not pr.is_del:
                    base = aln.query_sequence[qpos].upper()
                    bq = aln.query_qualities[qpos] if aln.query_qualities is not None else 0
                    if bq < self.args.min_baseq:
                        continue
                    if base in "ACGT" and base != ref_base:
                        out["snv"][base] += 1
                        out["baseq_sum"] += bq
                        out["baseq_n"] += 1

        self.cache[key] = out
        return out


# ----------------------------
# Core scanning helpers
# ----------------------------

def fetch_context(ref: pysam.FastaFile, chrom: str, pos0: int, k: int) -> str:
    try:
        start = max(0, pos0 - k)
        end = pos0 + k + 1
        seq = ref.fetch(chrom, start, end).upper()
        anchor_idx = pos0 - start
        if 0 <= anchor_idx < len(seq):
            return seq[:anchor_idx] + "[" + seq[anchor_idx] + "]" + seq[anchor_idx + 1:]
        return seq
    except Exception:
        return ""


def readpos_fraction(aln: pysam.AlignedSegment, qpos: int) -> float:
    qlen = aln.query_length or 0
    if qlen <= 1:
        return 0.0
    return qpos / (qlen - 1)


# ----------------------------
# Scan SNV/INS/DEL
# ----------------------------

def scan_rna_small_events(
    rna_bam: pysam.AlignmentFile,
    dna_cache: DNACache,
    ref: pysam.FastaFile,
    args: argparse.Namespace,
) -> Dict[EventKey, EventStats]:
    events: Dict[EventKey, EventStats] = {}

    for chrom in rna_bam.references:
        try:
            pile = rna_bam.pileup(
                chrom,
                0,
                rna_bam.get_reference_length(chrom),
                truncate=False,
                stepper="samtools",
                min_base_quality=0,
                ignore_overlaps=False,
                ignore_orphans=True,
            )
        except (ValueError, OSError):
            continue

        for col in pile:
            pos0 = col.reference_pos
            if pos0 is None:
                continue

            ref_base = ref.fetch(chrom, pos0, pos0 + 1).upper()
            ctx = fetch_context(ref, chrom, pos0, args.context_k)

            rna_depth = 0
            mapq_sum = 0
            mapq_n = 0

            snv_counts = defaultdict(int)
            snv_bq_sum = defaultdict(int)
            snv_bq_n = defaultdict(int)
            snv_alt_fwd = defaultdict(int)
            snv_alt_rev = defaultdict(int)
            snv_readpos_sum = defaultdict(float)
            snv_readpos_n = defaultdict(int)
            snv_readpos_end = defaultdict(int)

            ins_counts = defaultdict(int)
            del_counts = defaultdict(int)

            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                    continue
                if aln.mapping_quality < args.min_mapq:
                    continue
                if aln.is_duplicate and args.skip_duplicates:
                    continue

                mapq_sum += aln.mapping_quality
                mapq_n += 1

                if pr.is_refskip:
                    continue

                qpos = pr.query_position
                if not pr.is_del and qpos is not None:
                    rna_depth += 1

                if qpos is None:
                    continue

                if pr.indel != 0:
                    if pr.indel > 0:
                        L = pr.indel
                        ins_seq = aln.query_sequence[qpos + 1: qpos + 1 + L].upper()
                        if ins_seq and len(ins_seq) == L:
                            ins_counts[ins_seq] += 1
                    else:
                        del_counts[-pr.indel] += 1

                if pr.indel == 0 and not pr.is_del:
                    base = aln.query_sequence[qpos].upper()
                    bq = aln.query_qualities[qpos] if aln.query_qualities is not None else 0
                    if bq < args.min_baseq:
                        continue
                    if base in "ACGT" and base != ref_base:
                        snv_counts[base] += 1
                        snv_bq_sum[base] += bq
                        snv_bq_n[base] += 1

                        if aln.is_reverse:
                            snv_alt_rev[base] += 1
                        else:
                            snv_alt_fwd[base] += 1

                        rp = readpos_fraction(aln, qpos)
                        snv_readpos_sum[base] += rp
                        snv_readpos_n[base] += 1
                        if rp <= args.read_end_window or rp >= (1.0 - args.read_end_window):
                            snv_readpos_end[base] += 1

            if rna_depth < args.min_depth_rna and args.drop_low_coverage:
                continue

            avg_mapq = safe_div(mapq_sum, mapq_n)
            dna = dna_cache.get(chrom, pos0)
            dna_depth = int(dna["depth"])

            # SNVs
            for alt_base, rna_alt in snv_counts.items():
                rna_alt_frac = safe_div(rna_alt, rna_depth)
                if rna_alt < args.min_alt_reads or rna_alt_frac < args.min_alt_frac:
                    continue

                dna_alt = int(dna["snv"].get(alt_base, 0))
                dna_alt_frac = safe_div(dna_alt, dna_depth) if dna_depth > 0 else 0.0
                if (dna_alt > args.dna_max_alt_reads) or (dna_alt_frac > args.dna_max_alt_frac):
                    continue

                rna_ref = max(0, rna_depth - rna_alt)
                dna_ref = max(0, dna_depth - dna_alt)
                p = fisher_exact_two_sided(rna_alt, rna_ref, dna_alt, dna_ref)
                fisher_q = phred_from_p(p, cap=200.0)

                avg_bq = safe_div(snv_bq_sum[alt_base], snv_bq_n[alt_base])
                alt_fwd = int(snv_alt_fwd[alt_base])
                alt_rev = int(snv_alt_rev[alt_base])
                rp_mean = safe_div(snv_readpos_sum[alt_base], snv_readpos_n[alt_base])
                rp_end_frac = safe_div(snv_readpos_end[alt_base], snv_readpos_n[alt_base])

                editing_hint = ""
                if ref_base == "A" and alt_base == "G":
                    editing_hint = "A>G"

                penalty = 1.0
                strand_total = alt_fwd + alt_rev
                if strand_total >= 6:
                    frac_fwd = safe_div(alt_fwd, strand_total)
                    if frac_fwd < args.strand_bias_floor or frac_fwd > (1.0 - args.strand_bias_floor):
                        penalty *= 0.6
                if rp_end_frac > args.read_end_bias_max:
                    penalty *= 0.5
                if avg_mapq < args.min_mapq + 5:
                    penalty *= 0.7
                if avg_bq < args.min_baseq + 5:
                    penalty *= 0.7
                if rna_depth < args.min_depth_rna:
                    penalty *= 0.7
                if dna_depth < args.min_depth_dna:
                    penalty *= 0.8

                qual = fisher_q * penalty

                notes = []
                if rna_depth < args.min_depth_rna:
                    notes.append("LOW_RNA_COV")
                if dna_depth < args.min_depth_dna:
                    notes.append("LOW_DNA_COV")
                if avg_mapq < args.min_mapq + 5:
                    notes.append("LOW_MAPQ")
                if rp_end_frac > args.read_end_bias_max:
                    notes.append("READ_END_BIAS")

                key = EventKey(chrom, pos0 + 1, "SNV", ref_base, alt_base, "")
                events[key] = EventStats(
                    rna_depth=rna_depth,
                    rna_alt=rna_alt,
                    rna_alt_frac=rna_alt_frac,
                    dna_depth=dna_depth,
                    dna_alt=dna_alt,
                    dna_alt_frac=dna_alt_frac,
                    avg_mapq=avg_mapq,
                    avg_baseq=avg_bq,
                    alt_fwd=alt_fwd,
                    alt_rev=alt_rev,
                    alt_readpos_mean=rp_mean,
                    alt_readpos_end_frac=rp_end_frac,
                    context=ctx,
                    fisher_p=p,
                    qual_phred=qual,
                    editing_hint=editing_hint,
                    notes=";".join(notes),
                )

            # Insertions
            for ins_seq, rna_alt in ins_counts.items():
                rna_alt_frac = safe_div(rna_alt, rna_depth)
                if rna_alt < args.min_alt_reads or rna_alt_frac < args.min_alt_frac:
                    continue

                dna_alt = int(dna["ins"].get(ins_seq, 0))
                dna_alt_frac = safe_div(dna_alt, dna_depth) if dna_depth > 0 else 0.0
                if (dna_alt > args.dna_max_alt_reads) or (dna_alt_frac > args.dna_max_alt_frac):
                    continue

                rna_ref = max(0, rna_depth - rna_alt)
                dna_ref = max(0, dna_depth - dna_alt)
                p = fisher_exact_two_sided(rna_alt, rna_ref, dna_alt, dna_ref)
                fisher_q = phred_from_p(p, cap=200.0)

                penalty = 1.0
                if avg_mapq < args.min_mapq + 5:
                    penalty *= 0.7
                if rna_depth < args.min_depth_rna:
                    penalty *= 0.7
                if dna_depth < args.min_depth_dna:
                    penalty *= 0.8

                qual = fisher_q * penalty

                key = EventKey(
                    chrom, pos0 + 1, "INS",
                    ref=ref_base,
                    alt=(ref_base + ins_seq),
                    extra=f"LEN:{len(ins_seq)}"
                )
                events[key] = EventStats(
                    rna_depth=rna_depth,
                    rna_alt=rna_alt,
                    rna_alt_frac=rna_alt_frac,
                    dna_depth=dna_depth,
                    dna_alt=dna_alt,
                    dna_alt_frac=dna_alt_frac,
                    avg_mapq=avg_mapq,
                    avg_baseq=0.0,
                    context=ctx,
                    fisher_p=p,
                    qual_phred=qual,
                    notes=";".join([x for x in [
                        "LOW_RNA_COV" if rna_depth < args.min_depth_rna else "",
                        "LOW_DNA_COV" if dna_depth < args.min_depth_dna else "",
                        "LOW_MAPQ" if avg_mapq < args.min_mapq + 5 else "",
                    ] if x]),
                )

            # Deletions
            for del_len, rna_alt in del_counts.items():
                rna_alt_frac = safe_div(rna_alt, rna_depth)
                if rna_alt < args.min_alt_reads or rna_alt_frac < args.min_alt_frac:
                    continue

                try:
                    deleted = ref.fetch(chrom, pos0 + 1, pos0 + 1 + del_len).upper()
                except Exception:
                    deleted = ""
                if len(deleted) != del_len:
                    continue

                dna_alt = int(dna["del"].get(del_len, 0))
                dna_alt_frac = safe_div(dna_alt, dna_depth) if dna_depth > 0 else 0.0
                if (dna_alt > args.dna_max_alt_reads) or (dna_alt_frac > args.dna_max_alt_frac):
                    continue

                rna_ref = max(0, rna_depth - rna_alt)
                dna_ref = max(0, dna_depth - dna_alt)
                p = fisher_exact_two_sided(rna_alt, rna_ref, dna_alt, dna_ref)
                fisher_q = phred_from_p(p, cap=200.0)

                penalty = 1.0
                if avg_mapq < args.min_mapq + 5:
                    penalty *= 0.7
                if rna_depth < args.min_depth_rna:
                    penalty *= 0.7
                if dna_depth < args.min_depth_dna:
                    penalty *= 0.8

                qual = fisher_q * penalty

                key = EventKey(
                    chrom, pos0 + 1, "DEL",
                    ref=(ref_base + deleted),
                    alt=ref_base,
                    extra=f"LEN:{del_len}"
                )
                events[key] = EventStats(
                    rna_depth=rna_depth,
                    rna_alt=rna_alt,
                    rna_alt_frac=rna_alt_frac,
                    dna_depth=dna_depth,
                    dna_alt=dna_alt,
                    dna_alt_frac=dna_alt_frac,
                    avg_mapq=avg_mapq,
                    avg_baseq=0.0,
                    context=ctx,
                    fisher_p=p,
                    qual_phred=qual,
                    notes=";".join([x for x in [
                        "LOW_RNA_COV" if rna_depth < args.min_depth_rna else "",
                        "LOW_DNA_COV" if dna_depth < args.min_depth_dna else "",
                        "LOW_MAPQ" if avg_mapq < args.min_mapq + 5 else "",
                    ] if x]),
                )

    return events


# ----------------------------
# Soft-clips
# ----------------------------

def scan_softclips(
    rna_bam: pysam.AlignmentFile,
    dna_bam: pysam.AlignmentFile,
    ref: pysam.FastaFile,
    args: argparse.Namespace,
) -> Dict[EventKey, EventStats]:
    tally = defaultdict(lambda: {
        "alt": 0, "den": 0,
        "mapq_sum": 0, "mapq_n": 0,
        "seqs": Counter(),
    })

    def add_clip(aln: pysam.AlignedSegment, chrom: str, pos0: int, side: str, L: int) -> None:
        k = (chrom, pos0, side, L)
        tally[k]["alt"] += 1
        tally[k]["den"] += 1
        tally[k]["mapq_sum"] += aln.mapping_quality
        tally[k]["mapq_n"] += 1
        qs = aln.query_sequence or ""
        clip_seq = (qs[:L] if side == "L" else qs[-L:]).upper()
        if clip_seq:
            tally[k]["seqs"][clip_seq] += 1

    for chrom in rna_bam.references:
        try:
            for aln in rna_bam.fetch(chrom):
                if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                    continue
                if aln.mapping_quality < args.min_mapq:
                    continue
                if aln.is_duplicate and args.skip_duplicates:
                    continue
                cig = aln.cigartuples or []
                if not cig:
                    continue

                if cig[0][0] == 4 and cig[0][1] >= args.min_softclip_len:
                    pos0 = aln.reference_start
                    if pos0 is not None:
                        add_clip(aln, chrom, pos0, "L", cig[0][1])

                if cig[-1][0] == 4 and cig[-1][1] >= args.min_softclip_len:
                    pos0 = (aln.reference_end - 1) if aln.reference_end is not None else None
                    if pos0 is not None and pos0 >= 0:
                        add_clip(aln, chrom, pos0, "R", cig[-1][1])
        except (ValueError, OSError):
            continue

    def dna_den_alt(chrom: str, pos0: int, side: str, L: int) -> Tuple[int, int]:
        den = 0
        alt = 0
        try:
            for aln in dna_bam.fetch(chrom, max(0, pos0 - 1), pos0 + 2):
                if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                    continue
                if aln.mapping_quality < args.min_mapq:
                    continue
                if aln.is_duplicate and args.skip_duplicates:
                    continue
                if aln.reference_start is None or aln.reference_end is None:
                    continue

                if side == "L":
                    if aln.reference_start != pos0:
                        continue
                else:
                    if (aln.reference_end - 1) != pos0:
                        continue

                den += 1
                cig = aln.cigartuples or []
                if not cig:
                    continue
                if side == "L" and cig[0][0] == 4 and cig[0][1] == L:
                    alt += 1
                if side == "R" and cig[-1][0] == 4 and cig[-1][1] == L:
                    alt += 1
        except ValueError:
            pass
        return den, alt

    events: Dict[EventKey, EventStats] = {}
    for (chrom, pos0, side, L), v in tally.items():
        rna_alt = int(v["alt"])
        rna_den = int(v["den"])
        if rna_den <= 0:
            continue
        rna_alt_frac = safe_div(rna_alt, rna_den)
        if rna_alt < args.min_alt_reads or rna_alt_frac < args.min_alt_frac:
            continue

        dna_den, dna_alt = dna_den_alt(chrom, pos0, side, L)
        dna_alt_frac = safe_div(dna_alt, dna_den) if dna_den > 0 else 0.0
        if (dna_alt > args.dna_max_alt_reads) or (dna_alt_frac > args.dna_max_alt_frac):
            continue

        rna_ref = max(0, rna_den - rna_alt)
        dna_ref = max(0, dna_den - dna_alt)
        p = fisher_exact_two_sided(rna_alt, rna_ref, dna_alt, dna_ref)
        fisher_q = phred_from_p(p, cap=200.0)

        avg_mapq = safe_div(v["mapq_sum"], v["mapq_n"])
        penalty = 1.0
        if avg_mapq < args.min_mapq + 5:
            penalty *= 0.7
        if rna_den < args.min_depth_rna:
            penalty *= 0.7
        if dna_den < args.min_depth_dna:
            penalty *= 0.8
        qual = fisher_q * penalty

        ctx = fetch_context(ref, chrom, pos0, args.context_k)

        top_seqs = v["seqs"].most_common(3)
        seq_note = ",".join([f"{s}:{c}" for s, c in top_seqs])

        key = EventKey(chrom, pos0 + 1, "SOFTCLIP", ".", ".", f"{side}:{L}")
        notes = []
        if rna_den < args.min_depth_rna:
            notes.append("LOW_RNA_COV")
        if dna_den < args.min_depth_dna:
            notes.append("LOW_DNA_COV")
        if avg_mapq < args.min_mapq + 5:
            notes.append("LOW_MAPQ")
        if seq_note:
            notes.append(f"TOP_CLIPSEQ={seq_note}")

        events[key] = EventStats(
            rna_depth=rna_den, rna_alt=rna_alt, rna_alt_frac=rna_alt_frac,
            dna_depth=dna_den, dna_alt=dna_alt, dna_alt_frac=dna_alt_frac,
            avg_mapq=avg_mapq, avg_baseq=0.0,
            context=ctx,
            fisher_p=p,
            qual_phred=qual,
            notes=";".join(notes),
        )

    return events


# ----------------------------
# Splice junctions
# ----------------------------

def scan_junctions(
    rna_bam: pysam.AlignmentFile,
    dna_bam: pysam.AlignmentFile,
    ref: pysam.FastaFile,
    args: argparse.Namespace,
) -> Dict[EventKey, EventStats]:
    junc = defaultdict(lambda: {"alt": 0, "mapq_sum": 0, "mapq_n": 0})

    for chrom in rna_bam.references:
        try:
            for aln in rna_bam.fetch(chrom):
                if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                    continue
                if aln.mapping_quality < args.min_mapq:
                    continue
                if aln.is_duplicate and args.skip_duplicates:
                    continue
                if not aln.cigartuples:
                    continue

                refpos = aln.reference_start
                if refpos is None:
                    continue

                strand = "-" if aln.is_reverse else "+"
                for op, length in aln.cigartuples:
                    if op in (0, 7, 8):
                        refpos += length
                    elif op == 3:
                        donor0 = refpos - 1
                        acceptor0 = refpos + length
                        refpos += length
                        if donor0 >= 0:
                            k = (chrom, donor0, acceptor0, strand)
                            junc[k]["alt"] += 1
                            junc[k]["mapq_sum"] += aln.mapping_quality
                            junc[k]["mapq_n"] += 1
                    elif op == 2:
                        refpos += length
                    else:
                        pass
        except (ValueError, OSError):
            continue

    def dna_junc_support(chrom: str, donor0: int, acceptor0: int) -> int:
        alt = 0
        start = max(0, donor0 - 5)
        end = acceptor0 + 5
        try:
            for aln in dna_bam.fetch(chrom, start, end):
                if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                    continue
                if aln.mapping_quality < args.min_mapq:
                    continue
                if aln.is_duplicate and args.skip_duplicates:
                    continue
                refpos = aln.reference_start
                if refpos is None or not aln.cigartuples:
                    continue
                for op, length in aln.cigartuples:
                    if op in (0, 7, 8):
                        refpos += length
                    elif op == 3:
                        d0 = refpos - 1
                        a0 = refpos + length
                        refpos += length
                        if d0 == donor0 and a0 == acceptor0:
                            alt += 1
                    elif op == 2:
                        refpos += length
        except ValueError:
            pass
        return alt

    events: Dict[EventKey, EventStats] = {}

    for (chrom, donor0, acceptor0, strand), v in junc.items():
        rna_alt = int(v["alt"])
        if rna_alt < args.min_junction_reads:
            continue

        rna_den = 0
        try:
            for col in rna_bam.pileup(chrom, donor0, donor0 + 1, truncate=True, stepper="samtools"):
                if col.reference_pos != donor0:
                    continue
                for pr in col.pileups:
                    aln = pr.alignment
                    if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                        continue
                    if aln.mapping_quality < args.min_mapq:
                        continue
                    if aln.is_duplicate and args.skip_duplicates:
                        continue
                    if pr.is_refskip or pr.is_del:
                        continue
                    if pr.query_position is not None:
                        rna_den += 1
        except ValueError:
            rna_den = 0

        rna_alt_frac = safe_div(rna_alt, rna_den) if rna_den > 0 else 1.0

        dna_alt = dna_junc_support(chrom, donor0, acceptor0)
        if dna_alt > args.dna_max_alt_reads:
            continue

        # Fisher on proxy depth
        if rna_den > 0:
            rna_ref = max(0, rna_den - rna_alt)
            dna_depth_proxy = max(args.min_depth_dna, 10)
            dna_ref = max(0, dna_depth_proxy - dna_alt)
            p = fisher_exact_two_sided(rna_alt, rna_ref, dna_alt, dna_ref)
        else:
            p = 1e-6

        fisher_q = phred_from_p(p, cap=200.0)
        avg_mapq = safe_div(v["mapq_sum"], v["mapq_n"])
        penalty = 1.0
        if avg_mapq < args.min_mapq + 5:
            penalty *= 0.7
        qual = fisher_q * penalty

        ctx = fetch_context(ref, chrom, donor0, args.context_k)

        extra = f"{donor0+1}-{acceptor0+1}:{strand}"
        key = EventKey(chrom, donor0 + 1, "JUNCTION", ".", ".", extra)

        notes = []
        if rna_den < args.min_depth_rna:
            notes.append("LOW_RNA_COV_PROXY")
        if avg_mapq < args.min_mapq + 5:
            notes.append("LOW_MAPQ")

        events[key] = EventStats(
            rna_depth=rna_den,
            rna_alt=rna_alt,
            rna_alt_frac=rna_alt_frac,
            dna_depth=0,
            dna_alt=dna_alt,
            dna_alt_frac=0.0,
            avg_mapq=avg_mapq,
            avg_baseq=0.0,
            context=ctx,
            fisher_p=p,
            qual_phred=qual,
            notes=";".join(notes),
        )

    return events


# ----------------------------
# Editing cluster post-pass
# ----------------------------

def annotate_editing_clusters(events: Dict[EventKey, EventStats], window_bp: int = 50) -> None:
    ag_sites_by_chrom = defaultdict(list)
    for k in events.keys():
        if k.etype == "SNV" and k.ref == "A" and k.alt == "G":
            ag_sites_by_chrom[k.chrom].append(k.pos1)

    for chrom, positions in ag_sites_by_chrom.items():
        positions.sort()
        j = 0
        for i, pos in enumerate(positions):
            while j < len(positions) and positions[j] < pos - window_bp:
                j += 1
            kptr = i
            while kptr + 1 < len(positions) and positions[kptr + 1] <= pos + window_bp:
                kptr += 1
            cluster = (kptr - j)
            ek = EventKey(chrom, pos, "SNV", "A", "G", "")
            if ek in events:
                hint = events[ek].editing_hint
                if hint:
                    events[ek].editing_hint = f"{hint};CLUSTER={cluster}"
                else:
                    events[ek].editing_hint = f"A>G;CLUSTER={cluster}"


# ----------------------------
# Output
# ----------------------------

TSV_HEADER = [
    "chrom", "pos1", "etype", "ref", "alt", "extra",
    "context",

    "region", "gene_id", "gene_name", "gene_strand",
    "nearest_gene_id", "nearest_gene_name", "nearest_gene_strand", "dist_to_nearest_gene",

    "rna_depth", "rna_alt", "rna_alt_frac",
    "dna_depth", "dna_alt", "dna_alt_frac",

    "avg_mapq", "avg_baseq",
    "alt_fwd", "alt_rev",
    "alt_readpos_mean", "alt_readpos_end_frac",

    "fisher_p", "qual_phred",
    "editing_hint",
    "notes",
]


def write_events_tsv(path: str, events: Dict[EventKey, EventStats]) -> None:
    with open(path, "w", encoding="utf-8") as f:
        f.write("\t".join(TSV_HEADER) + "\n")
        for k in sorted(events.keys(), key=lambda x: (x.chrom, x.pos1, x.etype, x.ref, x.alt, x.extra)):
            st = events[k]
            row = [
                k.chrom, str(k.pos1), k.etype, k.ref, k.alt, k.extra,
                st.context,

                st.region, st.gene_id, st.gene_name, st.gene_strand,
                st.nearest_gene_id, st.nearest_gene_name, st.nearest_gene_strand, str(st.dist_to_nearest_gene),

                str(st.rna_depth), str(st.rna_alt), f"{st.rna_alt_frac:.6f}",
                str(st.dna_depth), str(st.dna_alt), f"{st.dna_alt_frac:.6f}",

                f"{st.avg_mapq:.2f}", f"{st.avg_baseq:.2f}",
                str(st.alt_fwd), str(st.alt_rev),
                f"{st.alt_readpos_mean:.4f}", f"{st.alt_readpos_end_frac:.4f}",

                f"{st.fisher_p:.3e}", f"{st.qual_phred:.2f}",
                st.editing_hint,
                st.notes,
            ]
            f.write("\t".join(row) + "\n")


def write_bed(path: str, events: Dict[EventKey, EventStats]) -> None:
    with open(path, "w", encoding="utf-8") as f:
        for k in sorted(events.keys(), key=lambda x: (x.chrom, x.pos1, x.etype, x.ref, x.alt, x.extra)):
            st = events[k]
            start0 = k.pos1 - 1
            end0 = start0 + 1
            name = f"{k.etype}:{k.ref}>{k.alt}"
            if k.extra:
                name += f":{k.extra}"
            if st.gene_name:
                name += f":{st.gene_name}"
            score = int(clamp(st.qual_phred, 0.0, 1000.0))
            f.write(f"{k.chrom}\t{start0}\t{end0}\t{name}\t{score}\n")


def write_multi_rna_tsv(path: str, per_bam_events: Dict[str, Dict[EventKey, EventStats]], min_bams: int) -> None:
    idx: Dict[EventKey, List[Tuple[str, EventStats]]] = defaultdict(list)
    for bamname, evs in per_bam_events.items():
        for k, st in evs.items():
            idx[k].append((bamname, st))

    header = TSV_HEADER + [
        "rna_bams_supporting",
        "per_bam_rna_alt_frac",
        "per_bam_qual",
        "tissue_alt_frac_max",
        "tissue_alt_frac_median",
        "tissue_specificity_max_minus_median",
    ]
    with open(path, "w", encoding="utf-8") as f:
        f.write("\t".join(header) + "\n")
        for k in sorted(idx.keys(), key=lambda x: (x.chrom, x.pos1, x.etype, x.ref, x.alt, x.extra)):
            supporters = idx[k]
            if len(supporters) < min_bams:
                continue

            supporters_sorted = sorted(supporters, key=lambda x: x[0])
            bam_list = ",".join([b for b, _ in supporters_sorted])
            frac_list = ",".join([f"{b}:{st.rna_alt_frac:.4f}" for b, st in supporters_sorted])
            qual_list = ",".join([f"{b}:{st.qual_phred:.2f}" for b, st in supporters_sorted])

            fracs = sorted([st.rna_alt_frac for _, st in supporters_sorted])
            mx = fracs[-1]
            med = fracs[len(fracs) // 2] if fracs else 0.0
            spec = mx - med

            b0, st0 = supporters_sorted[0]
            row = [
                k.chrom, str(k.pos1), k.etype, k.ref, k.alt, k.extra,
                st0.context,

                st0.region, st0.gene_id, st0.gene_name, st0.gene_strand,
                st0.nearest_gene_id, st0.nearest_gene_name, st0.nearest_gene_strand, str(st0.dist_to_nearest_gene),

                str(st0.rna_depth), str(st0.rna_alt), f"{st0.rna_alt_frac:.6f}",
                str(st0.dna_depth), str(st0.dna_alt), f"{st0.dna_alt_frac:.6f}",

                f"{st0.avg_mapq:.2f}", f"{st0.avg_baseq:.2f}",
                str(st0.alt_fwd), str(st0.alt_rev),
                f"{st0.alt_readpos_mean:.4f}", f"{st0.alt_readpos_end_frac:.4f}",

                f"{st0.fisher_p:.3e}", f"{st0.qual_phred:.2f}",
                st0.editing_hint,
                st0.notes,

                bam_list, frac_list, qual_list,
                f"{mx:.6f}", f"{med:.6f}", f"{spec:.6f}",
            ]
            f.write("\t".join(row) + "\n")


# ----------------------------
# Main
# ----------------------------

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Discover RNA-only events vs matched DNA, with optional GTF annotations."
    )
    p.add_argument("--dna", required=True, help="DNA BAM (indexed).")
    p.add_argument("--rna", required=True, nargs="+", help="One or more RNA BAMs (indexed).")
    p.add_argument("--ref", required=True, help="Reference FASTA (indexed .fai).")
    p.add_argument("--outdir", required=True, help="Output directory.")
    p.add_argument("--bed", action="store_true", help="Also emit BED tracks per RNA BAM.")

    p.add_argument("--gtf", default=None, help="Optional GTF (can be .gz) for region and gene annotation.")
    p.add_argument("--splice-window", type=int, default=2,
                   help="bp window around exon boundaries labeled SPLICE_SITE (requires GTF).")

    p.add_argument("--include-softclips", action="store_true", help="Report recurrent softclip events.")
    p.add_argument("--include-junctions", action="store_true", help="Report splice junction events (CIGAR N).")

    p.add_argument("--min-mapq", type=int, default=20, help="Minimum mapping quality.")
    p.add_argument("--min-baseq", type=int, default=20, help="Minimum base quality for SNVs.")
    p.add_argument("--skip-duplicates", action="store_true", help="Ignore duplicate-marked reads.")

    p.add_argument("--min-depth-rna", type=int, default=10, help="RNA depth threshold used for flags/penalties.")
    p.add_argument("--min-depth-dna", type=int, default=10, help="DNA depth threshold used for flags/penalties.")
    p.add_argument("--drop-low-coverage", action="store_true",
                   help="Drop sites with RNA depth < --min-depth-rna instead of just penalizing them.")

    p.add_argument("--min-alt-reads", type=int, default=3, help="Min RNA alt reads to report.")
    p.add_argument("--min-alt-frac", type=float, default=0.10, help="Min RNA alt fraction to report.")

    p.add_argument("--dna-max-alt-reads", type=int, default=0, help="Max DNA alt reads allowed (RNA-only).")
    p.add_argument("--dna-max-alt-frac", type=float, default=0.01, help="Max DNA alt fraction allowed (RNA-only).")

    p.add_argument("--read-end-window", type=float, default=0.10,
                   help="Fraction of read considered 'end' for bias checks (0..0.5).")
    p.add_argument("--read-end-bias-max", type=float, default=0.70,
                   help="If > this fraction of alt reads are near ends, penalize.")
    p.add_argument("--strand-bias-floor", type=float, default=0.10,
                   help="If alt strand fraction < floor or > 1-floor, penalize (when enough reads).")

    p.add_argument("--context-k", type=int, default=10, help="Report +/-k bp reference context around anchor.")

    p.add_argument("--min-softclip-len", type=int, default=10, help="Minimum softclip length to consider.")
    p.add_argument("--min-junction-reads", type=int, default=5, help="Minimum junction-supporting reads.")

    p.add_argument("--multi-rna-min-bams", type=int, default=2,
                   help="In combined file, require event in at least this many RNA BAMs.")
    p.add_argument("--editing-cluster-window", type=int, default=50,
                   help="Window (bp) for A>G clustering annotation.")

    return p.parse_args()


def main() -> None:
    args = parse_args()

    require_indexed_bam(args.dna)
    for r in args.rna:
        require_indexed_bam(r)
    require_indexed_fasta(args.ref)

    os.makedirs(args.outdir, exist_ok=True)

    ref = pysam.FastaFile(args.ref)

    gtf_idx: Optional[GTFIndex] = None
    if args.gtf:
        if not os.path.exists(args.gtf):
            raise FileNotFoundError(args.gtf)
        gtf_idx = GTFIndex(args.gtf, splice_window=args.splice_window)

    per_bam_events: Dict[str, Dict[EventKey, EventStats]] = {}

    with pysam.AlignmentFile(args.dna, "rb") as dna_bam:
        for rna_path in args.rna:
            label = bam_label(rna_path)
            out_tsv = os.path.join(args.outdir, f"{label}.rna_only_events.tsv")
            out_bed = os.path.join(args.outdir, f"{label}.rna_only_events.bed")

            with pysam.AlignmentFile(rna_path, "rb") as rna_bam:
                dna_cache = DNACache(dna_bam=dna_bam, ref=ref, args=args)

                events = scan_rna_small_events(rna_bam, dna_cache, ref, args)

                if args.include_softclips:
                    sc = scan_softclips(rna_bam, dna_bam, ref, args)
                    for k, st in sc.items():
                        if k not in events:
                            events[k] = st

                if args.include_junctions:
                    jx = scan_junctions(rna_bam, dna_bam, ref, args)
                    for k, st in jx.items():
                        if k not in events:
                            events[k] = st

                annotate_editing_clusters(events, window_bp=args.editing_cluster_window)

                # GTF annotate
                if gtf_idx is not None:
                    for k, st in events.items():
                        gtf_idx.annotate_event(k, st)

                write_events_tsv(out_tsv, events)
                if args.bed:
                    write_bed(out_bed, events)

                per_bam_events[label] = events

    combined = os.path.join(args.outdir, "events_in_multiple_rna_bams.tsv")
    write_multi_rna_tsv(combined, per_bam_events, min_bams=args.multi_rna_min_bams)

    ref.close()


if __name__ == "__main__":
    main()
