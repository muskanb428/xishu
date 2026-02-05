#!/usr/bin/env python3
"""
rna_specific_events.py

Find RNA-read events (SNVs, insertions, deletions, soft-clips) present in RNA BAM(s)
but not supported in the matched DNA BAM (same individual, same reference).

Outputs:
  1) One TSV per RNA BAM with event-level details.
  2) One combined TSV listing events observed in >=2 RNA BAMs (and not in DNA),
     including which RNA BAMs support them and their per-BAM stats.

Requires:
  - pysam  (pip install pysam)
  - Coordinate-sorted, indexed BAMs (.bai) and reference FASTA indexed (.fai)

Notes:
  - This is not a full variant caller. It is a comparative evidence scanner.
  - “Quality” here is a heuristic Phred-like score that downranks low depth and poor mapping quality,
    and downranks events with any measurable DNA support.

Example:
  python rna_specific_events.py \
    --dna DNA.bam \
    --rna RNA_brain.bam RNA_liver.bam \
    --ref genome.fa \
    --outdir out \
    --min-alt-reads 3 --min-alt-frac 0.1 --dna-max-alt-frac 0.01
"""

from __future__ import annotations

import argparse
import math
import os
from collections import defaultdict
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Tuple

import pysam


# ----------------------------
# Data structures
# ----------------------------

@dataclass(frozen=True)
class EventKey:
    chrom: str
    pos1: int              # 1-based position (VCF-like anchor for indels)
    etype: str             # "SNV", "INS", "DEL", "SOFTCLIP"
    ref: str
    alt: str
    extra: str = ""        # for softclip: "L:len" or "R:len"


@dataclass
class EventStats:
    rna_depth: int = 0
    rna_alt: int = 0
    rna_alt_frac: float = 0.0
    dna_depth: int = 0
    dna_alt: int = 0
    dna_alt_frac: float = 0.0
    avg_mapq: float = 0.0
    avg_baseq: float = 0.0
    qual_phred: float = 0.0
    notes: str = ""


# ----------------------------
# Helpers
# ----------------------------

def clamp(x: float, lo: float, hi: float) -> float:
    return lo if x < lo else hi if x > hi else x


def safe_div(n: float, d: float) -> float:
    return 0.0 if d == 0 else (n / d)


def phred_from_perr(p_err: float, cap: float = 99.0) -> float:
    p_err = clamp(p_err, 1e-12, 1.0)
    q = -10.0 * math.log10(p_err)
    return float(clamp(q, 0.0, cap))


def heuristic_event_quality(
    *,
    rna_depth: int,
    rna_alt: int,
    dna_depth: int,
    dna_alt: int,
    avg_mapq: float,
    avg_baseq: float,
    etype: str,
) -> float:
    """
    Heuristic Phred-like score for an "RNA-only" event.

    Intuition:
      - higher RNA alt fraction + higher RNA depth + higher MAPQ increases confidence
      - any DNA alt fraction decreases confidence
      - low coverage and low mapping quality penalized
    """
    if rna_depth <= 0 or rna_alt <= 0:
        return 0.0

    rna_alt_frac = safe_div(rna_alt, rna_depth)
    dna_alt_frac = safe_div(dna_alt, dna_depth) if dna_depth > 0 else 0.0

    depth_factor = 1.0 - math.exp(-rna_depth / 10.0)  # rises quickly, saturates
    mapq_factor = clamp(avg_mapq / 60.0, 0.0, 1.0)

    if etype == "SNV":
        baseq_factor = clamp(avg_baseq / 40.0, 0.0, 1.0)
    else:
        # indels/softclips do not have a clean baseQ analog; keep neutral-ish
        baseq_factor = 0.85

    # Favor "RNA-only": punish any DNA support
    dna_clean_factor = 1.0 - clamp(dna_alt_frac, 0.0, 1.0)

    # Combine into a confidence in [0,1]
    conf = rna_alt_frac * depth_factor * mapq_factor * baseq_factor * dna_clean_factor
    conf = clamp(conf, 0.0, 1.0)

    # Convert to p_err: more reads supporting means smaller error
    # This is not a real p-value; it is a stability heuristic.
    p_err = (1.0 - conf) * (1.0 / (1.0 + rna_alt))
    return phred_from_perr(p_err)


def bam_label(path: str) -> str:
    base = os.path.basename(path)
    for ext in [".bam", ".cram"]:
        if base.endswith(ext):
            return base[: -len(ext)]
    return base


def require_indexed_bam(path: str) -> None:
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    # pysam will raise if not indexed when needed; but do a friendly check
    bai = path + ".bai"
    csi = os.path.splitext(path)[0] + ".csi"
    if not (os.path.exists(bai) or os.path.exists(csi)):
        raise FileNotFoundError(
            f"BAM index not found for {path}. Expected {bai} or {csi}."
        )


def require_indexed_fasta(path: str) -> None:
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    fai = path + ".fai"
    if not os.path.exists(fai):
        raise FileNotFoundError(f"FASTA index not found for {path}. Expected {fai}.")


# ----------------------------
# DNA evidence cache per position
# ----------------------------

class DNAPileupCache:
    """
    Cache DNA allele counts per (chrom, pos0) to avoid repeated pileups for many RNA events at same site.
    Stores:
      - depth (filtered)
      - snv_counts: dict base->count
      - ins_counts: dict inserted_seq->count (insert after pos0)
      - del_counts: dict del_len->count (deletion after pos0)
      - mapq_sum, mapq_n
      - baseq_sum, baseq_n for SNV observations
    """

    def __init__(self, dna_bam: pysam.AlignmentFile, ref: pysam.FastaFile, args: argparse.Namespace):
        self.dna_bam = dna_bam
        self.ref = ref
        self.args = args
        self.cache: Dict[Tuple[str, int], dict] = {}

    def get(self, chrom: str, pos0: int) -> dict:
        key = (chrom, pos0)
        if key in self.cache:
            return self.cache[key]

        # Compute pileup at exactly pos0
        out = {
            "depth": 0,
            "snv_counts": defaultdict(int),
            "ins_counts": defaultdict(int),
            "del_counts": defaultdict(int),
            "mapq_sum": 0,
            "mapq_n": 0,
            "baseq_sum": 0,
            "baseq_n": 0,
        }

        try:
            it = self.dna_bam.pileup(
                chrom,
                pos0,
                pos0 + 1,
                truncate=True,
                stepper="samtools",
                min_base_quality=0,
                ignore_overlaps=False,
                ignore_orphans=True,
            )
        except ValueError:
            # chrom missing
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

                # For depth: count reads that actually cover the reference base (not deletions)
                if not pr.is_del and pr.query_position is not None:
                    out["depth"] += 1

                qpos = pr.query_position
                if qpos is None:
                    continue

                # Indel after this reference position
                if pr.indel != 0:
                    if pr.indel > 0:
                        ins_len = pr.indel
                        ins_seq = aln.query_sequence[qpos + 1 : qpos + 1 + ins_len].upper()
                        if ins_seq and len(ins_seq) == ins_len:
                            out["ins_counts"][ins_seq] += 1
                    else:
                        del_len = -pr.indel
                        out["del_counts"][del_len] += 1

                # SNV at this position
                if pr.indel == 0 and not pr.is_del:
                    base = aln.query_sequence[qpos].upper()
                    bq = aln.query_qualities[qpos] if aln.query_qualities is not None else 0
                    if bq < self.args.min_baseq:
                        continue
                    if base in "ACGT" and base != ref_base:
                        out["snv_counts"][base] += 1
                        out["baseq_sum"] += bq
                        out["baseq_n"] += 1

        self.cache[key] = out
        return out


# ----------------------------
# Event discovery in RNA pileup (SNV/INS/DEL)
# ----------------------------

def scan_rna_variants(
    rna_bam: pysam.AlignmentFile,
    dna_cache: DNAPileupCache,
    ref: pysam.FastaFile,
    args: argparse.Namespace,
) -> Dict[EventKey, EventStats]:
    events: Dict[EventKey, EventStats] = {}

    chroms = list(rna_bam.references)
    for chrom in chroms:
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

            # Collect RNA evidence at this column
            ref_base = ref.fetch(chrom, pos0, pos0 + 1).upper()

            rna_depth = 0
            mapq_sum = 0
            mapq_n = 0
            # SNVs base->(count, baseq_sum)
            snv_counts = defaultdict(int)
            snv_baseq_sum = defaultdict(int)
            snv_baseq_n = defaultdict(int)
            # Indels
            ins_counts = defaultdict(int)     # inserted_seq->count
            del_counts = defaultdict(int)     # del_len->count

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

                # Indels after this position
                if pr.indel != 0:
                    if pr.indel > 0:
                        ins_len = pr.indel
                        ins_seq = aln.query_sequence[qpos + 1 : qpos + 1 + ins_len].upper()
                        if ins_seq and len(ins_seq) == ins_len:
                            ins_counts[ins_seq] += 1
                    else:
                        del_len = -pr.indel
                        del_counts[del_len] += 1

                # SNVs
                if pr.indel == 0 and not pr.is_del:
                    base = aln.query_sequence[qpos].upper()
                    bq = aln.query_qualities[qpos] if aln.query_qualities is not None else 0
                    if bq < args.min_baseq:
                        continue
                    if base in "ACGT" and base != ref_base:
                        snv_counts[base] += 1
                        snv_baseq_sum[base] += bq
                        snv_baseq_n[base] += 1

            if rna_depth < args.min_depth_rna and args.drop_low_coverage:
                continue

            avg_mapq = safe_div(mapq_sum, mapq_n)

            # Evaluate SNV events
            for alt_base, alt_count in snv_counts.items():
                alt_frac = safe_div(alt_count, rna_depth)
                if alt_count < args.min_alt_reads or alt_frac < args.min_alt_frac:
                    continue

                dna = dna_cache.get(chrom, pos0)
                dna_depth = int(dna["depth"])
                dna_alt = int(dna["snv_counts"].get(alt_base, 0))
                dna_alt_frac = safe_div(dna_alt, dna_depth) if dna_depth > 0 else 0.0

                # Decide RNA-only
                if (dna_alt > args.dna_max_alt_reads) or (dna_alt_frac > args.dna_max_alt_frac):
                    continue

                avg_bq = safe_div(snv_baseq_sum[alt_base], snv_baseq_n[alt_base])
                qual = heuristic_event_quality(
                    rna_depth=rna_depth, rna_alt=alt_count,
                    dna_depth=dna_depth, dna_alt=dna_alt,
                    avg_mapq=avg_mapq, avg_baseq=avg_bq,
                    etype="SNV"
                )

                notes = []
                if rna_depth < args.min_depth_rna:
                    notes.append("LOW_RNA_COV")
                if avg_mapq < args.min_mapq + 5:
                    notes.append("LOW_MAPQ")
                if dna_depth < args.min_depth_dna:
                    notes.append("LOW_DNA_COV")

                key = EventKey(
                    chrom=chrom,
                    pos1=pos0 + 1,
                    etype="SNV",
                    ref=ref_base,
                    alt=alt_base,
                    extra=""
                )
                st = EventStats(
                    rna_depth=rna_depth,
                    rna_alt=alt_count,
                    rna_alt_frac=alt_frac,
                    dna_depth=dna_depth,
                    dna_alt=dna_alt,
                    dna_alt_frac=dna_alt_frac,
                    avg_mapq=avg_mapq,
                    avg_baseq=avg_bq,
                    qual_phred=qual,
                    notes=";".join(notes)
                )
                events[key] = st

            # Evaluate insertion events
            for ins_seq, ins_count in ins_counts.items():
                alt_frac = safe_div(ins_count, rna_depth)
                if ins_count < args.min_alt_reads or alt_frac < args.min_alt_frac:
                    continue

                dna = dna_cache.get(chrom, pos0)
                dna_depth = int(dna["depth"])
                dna_alt = int(dna["ins_counts"].get(ins_seq, 0))
                dna_alt_frac = safe_div(dna_alt, dna_depth) if dna_depth > 0 else 0.0

                if (dna_alt > args.dna_max_alt_reads) or (dna_alt_frac > args.dna_max_alt_frac):
                    continue

                ref_anchor = ref_base
                alt = ref_base + ins_seq
                qual = heuristic_event_quality(
                    rna_depth=rna_depth, rna_alt=ins_count,
                    dna_depth=dna_depth, dna_alt=dna_alt,
                    avg_mapq=avg_mapq, avg_baseq=0.0,
                    etype="INS"
                )

                notes = []
                if rna_depth < args.min_depth_rna:
                    notes.append("LOW_RNA_COV")
                if avg_mapq < args.min_mapq + 5:
                    notes.append("LOW_MAPQ")
                if dna_depth < args.min_depth_dna:
                    notes.append("LOW_DNA_COV")

                key = EventKey(
                    chrom=chrom,
                    pos1=pos0 + 1,
                    etype="INS",
                    ref=ref_anchor,
                    alt=alt,
                    extra=f"LEN:{len(ins_seq)}"
                )
                events[key] = EventStats(
                    rna_depth=rna_depth,
                    rna_alt=ins_count,
                    rna_alt_frac=alt_frac,
                    dna_depth=dna_depth,
                    dna_alt=dna_alt,
                    dna_alt_frac=dna_alt_frac,
                    avg_mapq=avg_mapq,
                    avg_baseq=0.0,
                    qual_phred=qual,
                    notes=";".join(notes)
                )

            # Evaluate deletion events
            for del_len, del_count in del_counts.items():
                alt_frac = safe_div(del_count, rna_depth)
                if del_count < args.min_alt_reads or alt_frac < args.min_alt_frac:
                    continue

                # Fetch deleted sequence (after anchor base)
                # Deletion length is number of bases deleted after pos0.
                try:
                    deleted = ref.fetch(chrom, pos0 + 1, pos0 + 1 + del_len).upper()
                except Exception:
                    deleted = ""

                if len(deleted) != del_len:
                    continue

                dna = dna_cache.get(chrom, pos0)
                dna_depth = int(dna["depth"])
                dna_alt = int(dna["del_counts"].get(del_len, 0))
                dna_alt_frac = safe_div(dna_alt, dna_depth) if dna_depth > 0 else 0.0

                if (dna_alt > args.dna_max_alt_reads) or (dna_alt_frac > args.dna_max_alt_frac):
                    continue

                ref_allele = ref_base + deleted
                alt_allele = ref_base
                qual = heuristic_event_quality(
                    rna_depth=rna_depth, rna_alt=del_count,
                    dna_depth=dna_depth, dna_alt=dna_alt,
                    avg_mapq=avg_mapq, avg_baseq=0.0,
                    etype="DEL"
                )

                notes = []
                if rna_depth < args.min_depth_rna:
                    notes.append("LOW_RNA_COV")
                if avg_mapq < args.min_mapq + 5:
                    notes.append("LOW_MAPQ")
                if dna_depth < args.min_depth_dna:
                    notes.append("LOW_DNA_COV")

                key = EventKey(
                    chrom=chrom,
                    pos1=pos0 + 1,
                    etype="DEL",
                    ref=ref_allele,
                    alt=alt_allele,
                    extra=f"LEN:{del_len}"
                )
                events[key] = EventStats(
                    rna_depth=rna_depth,
                    rna_alt=del_count,
                    rna_alt_frac=alt_frac,
                    dna_depth=dna_depth,
                    dna_alt=dna_alt,
                    dna_alt_frac=dna_alt_frac,
                    avg_mapq=avg_mapq,
                    avg_baseq=0.0,
                    qual_phred=qual,
                    notes=";".join(notes)
                )

    return events


# ----------------------------
# Soft-clip scanning
# ----------------------------

def softclip_den_alt_for_site(
    bam: pysam.AlignmentFile,
    chrom: str,
    pos0: int,
    side: str,
    target_len: int,
    args: argparse.Namespace,
) -> Tuple[int, int, float]:
    """
    Denominator: reads that start (L) or end (R) at the anchor position.
    Numerator: among those, reads with a softclip on that side of exact target_len.
    Returns (den, alt, avg_mapq)
    """
    den = 0
    alt = 0
    mapq_sum = 0
    mapq_n = 0

    try:
        # Fetch reads overlapping pos0. We filter by start/end at pos0 for denominator.
        for aln in bam.fetch(chrom, max(0, pos0 - 1), pos0 + 2):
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
            mapq_sum += aln.mapping_quality
            mapq_n += 1

            cig = aln.cigartuples or []
            if not cig:
                continue
            if side == "L":
                if cig[0][0] == 4 and cig[0][1] == target_len:
                    alt += 1
            else:
                if cig[-1][0] == 4 and cig[-1][1] == target_len:
                    alt += 1
    except ValueError:
        pass

    avg_mapq = safe_div(mapq_sum, mapq_n)
    return den, alt, avg_mapq


def scan_softclips_rna_only(
    rna_bam: pysam.AlignmentFile,
    dna_bam: pysam.AlignmentFile,
    args: argparse.Namespace,
) -> Dict[EventKey, EventStats]:
    """
    Scan RNA reads and collect recurrent softclip events.
    Compare against DNA at same site and clip length.
    """
    # First collect RNA softclip tallies per site
    # key: (chrom, pos0, side, len) -> alt_count, den_count, mapq_sum, mapq_n
    tallies = defaultdict(lambda: {"alt": 0, "den": 0, "mapq_sum": 0, "mapq_n": 0})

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

                # Left clip
                if cig[0][0] == 4 and cig[0][1] >= args.min_softclip_len:
                    pos0 = aln.reference_start
                    if pos0 is not None:
                        L = cig[0][1]
                        k = (chrom, pos0, "L", L)
                        tallies[k]["den"] += 1
                        tallies[k]["alt"] += 1
                        tallies[k]["mapq_sum"] += aln.mapping_quality
                        tallies[k]["mapq_n"] += 1

                # Right clip
                if cig[-1][0] == 4 and cig[-1][1] >= args.min_softclip_len:
                    pos0 = (aln.reference_end - 1) if aln.reference_end is not None else None
                    if pos0 is not None and pos0 >= 0:
                        L = cig[-1][1]
                        k = (chrom, pos0, "R", L)
                        tallies[k]["den"] += 1
                        tallies[k]["alt"] += 1
                        tallies[k]["mapq_sum"] += aln.mapping_quality
                        tallies[k]["mapq_n"] += 1
        except (ValueError, OSError):
            continue

    events: Dict[EventKey, EventStats] = {}

    # Evaluate RNA-only softclips by checking DNA at same site/len
    for (chrom, pos0, side, L), v in tallies.items():
        rna_den = int(v["den"])
        rna_alt = int(v["alt"])
        if rna_den <= 0:
            continue
        rna_alt_frac = safe_div(rna_alt, rna_den)
        if rna_alt < args.min_alt_reads or rna_alt_frac < args.min_alt_frac:
            continue

        rna_avg_mapq = safe_div(v["mapq_sum"], v["mapq_n"])

        dna_den, dna_alt, dna_avg_mapq = softclip_den_alt_for_site(
            dna_bam, chrom, pos0, side, L, args
        )
        dna_alt_frac = safe_div(dna_alt, dna_den) if dna_den > 0 else 0.0

        if (dna_alt > args.dna_max_alt_reads) or (dna_alt_frac > args.dna_max_alt_frac):
            continue

        qual = heuristic_event_quality(
            rna_depth=rna_den, rna_alt=rna_alt,
            dna_depth=dna_den, dna_alt=dna_alt,
            avg_mapq=rna_avg_mapq, avg_baseq=0.0,
            etype="SOFTCLIP"
        )

        notes = []
        if rna_den < args.min_depth_rna:
            notes.append("LOW_RNA_COV")
        if rna_avg_mapq < args.min_mapq + 5:
            notes.append("LOW_MAPQ")
        if dna_den < args.min_depth_dna:
            notes.append("LOW_DNA_COV")

        extra = f"{side}:{L}"
        key = EventKey(
            chrom=chrom,
            pos1=pos0 + 1,
            etype="SOFTCLIP",
            ref=".",
            alt=".",
            extra=extra,
        )
        events[key] = EventStats(
            rna_depth=rna_den,
            rna_alt=rna_alt,
            rna_alt_frac=rna_alt_frac,
            dna_depth=dna_den,
            dna_alt=dna_alt,
            dna_alt_frac=dna_alt_frac,
            avg_mapq=rna_avg_mapq,
            avg_baseq=0.0,
            qual_phred=qual,
            notes=";".join(notes),
        )

    return events


# ----------------------------
# Output
# ----------------------------

TSV_HEADER = [
    "chrom", "pos1", "etype", "ref", "alt", "extra",
    "rna_depth", "rna_alt", "rna_alt_frac",
    "dna_depth", "dna_alt", "dna_alt_frac",
    "avg_mapq", "avg_baseq",
    "qual_phred", "notes",
]


def write_events_tsv(path: str, events: Dict[EventKey, EventStats]) -> None:
    with open(path, "w", encoding="utf-8") as f:
        f.write("\t".join(TSV_HEADER) + "\n")
        for k in sorted(events.keys(), key=lambda x: (x.chrom, x.pos1, x.etype, x.ref, x.alt, x.extra)):
            st = events[k]
            row = [
                k.chrom,
                str(k.pos1),
                k.etype,
                k.ref,
                k.alt,
                k.extra,
                str(st.rna_depth),
                str(st.rna_alt),
                f"{st.rna_alt_frac:.6f}",
                str(st.dna_depth),
                str(st.dna_alt),
                f"{st.dna_alt_frac:.6f}",
                f"{st.avg_mapq:.2f}",
                f"{st.avg_baseq:.2f}",
                f"{st.qual_phred:.2f}",
                st.notes,
            ]
            f.write("\t".join(row) + "\n")


def write_multi_rna_tsv(path: str, per_bam_events: Dict[str, Dict[EventKey, EventStats]], min_bams: int) -> None:
    """
    Events that appear in >= min_bams RNA BAMs (and are RNA-only by our filters in each),
    with a summary of which BAMs support them.
    """
    # event -> list of (bam_label, stats)
    index: Dict[EventKey, List[Tuple[str, EventStats]]] = defaultdict(list)
    for bamname, evs in per_bam_events.items():
        for k, st in evs.items():
            index[k].append((bamname, st))

    header = TSV_HEADER + ["rna_bams_supporting", "per_bam_rna_alt_frac", "per_bam_qual"]
    with open(path, "w", encoding="utf-8") as f:
        f.write("\t".join(header) + "\n")
        for k in sorted(index.keys(), key=lambda x: (x.chrom, x.pos1, x.etype, x.ref, x.alt, x.extra)):
            supporters = index[k]
            if len(supporters) < min_bams:
                continue

            # Use the first BAM's stats for the shared core columns, but also list per-BAM details.
            bam0, st0 = supporters[0]
            bam_list = ",".join([b for b, _ in supporters])
            frac_list = ",".join([f"{b}:{st.rna_alt_frac:.4f}" for b, st in supporters])
            qual_list = ",".join([f"{b}:{st.qual_phred:.2f}" for b, st in supporters])

            row = [
                k.chrom, str(k.pos1), k.etype, k.ref, k.alt, k.extra,
                str(st0.rna_depth), str(st0.rna_alt), f"{st0.rna_alt_frac:.6f}",
                str(st0.dna_depth), str(st0.dna_alt), f"{st0.dna_alt_frac:.6f}",
                f"{st0.avg_mapq:.2f}", f"{st0.avg_baseq:.2f}",
                f"{st0.qual_phred:.2f}", st0.notes,
                bam_list, frac_list, qual_list
            ]
            f.write("\t".join(row) + "\n")


# ----------------------------
# Main
# ----------------------------

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Find events present in RNA BAM(s) but not in DNA BAM (same reference)."
    )
    p.add_argument("--dna", required=True, help="DNA BAM (coordinate-sorted, indexed).")
    p.add_argument("--rna", required=True, nargs="+", help="One or more RNA BAMs (coordinate-sorted, indexed).")
    p.add_argument("--ref", required=True, help="Reference FASTA (indexed .fai).")
    p.add_argument("--outdir", required=True, help="Output directory.")
    p.add_argument("--include-softclips", action="store_true", help="Also report recurrent softclip events.")

    # Filters
    p.add_argument("--min-mapq", type=int, default=20, help="Minimum mapping quality to count a read.")
    p.add_argument("--min-baseq", type=int, default=20, help="Minimum base quality to count an SNV base.")
    p.add_argument("--skip-duplicates", action="store_true", help="Ignore duplicate-marked reads.")

    p.add_argument("--min-depth-rna", type=int, default=10, help="Depth threshold used for flags/quality.")
    p.add_argument("--min-depth-dna", type=int, default=10, help="DNA depth threshold used for flags/quality.")
    p.add_argument("--drop-low-coverage", action="store_true",
                   help="If set, skip positions with RNA depth < --min-depth-rna. "
                        "Otherwise keep them but they will score lower.")

    p.add_argument("--min-alt-reads", type=int, default=3, help="Minimum RNA alt-supporting reads to report an event.")
    p.add_argument("--min-alt-frac", type=float, default=0.10, help="Minimum RNA alt fraction to report an event.")

    p.add_argument("--dna-max-alt-reads", type=int, default=0,
                   help="Maximum DNA alt reads allowed for an event to be considered RNA-only.")
    p.add_argument("--dna-max-alt-frac", type=float, default=0.01,
                   help="Maximum DNA alt fraction allowed for an event to be considered RNA-only.")

    p.add_argument("--min-softclip-len", type=int, default=10, help="Minimum softclip length to consider (if enabled).")

    p.add_argument("--multi-rna-min-bams", type=int, default=2,
                   help="In the combined file, require event to be present in at least this many RNA BAMs.")

    return p.parse_args()


def main() -> None:
    args = parse_args()

    require_indexed_bam(args.dna)
    for r in args.rna:
        require_indexed_bam(r)
    require_indexed_fasta(args.ref)

    os.makedirs(args.outdir, exist_ok=True)

    ref = pysam.FastaFile(args.ref)

    per_bam_events: Dict[str, Dict[EventKey, EventStats]] = {}

    with pysam.AlignmentFile(args.dna, "rb") as dna_bam:
        for rna_path in args.rna:
            label = bam_label(rna_path)
            out_path = os.path.join(args.outdir, f"{label}.rna_only_events.tsv")

            with pysam.AlignmentFile(rna_path, "rb") as rna_bam:
                dna_cache = DNAPileupCache(dna_bam=dna_bam, ref=ref, args=args)

                events = scan_rna_variants(
                    rna_bam=rna_bam,
                    dna_cache=dna_cache,
                    ref=ref,
                    args=args,
                )

                if args.include_softclips:
                    sc_events = scan_softclips_rna_only(
                        rna_bam=rna_bam,
                        dna_bam=dna_bam,
                        args=args,
                    )
                    # Merge, preferring non-softclip if collision (rare)
                    for k, st in sc_events.items():
                        if k not in events:
                            events[k] = st

                write_events_tsv(out_path, events)
                per_bam_events[label] = events

    # Multi-RNA combined file
    combined_path = os.path.join(args.outdir, "events_in_multiple_rna_bams.tsv")
    write_multi_rna_tsv(combined_path, per_bam_events, min_bams=args.multi_rna_min_bams)

    ref.close()


if __name__ == "__main__":
    main()
    
    
