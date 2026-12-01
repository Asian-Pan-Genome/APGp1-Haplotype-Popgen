#!/usr/bin/env python3
"""Evaluate one held-out PanGenie sample against one controlled panel.

The script has two subcommands:

``prepare`` builds a reusable SQLite catalog from the complete master
biallelic VCF.  It recomputes donor AC/AN/AF after excluding all held-out
samples, stores formal held-out truth dosages, and annotates CHM13v2 genomic
contexts.

``evaluate`` reads one sub-panel multi-allelic VCF and one converted PanGenie
biallelic call VCF, then writes a long-format summary for the unfiltered calls
and calls with GQ >= the requested threshold.

Metrics
-------
representation_rate
    Fraction of donor-available, truth-positive SVs represented by an ALT path
    actually carried by the current panel.
exact_recovery
    Fraction of all donor-available, truth-positive SVs with exactly correct
    non-reference dosage. Unrepresented, no-call, low-GQ, and wrong-dosage
    sites are failures.
nonref_precision / nonref_recall / nonref_f1
    Binary carrier metrics after collapsing dosages 1 and 2 to non-reference.
conditional_wgc
    Within represented sites, exact concordance is calculated separately for
    truth dosages 0, 1, and 2 among typed calls, then macro-averaged across
    dosage classes having at least one typed call.
conditional_call_rate
    Fraction of represented truth sites having a typed call that passes the
    current quality condition. It must be interpreted together with WGC.
globally unavailable
    Truth-positive SVs absent from all 249 master donors. These are counted but
    excluded from the panel-comparison denominators.

Undefined metrics are written as ``NA``.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import re
import sqlite3
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Iterator, Mapping, Sequence, TextIO


SCHEMA_VERSION = "1"
AUTOSOMES = tuple(f"chr{i}" for i in range(1, 23))
CHROM_RANK = {chrom: i for i, chrom in enumerate(AUTOSOMES)}
SV_CLASSES = ("DEL", "INS", "COMPLEX")
AF_BINS = ("rare_<1%", "low_frequency_1-<5%", "common_>=5%")
REFERENCE_PATHS = {"CN1v1", "GRCh38"}
EXPECTED_MASTER_SAMPLES = 269
EXPECTED_HELDOUT_SAMPLES = 20
EXPECTED_DONORS = 249
EXPECTED_PANEL_SIZES = {
    "BAL40": 40,
    "BAL100": 100,
    "BAL160": 160,
    "EAS20": 100,
    "EAS80": 100,
}


class EvaluationError(RuntimeError):
    """Raised for a scientifically invalid or malformed input."""


@dataclass(frozen=True)
class VariantInterval:
    variant_id: str
    chrom: str
    start: int
    end: int


@dataclass(frozen=True)
class Call:
    dosage: int | None
    gq: float | None


@dataclass(frozen=True)
class EvalSite:
    variant_id: str
    master_eligible: bool
    truth_dosage: int | None
    represented: bool
    call: Call | None


def open_text(path: str | Path) -> TextIO:
    """Open plain text or gzip/BGZF-compressed text by filename suffix."""
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("rt", encoding="utf-8")


def parse_info(raw: str) -> dict[str, str | None]:
    info: dict[str, str | None] = {}
    if raw in {"", "."}:
        return info
    for item in raw.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            info[key] = value
        elif item:
            info[item] = None
    return info


def read_vcf_samples(path: str | Path) -> list[str]:
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) < 9:
                    raise EvaluationError(f"Malformed #CHROM header in {path}")
                samples = fields[9:]
                if len(samples) != len(set(samples)):
                    raise EvaluationError(f"Duplicate sample names in {path}")
                return samples
    raise EvaluationError(f"Missing #CHROM header in {path}")


def parse_gt_alleles(format_field: str, sample_field: str) -> list[int | None]:
    formats = format_field.split(":")
    if "GT" not in formats:
        raise EvaluationError(f"FORMAT lacks GT: {format_field}")
    values = sample_field.split(":")
    gt_index = formats.index("GT")
    raw_gt = values[gt_index] if gt_index < len(values) else "."
    if raw_gt in {"", "."}:
        return [None, None]
    alleles: list[int | None] = []
    for token in re.split(r"[|/]", raw_gt):
        if token in {"", "."}:
            alleles.append(None)
            continue
        try:
            alleles.append(int(token))
        except ValueError as exc:
            raise EvaluationError(f"Invalid GT allele {token!r} in {raw_gt!r}") from exc
    return alleles


def diploid_dosage(alleles: Sequence[int | None], max_allele: int = 1) -> int | None:
    if len(alleles) != 2:
        return None
    known = [int(allele) for allele in alleles if allele is not None]
    if any(allele < 0 or allele > max_allele for allele in known):
        raise EvaluationError(f"GT allele outside 0..{max_allele}: {alleles}")
    if len(known) != 2:
        return None
    if max_allele == 1:
        return sum(known)
    return sum(allele > 0 for allele in known)


def donor_ac_an(alleles_by_sample: Iterable[Sequence[int | None]]) -> tuple[int, int]:
    """Count known donor haplotypes; a partial GT contributes its known allele."""
    ac = 0
    an = 0
    for alleles in alleles_by_sample:
        for allele in alleles:
            if allele is None:
                continue
            if allele not in {0, 1}:
                raise EvaluationError(f"Non-biallelic donor allele encountered: {allele}")
            an += 1
            ac += allele
    return ac, an


def af_bin(af: float | None) -> str | None:
    if af is None:
        return None
    if af < 0.01:
        return AF_BINS[0]
    if af < 0.05:
        return AF_BINS[1]
    return AF_BINS[2]


def infer_sv_class_and_length(ref: str, alt: str, info: Mapping[str, str | None]) -> tuple[str | None, int]:
    raw_type = info.get("TYPE") or info.get("SVTYPE")
    sv_class = str(raw_type).upper() if raw_type is not None else None
    if sv_class not in SV_CLASSES:
        return None, 0

    sv_length: int | None = None
    for key in ("SVLEN", "LEN"):
        raw = info.get(key)
        if raw not in {None, "", "."}:
            try:
                sv_length = abs(int(str(raw).split(",", 1)[0]))
                break
            except ValueError:
                pass
    if sv_length is None:
        sv_length = abs(len(alt) - len(ref))
    return sv_class, sv_length


def load_heldouts(path: str | Path) -> list[tuple[str, str]]:
    with Path(path).open("rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sample", "ancestry"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise EvaluationError(f"Held-out TSV must contain columns: sample, ancestry ({path})")
        rows = [(row["sample"].strip(), row["ancestry"].strip()) for row in reader]
    if any(not sample or not ancestry for sample, ancestry in rows):
        raise EvaluationError(f"Blank sample or ancestry in {path}")
    samples = [sample for sample, _ in rows]
    if len(samples) != len(set(samples)):
        raise EvaluationError(f"Duplicate held-out sample in {path}")
    return rows


def create_schema(connection: sqlite3.Connection) -> None:
    connection.executescript(
        """
        PRAGMA foreign_keys = ON;
        CREATE TABLE metadata (
            key TEXT PRIMARY KEY,
            value TEXT NOT NULL
        );
        CREATE TABLE heldouts (
            sample TEXT PRIMARY KEY,
            ancestry TEXT NOT NULL
        );
        CREATE TABLE variants (
            variant_id TEXT PRIMARY KEY,
            chrom TEXT NOT NULL,
            pos INTEGER NOT NULL,
            start0 INTEGER NOT NULL,
            end0 INTEGER NOT NULL,
            ref TEXT NOT NULL,
            alt TEXT NOT NULL,
            sv_class TEXT NOT NULL,
            sv_length INTEGER NOT NULL,
            donor_ac INTEGER NOT NULL,
            donor_an INTEGER NOT NULL,
            donor_af REAL,
            af_bin TEXT,
            master_eligible INTEGER NOT NULL CHECK(master_eligible IN (0, 1))
        );
        CREATE TABLE truth (
            variant_id TEXT NOT NULL REFERENCES variants(variant_id),
            sample TEXT NOT NULL REFERENCES heldouts(sample),
            dosage INTEGER CHECK(dosage IN (0, 1, 2) OR dosage IS NULL),
            PRIMARY KEY (variant_id, sample)
        );
        CREATE TABLE variant_context (
            variant_id TEXT NOT NULL REFERENCES variants(variant_id),
            context TEXT NOT NULL,
            overlap_fraction REAL NOT NULL,
            PRIMARY KEY (variant_id, context)
        );
        CREATE INDEX variants_class_idx ON variants(sv_class);
        CREATE INDEX variants_af_bin_idx ON variants(af_bin);
        CREATE INDEX truth_sample_idx ON truth(sample);
        CREATE INDEX context_name_idx ON variant_context(context);
        """
    )


def compute_bed_fractions(
    intervals: Sequence[VariantInterval], bed_path: str | Path
) -> dict[str, float]:
    """Return VCF-span coverage fractions using a streaming BED sweep.

    BED intervals must be sorted and non-overlapping within a chromosome. VCF
    spans use zero-based half-open coordinates; an insertion therefore has a
    one-base anchor span when REF has length one.
    """
    by_chrom: dict[str, list[VariantInterval]] = defaultdict(list)
    for interval in intervals:
        by_chrom[interval.chrom].append(interval)
    for chrom in by_chrom:
        by_chrom[chrom].sort(key=lambda item: (item.start, item.end, item.variant_id))
    if not by_chrom:
        return {}

    coverage: dict[str, int] = defaultdict(int)
    left_index = {chrom: 0 for chrom in by_chrom}
    previous_key: tuple[int, int, int] | None = None
    previous_end_by_chrom: dict[str, int] = {}
    max_target_rank = max(CHROM_RANK[chrom] for chrom in by_chrom)
    max_end_by_chrom = {
        chrom: max(interval.end for interval in chrom_intervals)
        for chrom, chrom_intervals in by_chrom.items()
    }

    with Path(bed_path).open("rt", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 3:
                raise EvaluationError(f"Malformed BED line {line_number} in {bed_path}")
            chrom = fields[0]
            if chrom not in CHROM_RANK:
                continue
            try:
                start = int(fields[1])
                end = int(fields[2])
            except ValueError as exc:
                raise EvaluationError(f"Invalid BED coordinates at {bed_path}:{line_number}") from exc
            if start < 0 or end <= start:
                raise EvaluationError(f"Invalid BED interval at {bed_path}:{line_number}")
            key = (CHROM_RANK[chrom], start, end)
            if previous_key is not None and key < previous_key:
                raise EvaluationError(f"BED is not sorted at {bed_path}:{line_number}")
            previous_key = key
            previous_end = previous_end_by_chrom.get(chrom)
            if previous_end is not None and start < previous_end:
                raise EvaluationError(
                    f"BED has overlapping intervals at {bed_path}:{line_number}; "
                    "coverage fractions would be double-counted"
                )
            previous_end_by_chrom[chrom] = end

            rank = CHROM_RANK[chrom]
            if rank > max_target_rank:
                break
            chrom_intervals = by_chrom.get(chrom)
            if not chrom_intervals:
                continue
            if rank == max_target_rank and start >= max_end_by_chrom[chrom]:
                break

            left = left_index[chrom]
            while left < len(chrom_intervals) and chrom_intervals[left].end <= start:
                left += 1
            left_index[chrom] = left
            current = left
            while current < len(chrom_intervals) and chrom_intervals[current].start < end:
                interval = chrom_intervals[current]
                overlap = min(interval.end, end) - max(interval.start, start)
                if overlap > 0:
                    coverage[interval.variant_id] += overlap
                current += 1

    return {
        interval.variant_id: min(1.0, coverage.get(interval.variant_id, 0) / (interval.end - interval.start))
        for interval in intervals
        if coverage.get(interval.variant_id, 0) > 0
    }


def parse_context_beds(values: Sequence[str]) -> list[tuple[str, Path]]:
    contexts: list[tuple[str, Path]] = []
    seen: set[str] = set()
    for value in values:
        if "=" not in value:
            raise EvaluationError(f"--context-bed must be LABEL=PATH, received: {value}")
        label, raw_path = value.split("=", 1)
        label = label.strip()
        path = Path(raw_path)
        if not label or not raw_path:
            raise EvaluationError(f"--context-bed must be LABEL=PATH, received: {value}")
        if label in seen:
            raise EvaluationError(f"Duplicate context label: {label}")
        if not path.is_file():
            raise EvaluationError(f"Context BED does not exist: {path}")
        seen.add(label)
        contexts.append((label, path))
    if len(contexts) != 3:
        raise EvaluationError(f"Exactly three --context-bed arguments are required; observed {len(contexts)}")
    return contexts


def prepare_catalog(
    master_bi: str | Path,
    master_multi: str | Path,
    heldout_tsv: str | Path,
    contexts: Sequence[tuple[str, Path]],
    catalog: str | Path,
    *,
    expected_master_samples: int = EXPECTED_MASTER_SAMPLES,
    expected_heldouts: int = EXPECTED_HELDOUT_SAMPLES,
    expected_donors: int = EXPECTED_DONORS,
    expected_reference_paths: set[str] | None = REFERENCE_PATHS,
) -> dict[str, int]:
    catalog = Path(catalog)
    if catalog.exists():
        raise EvaluationError(f"Refusing to overwrite existing catalog: {catalog}")
    catalog.parent.mkdir(parents=True, exist_ok=True)

    heldouts = load_heldouts(heldout_tsv)
    if len(heldouts) != expected_heldouts:
        raise EvaluationError(f"Expected {expected_heldouts} held-out samples, observed {len(heldouts)}")
    heldout_samples = [sample for sample, _ in heldouts]
    heldout_set = set(heldout_samples)

    master_samples = read_vcf_samples(master_multi)
    if len(master_samples) != expected_master_samples:
        raise EvaluationError(
            f"Expected {expected_master_samples} biological samples in master multi VCF, "
            f"observed {len(master_samples)}"
        )
    missing_heldouts = sorted(heldout_set - set(master_samples))
    if missing_heldouts:
        raise EvaluationError(f"Held-out samples absent from master multi VCF: {','.join(missing_heldouts)}")
    donors = [sample for sample in master_samples if sample not in heldout_set]
    if len(donors) != expected_donors:
        raise EvaluationError(f"Expected {expected_donors} master donors, observed {len(donors)}")

    bi_samples = read_vcf_samples(master_bi)
    missing_bi_samples = sorted(set(master_samples) - set(bi_samples))
    if missing_bi_samples:
        raise EvaluationError(f"Biological samples absent from master bi VCF: {','.join(missing_bi_samples)}")
    extra_samples = set(bi_samples) - set(master_samples)
    if expected_reference_paths is not None and extra_samples != expected_reference_paths:
        raise EvaluationError(
            "Unexpected master bi non-biological sample columns; "
            f"expected {sorted(expected_reference_paths)}, observed {sorted(extra_samples)}"
        )
    sample_index = {sample: index for index, sample in enumerate(bi_samples)}
    donor_indices = [sample_index[sample] for sample in donors]
    truth_indices = [(sample, sample_index[sample]) for sample in heldout_samples]

    temporary = catalog.with_name(f".{catalog.name}.tmp.{os.getpid()}")
    if temporary.exists():
        temporary.unlink()
    connection = sqlite3.connect(temporary)
    intervals: list[VariantInterval] = []
    kept = 0
    eligible = 0
    seen_ids: set[str] = set()
    previous_scope_key: tuple[int, int] | None = None

    try:
        create_schema(connection)
        connection.executemany("INSERT INTO heldouts(sample, ancestry) VALUES (?, ?)", heldouts)
        variant_batch: list[tuple[object, ...]] = []
        truth_batch: list[tuple[object, ...]] = []

        with open_text(master_bi) as handle:
            for line_number, line in enumerate(handle, start=1):
                if line.startswith("#"):
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) != 9 + len(bi_samples):
                    raise EvaluationError(f"Malformed VCF column count at {master_bi}:{line_number}")
                chrom, raw_pos, variant_id, ref, alt = fields[:5]
                if variant_id in {"", "."}:
                    raise EvaluationError(f"Missing record ID at {master_bi}:{line_number}")
                if variant_id in seen_ids:
                    raise EvaluationError(f"Duplicate record ID {variant_id!r} in {master_bi}")
                seen_ids.add(variant_id)
                if "," in alt:
                    raise EvaluationError(f"Master biallelic VCF has multi-ALT record {variant_id!r}")
                if chrom not in CHROM_RANK:
                    continue
                try:
                    pos = int(raw_pos)
                except ValueError as exc:
                    raise EvaluationError(f"Invalid POS at {master_bi}:{line_number}") from exc
                scope_key = (CHROM_RANK[chrom], pos)
                if previous_scope_key is not None and scope_key < previous_scope_key:
                    raise EvaluationError(f"Master bi VCF is not coordinate-sorted at line {line_number}")
                previous_scope_key = scope_key

                info = parse_info(fields[7])
                sv_class, sv_length = infer_sv_class_and_length(ref, alt, info)
                if sv_class is None or sv_length < 50:
                    continue

                donor_genotypes = (
                    parse_gt_alleles(fields[8], fields[9 + index]) for index in donor_indices
                )
                ac, an = donor_ac_an(donor_genotypes)
                donor_af = (ac / an) if an else None
                bin_name = af_bin(donor_af)
                master_eligible = int(ac > 0)
                eligible += master_eligible
                start0 = pos - 1
                end0 = start0 + max(1, len(ref))

                variant_batch.append(
                    (
                        variant_id,
                        chrom,
                        pos,
                        start0,
                        end0,
                        ref,
                        alt,
                        sv_class,
                        sv_length,
                        ac,
                        an,
                        donor_af,
                        bin_name,
                        master_eligible,
                    )
                )
                intervals.append(VariantInterval(variant_id, chrom, start0, end0))
                for sample, index in truth_indices:
                    alleles = parse_gt_alleles(fields[8], fields[9 + index])
                    dosage = diploid_dosage(alleles)
                    truth_batch.append((variant_id, sample, dosage))
                kept += 1

                if len(variant_batch) >= 1000:
                    connection.executemany(
                        """INSERT INTO variants VALUES
                        (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
                        variant_batch,
                    )
                    connection.executemany(
                        "INSERT INTO truth(variant_id, sample, dosage) VALUES (?, ?, ?)",
                        truth_batch,
                    )
                    variant_batch.clear()
                    truth_batch.clear()

        if variant_batch:
            connection.executemany(
                "INSERT INTO variants VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                variant_batch,
            )
            connection.executemany(
                "INSERT INTO truth(variant_id, sample, dosage) VALUES (?, ?, ?)",
                truth_batch,
            )

        context_labels: list[str] = []
        for label, bed_path in contexts:
            context_labels.append(label)
            fractions = compute_bed_fractions(intervals, bed_path)
            selected = [
                (variant_id, label, fraction)
                for variant_id, fraction in fractions.items()
                if fraction >= 0.5
            ]
            connection.executemany(
                "INSERT INTO variant_context(variant_id, context, overlap_fraction) VALUES (?, ?, ?)",
                selected,
            )

        metadata = {
            "schema_version": SCHEMA_VERSION,
            "master_bi": str(Path(master_bi).resolve()),
            "master_multi": str(Path(master_multi).resolve()),
            "heldout_tsv": str(Path(heldout_tsv).resolve()),
            "master_sample_count": str(len(master_samples)),
            "master_bi_sample_count": str(len(bi_samples)),
            "donor_count": str(len(donors)),
            "heldout_count": str(len(heldouts)),
            "variant_count": str(kept),
            "master_eligible_variant_count": str(eligible),
            "context_labels": json.dumps(context_labels, ensure_ascii=False),
            "context_threshold": "0.5",
        }
        connection.executemany("INSERT INTO metadata(key, value) VALUES (?, ?)", metadata.items())
        connection.commit()
        connection.close()
        os.replace(temporary, catalog)
    except Exception:
        connection.close()
        if temporary.exists():
            temporary.unlink()
        raise

    return {
        "master_samples": len(master_samples),
        "master_bi_samples": len(bi_samples),
        "donors": len(donors),
        "heldouts": len(heldouts),
        "variants": kept,
        "master_eligible_variants": eligible,
    }


def represented_atomic_ids(panel_multi: str | Path) -> tuple[set[str], list[str]]:
    samples = read_vcf_samples(panel_multi)
    represented: set[str] = set()
    with open_text(panel_multi) as handle:
        for line_number, line in enumerate(handle, start=1):
            if line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9 + len(samples):
                raise EvaluationError(f"Malformed VCF column count at {panel_multi}:{line_number}")
            alts = fields[4].split(",")
            info = parse_info(fields[7])
            raw_ids = info.get("ID")
            if raw_ids in {None, "", "."}:
                raise EvaluationError(f"Panel record lacks INFO/ID at {panel_multi}:{line_number}")
            allele_id_groups = str(raw_ids).split(",")
            if len(allele_id_groups) != len(alts):
                raise EvaluationError(
                    f"INFO/ID count does not match ALT count at {panel_multi}:{line_number}"
                )
            carried_alt_alleles: set[int] = set()
            for sample_field in fields[9:]:
                for allele in parse_gt_alleles(fields[8], sample_field):
                    if allele is None or allele == 0:
                        continue
                    if allele < 0 or allele > len(alts):
                        raise EvaluationError(f"GT allele exceeds ALT count at {panel_multi}:{line_number}")
                    carried_alt_alleles.add(allele)
            for allele in carried_alt_alleles:
                for atomic_id in allele_id_groups[allele - 1].split(":"):
                    if atomic_id and atomic_id != ".":
                        represented.add(atomic_id)
    return represented, samples


def parse_gq(format_field: str, sample_field: str) -> float | None:
    formats = format_field.split(":")
    if "GQ" not in formats:
        return None
    values = sample_field.split(":")
    index = formats.index("GQ")
    if index >= len(values) or values[index] in {"", "."}:
        return None
    try:
        value = float(values[index])
    except ValueError as exc:
        raise EvaluationError(f"Invalid GQ value: {values[index]!r}") from exc
    return value if math.isfinite(value) else None


def read_calls(
    call_bi: str | Path,
    sample: str,
    catalog_variants: Mapping[str, tuple[str, int, str, str]],
) -> tuple[dict[str, Call], int]:
    samples = read_vcf_samples(call_bi)
    if samples != [sample]:
        raise EvaluationError(
            f"Converted call VCF must contain exactly sample {sample!r}; observed {samples}"
        )
    calls: dict[str, Call] = {}
    seen: set[str] = set()
    total_records = 0
    with open_text(call_bi) as handle:
        for line_number, line in enumerate(handle, start=1):
            if line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 10:
                raise EvaluationError(f"Malformed single-sample VCF at {call_bi}:{line_number}")
            chrom, raw_pos, variant_id, ref, alt = fields[:5]
            if variant_id in {"", "."}:
                raise EvaluationError(f"Converted call lacks record ID at {call_bi}:{line_number}")
            if variant_id in seen:
                raise EvaluationError(f"Duplicate converted call ID {variant_id!r} in {call_bi}")
            seen.add(variant_id)
            total_records += 1
            if "," in alt:
                raise EvaluationError(f"Converted call is not biallelic at {call_bi}:{line_number}")
            expected = catalog_variants.get(variant_id)
            if expected is None:
                continue
            try:
                pos = int(raw_pos)
            except ValueError as exc:
                raise EvaluationError(f"Invalid call POS at {call_bi}:{line_number}") from exc
            if (chrom, pos, ref, alt) != expected:
                raise EvaluationError(
                    f"Coordinate/allele mismatch for {variant_id}: expected {expected}, "
                    f"observed {(chrom, pos, ref, alt)}"
                )
            dosage = diploid_dosage(parse_gt_alleles(fields[8], fields[9]))
            calls[variant_id] = Call(dosage, parse_gq(fields[8], fields[9]))
    return calls, total_records


def call_passes(call: Call | None, gq_threshold: float | None) -> bool:
    if call is None or call.dosage is None:
        return False
    if gq_threshold is None:
        return True
    return call.gq is not None and call.gq >= gq_threshold


def safe_ratio(numerator: int, denominator: int) -> float | None:
    return numerator / denominator if denominator else None


def summarize_sites(sites: Sequence[EvalSite], gq_threshold: float | None) -> dict[str, int | float | None]:
    master_eligible = [site for site in sites if site.master_eligible]
    known = [site for site in master_eligible if site.truth_dosage is not None]
    truth_positive = [site for site in known if site.truth_dosage in {1, 2}]
    represented_known = [site for site in known if site.represented]
    represented_positive = [site for site in truth_positive if site.represented]
    typed_represented = [
        site for site in represented_known if call_passes(site.call, gq_threshold)
    ]
    exact_positive = [
        site
        for site in truth_positive
        if site.represented
        and call_passes(site.call, gq_threshold)
        and site.call is not None
        and site.call.dosage == site.truth_dosage
    ]

    predicted_positive = [
        site
        for site in known
        if site.represented
        and call_passes(site.call, gq_threshold)
        and site.call is not None
        and site.call.dosage in {1, 2}
    ]
    tp = sum(site.truth_dosage in {1, 2} for site in predicted_positive)
    fp = sum(site.truth_dosage == 0 for site in predicted_positive)
    fn = len(truth_positive) - tp
    precision = safe_ratio(tp, tp + fp)
    recall = safe_ratio(tp, len(truth_positive))
    if precision is not None and recall is not None:
        f1 = 0.0 if precision + recall == 0 else 2 * precision * recall / (precision + recall)
    elif len(truth_positive) > 0 and recall == 0:
        f1 = 0.0
    else:
        f1 = None

    dosage_counts: dict[int, tuple[int, int]] = {}
    dosage_accuracies: list[float] = []
    for dosage in (0, 1, 2):
        typed = [site for site in typed_represented if site.truth_dosage == dosage]
        correct = sum(site.call is not None and site.call.dosage == dosage for site in typed)
        dosage_counts[dosage] = (len(typed), correct)
        if typed:
            dosage_accuracies.append(correct / len(typed))
    wgc = sum(dosage_accuracies) / len(dosage_accuracies) if dosage_accuracies else None

    result: dict[str, int | float | None] = {
        "n_catalog_sites": len(sites),
        "n_master_eligible_sites": len(master_eligible),
        "n_truth_missing": sum(site.truth_dosage is None for site in master_eligible),
        "n_globally_unavailable_truth_positive": sum(
            (not site.master_eligible) and site.truth_dosage in {1, 2} for site in sites
        ),
        "n_eligible_truth_sites": len(known),
        "n_eligible_truth_positive": len(truth_positive),
        "n_represented_truth_sites": len(represented_known),
        "n_represented_truth_positive": len(represented_positive),
        "n_typed_represented_truth_sites": len(typed_represented),
        "n_exact_truth_positive": len(exact_positive),
        "n_nonref_calls": len(predicted_positive),
        "tp_nonref": tp,
        "fp_nonref": fp,
        "fn_nonref": fn,
        "representation_rate": safe_ratio(len(represented_positive), len(truth_positive)),
        "exact_recovery": safe_ratio(len(exact_positive), len(truth_positive)),
        "nonref_precision": precision,
        "nonref_recall": recall,
        "nonref_f1": f1,
        "conditional_wgc": wgc,
        "conditional_call_rate": safe_ratio(len(typed_represented), len(represented_known)),
    }
    for dosage in (0, 1, 2):
        typed, correct = dosage_counts[dosage]
        result[f"n_truth_dosage{dosage}_typed"] = typed
        result[f"n_truth_dosage{dosage}_correct"] = correct
        result[f"truth_dosage{dosage}_concordance"] = safe_ratio(correct, typed)
    return result


SUMMARY_METRIC_COLUMNS = [
    "n_catalog_sites",
    "n_master_eligible_sites",
    "n_truth_missing",
    "n_globally_unavailable_truth_positive",
    "n_eligible_truth_sites",
    "n_eligible_truth_positive",
    "n_represented_truth_sites",
    "n_represented_truth_positive",
    "n_typed_represented_truth_sites",
    "n_exact_truth_positive",
    "n_nonref_calls",
    "tp_nonref",
    "fp_nonref",
    "fn_nonref",
    "n_truth_dosage0_typed",
    "n_truth_dosage0_correct",
    "n_truth_dosage1_typed",
    "n_truth_dosage1_correct",
    "n_truth_dosage2_typed",
    "n_truth_dosage2_correct",
    "representation_rate",
    "exact_recovery",
    "nonref_precision",
    "nonref_recall",
    "nonref_f1",
    "truth_dosage0_concordance",
    "truth_dosage1_concordance",
    "truth_dosage2_concordance",
    "conditional_wgc",
    "conditional_call_rate",
]


def format_value(value: object) -> str:
    if value is None:
        return "NA"
    if isinstance(value, float):
        return f"{value:.6f}"
    return str(value)


def format_threshold(value: float) -> str:
    return f"{value:g}"


def read_metadata(connection: sqlite3.Connection) -> dict[str, str]:
    return dict(connection.execute("SELECT key, value FROM metadata"))


def evaluate_run(
    catalog: str | Path,
    panel_multi: str | Path,
    call_bi: str | Path,
    sample: str,
    panel: str,
    replicate: str,
    gq_threshold: float,
    output: str | Path,
) -> dict[str, int]:
    output = Path(output)
    if output.exists():
        raise EvaluationError(f"Refusing to overwrite existing summary: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    catalog_path = Path(catalog).resolve()
    if not catalog_path.is_file():
        raise EvaluationError(f"Catalog does not exist: {catalog_path}")

    connection = sqlite3.connect(f"file:{catalog_path.as_posix()}?mode=ro", uri=True)
    try:
        metadata = read_metadata(connection)
        if metadata.get("schema_version") != SCHEMA_VERSION:
            raise EvaluationError(
                f"Unsupported catalog schema {metadata.get('schema_version')!r}; expected {SCHEMA_VERSION}"
            )
        heldouts = dict(connection.execute("SELECT sample, ancestry FROM heldouts"))
        if sample not in heldouts:
            raise EvaluationError(f"Sample {sample!r} is not in the catalog held-out set")

        represented_all, panel_samples = represented_atomic_ids(panel_multi)
        leaked = sorted(set(panel_samples) & set(heldouts))
        if leaked:
            raise EvaluationError(f"Held-out sample leakage in panel VCF: {','.join(leaked)}")
        expected_panel_size = EXPECTED_PANEL_SIZES.get(panel.upper())
        if expected_panel_size is not None and len(panel_samples) != expected_panel_size:
            raise EvaluationError(
                f"Panel {panel} should contain {expected_panel_size} samples; observed {len(panel_samples)}"
            )

        variant_rows = list(
            connection.execute(
                """SELECT v.variant_id, v.chrom, v.pos, v.ref, v.alt, v.sv_class,
                          v.af_bin, v.master_eligible, t.dosage
                   FROM variants v
                   LEFT JOIN truth t ON t.variant_id = v.variant_id AND t.sample = ?""",
                (sample,),
            )
        )
        catalog_identity = {
            row[0]: (row[1], int(row[2]), row[3], row[4]) for row in variant_rows
        }
        represented = represented_all & set(catalog_identity)
        calls, total_call_records = read_calls(call_bi, sample, catalog_identity)
        contexts: dict[str, set[str]] = defaultdict(set)
        for variant_id, context in connection.execute(
            "SELECT variant_id, context FROM variant_context"
        ):
            contexts[variant_id].add(context)

        site_metadata: list[tuple[EvalSite, str, str | None, set[str]]] = []
        for row in variant_rows:
            variant_id, _, _, _, _, sv_class, bin_name, master_eligible, truth_dosage = row
            site = EvalSite(
                variant_id=variant_id,
                master_eligible=bool(master_eligible),
                truth_dosage=truth_dosage,
                represented=variant_id in represented,
                call=calls.get(variant_id),
            )
            site_metadata.append((site, sv_class, bin_name, contexts.get(variant_id, set())))

        context_labels = json.loads(metadata["context_labels"])
        strata: list[tuple[str, str, list[EvalSite]]] = [
            ("overall", "all", [item[0] for item in site_metadata])
        ]
        for sv_class in SV_CLASSES:
            strata.append(
                ("sv_class", sv_class, [item[0] for item in site_metadata if item[1] == sv_class])
            )
        for bin_name in AF_BINS:
            strata.append(
                ("af_bin", bin_name, [item[0] for item in site_metadata if item[2] == bin_name])
            )
        for context in context_labels:
            strata.append(
                (
                    "genomic_context",
                    context,
                    [item[0] for item in site_metadata if context in item[3]],
                )
            )

        fieldnames = [
            "sample",
            "ancestry",
            "panel",
            "replicate",
            "filter",
            "gq_threshold",
            "stratum_type",
            "stratum_value",
        ] + SUMMARY_METRIC_COLUMNS
        temporary = output.with_name(f".{output.name}.tmp.{os.getpid()}")
        try:
            with temporary.open("wt", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                filters = (("unfiltered", None), (f"GQ>={format_threshold(gq_threshold)}", gq_threshold))
                for filter_name, threshold in filters:
                    for stratum_type, stratum_value, sites in strata:
                        metrics = summarize_sites(sites, threshold)
                        row: dict[str, object] = {
                            "sample": sample,
                            "ancestry": heldouts[sample],
                            "panel": panel,
                            "replicate": replicate,
                            "filter": filter_name,
                            "gq_threshold": "NA" if threshold is None else format_threshold(threshold),
                            "stratum_type": stratum_type,
                            "stratum_value": stratum_value,
                        }
                        row.update({key: format_value(metrics[key]) for key in SUMMARY_METRIC_COLUMNS})
                        writer.writerow(row)
            os.replace(temporary, output)
        except Exception:
            if temporary.exists():
                temporary.unlink()
            raise
    finally:
        connection.close()

    return {
        "panel_samples": len(panel_samples),
        "catalog_variants": len(variant_rows),
        "represented_catalog_variants": len(represented),
        "call_records_total": total_call_records,
        "call_records_in_catalog": len(calls),
        "summary_rows": 2 * (1 + len(SV_CLASSES) + len(AF_BINS) + len(context_labels)),
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    subparsers = parser.add_subparsers(dest="command", required=True)

    prepare = subparsers.add_parser("prepare", help="Build the reusable master SQLite catalog")
    prepare.add_argument("--master-bi", required=True, help="Complete master biallelic VCF(.gz)")
    prepare.add_argument("--master-multi", required=True, help="Complete 269-individual master multi VCF(.gz)")
    prepare.add_argument("--heldout-tsv", required=True, help="TSV with sample and ancestry columns")
    prepare.add_argument(
        "--context-bed",
        action="append",
        required=True,
        metavar="LABEL=PATH",
        help="CHM13v2 context BED; provide exactly three times",
    )
    prepare.add_argument("--catalog", required=True, help="Output SQLite catalog")

    evaluate = subparsers.add_parser("evaluate", help="Evaluate one sample by one panel")
    evaluate.add_argument("--catalog", required=True, help="SQLite catalog from prepare")
    evaluate.add_argument("--panel-multi", required=True, help="Sub-panel multi VCF(.gz) used by PanGenie")
    evaluate.add_argument("--call-bi", required=True, help="Converted single-sample biallelic PanGenie VCF(.gz)")
    evaluate.add_argument("--sample", required=True, help="Held-out sample ID")
    evaluate.add_argument("--panel", required=True, help="Panel condition label, e.g. BAL100")
    evaluate.add_argument("--replicate", required=True, help="Panel replicate label")
    evaluate.add_argument("--gq-threshold", type=float, default=200.0, help="Inclusive GQ cutoff (default: 200)")
    evaluate.add_argument("--out", required=True, help="Output long-format summary TSV")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        if args.command == "prepare":
            contexts = parse_context_beds(args.context_bed)
            counts = prepare_catalog(
                args.master_bi,
                args.master_multi,
                args.heldout_tsv,
                contexts,
                args.catalog,
            )
            print("prepare complete: " + ", ".join(f"{key}={value}" for key, value in counts.items()), file=sys.stderr)
        else:
            if args.gq_threshold < 0:
                raise EvaluationError("--gq-threshold must be non-negative")
            counts = evaluate_run(
                args.catalog,
                args.panel_multi,
                args.call_bi,
                args.sample,
                args.panel,
                args.replicate,
                args.gq_threshold,
                args.out,
            )
            print("evaluate complete: " + ", ".join(f"{key}={value}" for key, value in counts.items()), file=sys.stderr)
    except (EvaluationError, OSError, sqlite3.Error, json.JSONDecodeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
