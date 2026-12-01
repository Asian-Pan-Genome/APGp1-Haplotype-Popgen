#!/usr/bin/env python3
"""Call interlocus gene-conversion candidates in structural haplotype groups.

The workflow is adapted from Vollger et al. (Nature 2023), but uses one
representative reference genome per structural haplotype.  It deliberately
keeps the syntenic (acceptor) mapping and the independently remapped best
position (putative donor) separate throughout the analysis.

Only the Python standard library is required by this driver.  The actual
alignment workflow requires minimap2 and rustybam (the executable may be named
``rustybam`` or ``rb``).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import shlex
import shutil
import subprocess
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from statistics import median
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple


VERSION = "1.2.0"
HIGH_CONFIDENCE_P = 0.05
DNA = frozenset("ACGT")
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
CS_RE = re.compile(
    r"(:\d+|=[A-Za-z]+|\*[A-Za-z][A-Za-z]|\+[A-Za-z]+|-[A-Za-z]+|"
    r"~[A-Za-z]{2}\d+[A-Za-z]{2})"
)


class PipelineError(RuntimeError):
    """A user-facing input, dependency, or workflow error."""


def open_text(path: Path):
    return path.open("r", encoding="utf-8", newline="")


def parse_bool(value: str) -> bool:
    return value.strip().lower() in {"1", "true", "t", "yes", "y", "ref", "reference"}


def safe_name(value: str) -> str:
    stem = re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("._") or "record"
    digest = hashlib.sha1(value.encode()).hexdigest()[:8]
    return f"{stem[:80]}.{digest}"


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def write_fasta(path: Path, records: Iterable[Tuple[str, str]], width: int = 60) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="ascii") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n")
            for start in range(0, len(sequence), width):
                handle.write(sequence[start : start + width] + "\n")


@dataclass(frozen=True)
class FastaEntry:
    name: str
    offset: int
    length: int
    acgt: int
    ambiguous: int


class FastaStore:
    """A lightweight random-access index for an uncompressed multi-FASTA."""

    def __init__(self, path: Path):
        self.path = path.resolve()
        if not self.path.is_file():
            raise PipelineError(f"region FASTA does not exist: {self.path}")
        if self.path.suffix.lower() in {".gz", ".bgz", ".bgzf"}:
            raise PipelineError(
                "the combined region FASTA must be uncompressed for random access; "
                f"received {self.path}"
            )
        self.entries = self._build_index()

    def _build_index(self) -> Dict[str, FastaEntry]:
        entries: Dict[str, FastaEntry] = {}
        current_name: Optional[str] = None
        current_offset = 0
        length = acgt = ambiguous = 0

        def finish() -> None:
            nonlocal current_name, current_offset, length, acgt, ambiguous
            if current_name is None:
                return
            if current_name in entries:
                raise PipelineError(f"duplicate FASTA record ID: {current_name}")
            if length == 0:
                raise PipelineError(f"empty FASTA record: {current_name}")
            entries[current_name] = FastaEntry(
                current_name, current_offset, length, acgt, ambiguous
            )

        with self.path.open("rb") as handle:
            while True:
                raw = handle.readline()
                if not raw:
                    break
                if raw.startswith(b">"):
                    finish()
                    header = raw[1:].strip().split(None, 1)
                    if not header:
                        raise PipelineError("FASTA contains an empty header")
                    current_name = header[0].decode("utf-8")
                    current_offset = handle.tell()
                    length = acgt = ambiguous = 0
                    continue
                if current_name is None:
                    if raw.strip():
                        raise PipelineError("FASTA sequence appears before the first header")
                    continue
                sequence = raw.strip().upper()
                length += len(sequence)
                acgt += sum(base in b"ACGT" for base in sequence)
                ambiguous += sum(base not in b"ACGT" for base in sequence)
            finish()
        if not entries:
            raise PipelineError(f"no records found in FASTA: {self.path}")
        return entries

    def fetch(self, name: str) -> str:
        try:
            entry = self.entries[name]
        except KeyError as error:
            raise PipelineError(f"region FASTA is missing record {name!r}") from error
        parts: List[bytes] = []
        remaining = entry.length
        with self.path.open("rb") as handle:
            handle.seek(entry.offset)
            while remaining:
                raw = handle.readline()
                if not raw or raw.startswith(b">"):
                    break
                sequence = raw.strip()
                if sequence:
                    parts.append(sequence)
                    remaining -= len(sequence)
        result = b"".join(parts).decode("ascii").upper()
        if len(result) != entry.length:
            raise PipelineError(f"could not read complete FASTA record {name!r}")
        return result


@dataclass(frozen=True)
class AssemblyRecord:
    sample: str
    genome_fasta: Path
    contig: Optional[str]
    start: Optional[int]
    end: Optional[int]
    strand: str
    region_id: str

    @property
    def has_genomic_coordinates(self) -> bool:
        return self.contig is not None and self.start is not None and self.end is not None

    @property
    def region_length(self) -> Optional[int]:
        if self.start is None or self.end is None:
            return None
        return self.end - self.start


@dataclass
class HaplotypeGroup:
    name: str
    samples: List[str] = field(default_factory=list)
    explicit_references: List[str] = field(default_factory=list)


def _header_index(header: Sequence[str], choices: Sequence[str], required: bool = True) -> Optional[int]:
    normalized = {value.strip().lower(): index for index, value in enumerate(header)}
    for choice in choices:
        if choice in normalized:
            return normalized[choice]
    if required:
        raise PipelineError(
            f"missing required column (accepted names: {', '.join(choices)}); "
            f"observed: {', '.join(header)}"
        )
    return None


def read_haplotypes(path: Path) -> Dict[str, HaplotypeGroup]:
    if not path.is_file():
        raise PipelineError(f"haplotype table does not exist: {path}")
    with open_text(path) as handle:
        rows = []
        for row in csv.reader(handle, delimiter="\t"):
            if not row:
                continue
            if row[0].startswith("#"):
                first = row[0].lstrip("#").strip()
                if first.lower() not in {
                    "haplotype", "haplotype_id", "structural_haplotype", "group"
                }:
                    continue
                row[0] = first
            rows.append(row)
    if not rows:
        raise PipelineError("haplotype table is empty")
    header_words = {value.strip().lower() for value in rows[0]}
    has_header = bool(
        header_words
        & {"haplotype", "haplotype_id", "structural_haplotype", "group", "sample", "sample_id"}
    )
    if has_header:
        header, data = rows[0], rows[1:]
        hap_i = _header_index(
            header, ("haplotype", "haplotype_id", "structural_haplotype", "group")
        )
        sample_i = _header_index(
            header, ("sample", "sample_id", "assembly", "sequence", "path_id")
        )
        ref_i = _header_index(
            header, ("is_reference", "reference", "representative", "is_representative"), False
        )
    else:
        if any(len(row) < 2 for row in rows):
            raise PipelineError("headerless haplotype table must have at least two columns")
        data, hap_i, sample_i, ref_i = rows, 0, 1, 2 if all(len(row) >= 3 for row in rows) else None
    groups: Dict[str, HaplotypeGroup] = {}
    seen_samples: Dict[str, str] = {}
    for line_number, row in enumerate(data, 2 if has_header else 1):
        required_index = max(hap_i, sample_i)
        if len(row) <= required_index:
            raise PipelineError(f"short row in haplotype table at line {line_number}")
        haplotype, sample = row[hap_i].strip(), row[sample_i].strip()
        if not haplotype or not sample:
            raise PipelineError(f"blank haplotype/sample at line {line_number}")
        if sample in seen_samples:
            raise PipelineError(
                f"sample {sample!r} occurs more than once (groups {seen_samples[sample]!r} and {haplotype!r})"
            )
        seen_samples[sample] = haplotype
        group = groups.setdefault(haplotype, HaplotypeGroup(haplotype))
        group.samples.append(sample)
        if ref_i is not None and len(row) > ref_i and parse_bool(row[ref_i]):
            group.explicit_references.append(sample)
    if not groups:
        raise PipelineError("haplotype table has no data rows")
    for group in groups.values():
        if len(group.explicit_references) > 1:
            raise PipelineError(
                f"haplotype {group.name!r} has multiple explicit references: "
                + ", ".join(group.explicit_references)
            )
    return groups


def _parse_region(value: str) -> Tuple[str, int, int]:
    match = re.fullmatch(r"(.+):(\d+)-(\d+)", value.strip().replace(",", ""))
    if not match:
        raise PipelineError(
            f"invalid region {value!r}; expected contig:start-end using 0-based half-open coordinates"
        )
    return match.group(1), int(match.group(2)), int(match.group(3))


def read_assemblies(path: Path) -> Dict[str, AssemblyRecord]:
    if not path.is_file():
        raise PipelineError(f"assembly table does not exist: {path}")
    with open_text(path) as handle:
        reader = csv.reader(handle, delimiter="\t")
        rows = []
        for row in reader:
            if not row:
                continue
            if row[0].startswith("#"):
                first = row[0].lstrip("#").strip()
                if first.lower() not in {"sample", "sample_id", "assembly", "assembly_name"}:
                    continue
                row[0] = first
            rows.append(row)
    if not rows:
        raise PipelineError("assembly table is empty")
    header = rows[0]
    sample_i = _header_index(header, ("sample", "sample_id", "assembly", "assembly_name"))
    fasta_i = _header_index(
        header, ("genome_fasta", "assembly_fasta", "fasta", "genome", "assembly_path")
    )
    contig_i = _header_index(header, ("contig", "chrom", "chromosome", "seqname"), False)
    start_i = _header_index(header, ("start", "region_start"), False)
    end_i = _header_index(header, ("end", "region_end"), False)
    region_i = _header_index(header, ("region", "genome_position", "position", "locus"), False)
    strand_i = _header_index(header, ("strand", "orientation"), False)
    region_id_i = _header_index(
        header, ("region_id", "fasta_id", "sequence_id", "record_id"), False
    )
    coordinate_columns = (contig_i, start_i, end_i)
    if region_i is None and any(index is not None for index in coordinate_columns) and not all(
        index is not None for index in coordinate_columns
    ):
        raise PipelineError(
            "assembly table must provide all of contig,start,end together, or omit all three"
        )
    has_coordinate_columns = region_i is not None or all(
        index is not None for index in coordinate_columns
    )
    if not has_coordinate_columns and region_id_i is None:
        raise PipelineError(
            "coordinate-free assembly table needs a region_id/fasta_id column"
        )
    base = path.resolve().parent
    records: Dict[str, AssemblyRecord] = {}
    for line_number, row in enumerate(rows[1:], 2):
        try:
            sample = row[sample_i].strip()
            fasta_text = row[fasta_i].strip()
        except IndexError as error:
            raise PipelineError(f"short assembly-table row at line {line_number}") from error
        if not sample or not fasta_text:
            raise PipelineError(f"blank sample/genome_fasta at assembly-table line {line_number}")
        if sample in records:
            raise PipelineError(f"duplicate sample in assembly table: {sample}")
        if region_i is not None:
            try:
                contig, start, end = _parse_region(row[region_i])
            except IndexError as error:
                raise PipelineError(f"missing region at assembly-table line {line_number}") from error
        elif has_coordinate_columns:
            try:
                contig = row[contig_i].strip()  # type: ignore[index]
                start, end = int(row[start_i]), int(row[end_i])  # type: ignore[index]
            except (IndexError, ValueError) as error:
                raise PipelineError(f"invalid coordinates at assembly-table line {line_number}") from error
        else:
            contig, start, end = None, None, None
        if has_coordinate_columns and (
            not contig or start is None or end is None or start < 0 or end <= start
        ):
            raise PipelineError(f"invalid interval at assembly-table line {line_number}")
        strand = row[strand_i].strip() if strand_i is not None and len(row) > strand_i else "+"
        if strand not in {"+", "-"}:
            raise PipelineError(f"strand must be + or - at assembly-table line {line_number}")
        region_id = (
            row[region_id_i].strip()
            if region_id_i is not None and len(row) > region_id_i and row[region_id_i].strip()
            else sample
        )
        fasta = Path(fasta_text).expanduser()
        if not fasta.is_absolute():
            fasta = base / fasta
        records[sample] = AssemblyRecord(
            sample, fasta.resolve(), contig, start, end, strand, region_id
        )
    return records


@dataclass
class PafRecord:
    query_name: str
    query_length: int
    query_start: int
    query_end: int
    strand: str
    target_name: str
    target_length: int
    target_start: int
    target_end: int
    matches: int
    block_length: int
    mapq: int
    tags: Dict[str, Tuple[str, str]]
    source_line: int = 0

    @property
    def query_span(self) -> int:
        return self.query_end - self.query_start

    @property
    def target_span(self) -> int:
        return self.target_end - self.target_start

    def tag(self, name: str) -> Optional[str]:
        value = self.tags.get(name)
        return value[1] if value else None


def parse_paf_line(line: str, source_line: int = 0) -> PafRecord:
    fields = line.rstrip("\n").split("\t")
    if len(fields) < 12:
        raise PipelineError(f"PAF line {source_line or '?'} has fewer than 12 fields")
    try:
        numeric = [int(fields[index]) for index in (1, 2, 3, 6, 7, 8, 9, 10, 11)]
    except ValueError as error:
        raise PipelineError(f"non-integer core PAF field at line {source_line or '?'}") from error
    tags: Dict[str, Tuple[str, str]] = {}
    for raw in fields[12:]:
        parts = raw.split(":", 2)
        if len(parts) == 3:
            tags[parts[0]] = (parts[1], parts[2])
    record = PafRecord(
        fields[0], numeric[0], numeric[1], numeric[2], fields[4], fields[5],
        numeric[3], numeric[4], numeric[5], numeric[6], numeric[7], numeric[8],
        tags, source_line,
    )
    if record.strand not in {"+", "-"}:
        raise PipelineError(f"invalid PAF strand at line {source_line or '?'}")
    if not (0 <= record.query_start <= record.query_end <= record.query_length):
        raise PipelineError(f"invalid PAF query coordinates at line {source_line or '?'}")
    if not (0 <= record.target_start <= record.target_end <= record.target_length):
        raise PipelineError(f"invalid PAF target coordinates at line {source_line or '?'}")
    return record


def read_paf(path: Path) -> List[PafRecord]:
    records = []
    with open_text(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if line.strip() and not line.startswith("#"):
                records.append(parse_paf_line(line, line_number))
    return records


def cigar_ops(record: PafRecord) -> List[Tuple[int, str]]:
    cigar = record.tag("cg")
    if not cigar:
        raise PipelineError(
            f"alignment for {record.query_name!r} lacks cg:Z; minimap2 must be run with -c/--eqx"
        )
    parsed = [(int(length), operation) for length, operation in CIGAR_RE.findall(cigar)]
    if not parsed or "".join(f"{length}{op}" for length, op in parsed) != cigar:
        raise PipelineError(f"unsupported CIGAR for {record.query_name!r}: {cigar}")
    return parsed


@dataclass(frozen=True)
class MatchSegment:
    qstart: int
    qend: int
    tstart: int
    tend: int
    operation: str
    strand: str


def match_segments(record: PafRecord) -> List[MatchSegment]:
    qcursor = record.query_start if record.strand == "+" else record.query_end
    tcursor = record.target_start
    segments = []
    for length, operation in cigar_ops(record):
        consumes_query = operation in "MI=S X".replace(" ", "")
        consumes_target = operation in "MDN=X"
        if consumes_query and consumes_target:
            if record.strand == "+":
                qstart, qend = qcursor, qcursor + length
                qcursor += length
            else:
                qstart, qend = qcursor - length, qcursor
                qcursor -= length
            segments.append(
                MatchSegment(qstart, qend, tcursor, tcursor + length, operation, record.strand)
            )
            tcursor += length
        else:
            if consumes_query:
                qcursor += length if record.strand == "+" else -length
            if consumes_target:
                tcursor += length
    return sorted(segments, key=lambda segment: segment.qstart)


@dataclass(frozen=True)
class AlignmentStats:
    matches: int = 0
    mismatches: int = 0
    insertions: int = 0
    deletions: int = 0

    @property
    def aligned_bases(self) -> int:
        return self.matches + self.mismatches

    @property
    def identity_all(self) -> float:
        denominator = self.matches + self.mismatches + self.insertions + self.deletions
        return self.matches / denominator if denominator else 0.0


def interval_alignment_stats(record: PafRecord, start: int, end: int) -> AlignmentStats:
    if start < record.query_start or end > record.query_end or end <= start:
        return AlignmentStats()
    matches = mismatches = insertions = deletions = 0
    qcursor = record.query_start if record.strand == "+" else record.query_end
    for length, operation in cigar_ops(record):
        consumes_query = operation in "MI=S X".replace(" ", "")
        consumes_target = operation in "MDN=X"
        q0 = qcursor if record.strand == "+" else qcursor - length
        q1 = qcursor + length if record.strand == "+" else qcursor
        if consumes_query:
            overlap = max(0, min(end, q1) - max(start, q0))
            if operation == "=":
                matches += overlap
            elif operation == "X":
                mismatches += overlap
            elif operation == "M":
                # ``--eqx`` should prevent M.  This conservative fallback uses
                # the whole-row match fraction rather than silently calling M a match.
                fraction = record.matches / record.block_length if record.block_length else 0
                estimated = int(round(overlap * fraction))
                matches += estimated
                mismatches += overlap - estimated
            elif operation in {"I", "S"}:
                insertions += overlap
            qcursor += length if record.strand == "+" else -length
        elif consumes_target:
            if start < qcursor < end or qcursor in {start, end}:
                deletions += length
    return AlignmentStats(matches, mismatches, insertions, deletions)


def project_query_interval(record: PafRecord, start: int, end: int) -> Optional[Tuple[int, int, int]]:
    """Project a query interval to target; return target start/end and mapped bp."""
    if end <= start:
        return None
    projected: List[Tuple[int, int]] = []
    mapped = 0
    for segment in match_segments(record):
        left, right = max(start, segment.qstart), min(end, segment.qend)
        if right <= left:
            continue
        mapped += right - left
        if segment.strand == "+":
            tleft = segment.tstart + left - segment.qstart
            tright = segment.tstart + right - segment.qstart
        else:
            tleft = segment.tstart + segment.qend - right
            tright = segment.tstart + segment.qend - left
        projected.append((tleft, tright))
    if not projected:
        return None
    return min(item[0] for item in projected), max(item[1] for item in projected), mapped


def local_to_genome(record: AssemblyRecord, start: int, end: int) -> Tuple[str, int, int, str]:
    if not record.has_genomic_coordinates:
        raise PipelineError(
            f"genomic coordinates for reference {record.sample!r} have not been resolved"
        )
    assert record.contig is not None and record.start is not None and record.end is not None
    if record.strand == "+":
        return record.contig, record.start + start, record.start + end, "+"
    return record.contig, record.end - end, record.end - start, "-"


def intervals_overlap(chrom1: str, start1: int, end1: int,
                      chrom2: str, start2: int, end2: int) -> int:
    if chrom1 != chrom2:
        return 0
    return max(0, min(end1, end2) - max(start1, start2))


def choose_best_alignment(records: Iterable[PafRecord]) -> Optional[PafRecord]:
    rows = list(records)
    if not rows:
        return None

    def score(record: PafRecord):
        try:
            alignment_score = int(record.tag("AS") or -1)
        except ValueError:
            alignment_score = -1
        primary = 1 if record.tag("tp") in {None, "P"} else 0
        return primary, alignment_score, record.matches, -record.block_length, record.mapq

    return max(rows, key=score)


def infer_reference_coordinates(record: AssemblyRecord, region_length: int,
                                mappings: Sequence[PafRecord],
                                query_name: str = "REFERENCE_REGION") -> AssemblyRecord:
    """Resolve a pre-cut region to a unique, collinear whole-genome locus."""
    eligible: List[PafRecord] = []
    for mapping in mappings:
        if (
            mapping.query_name != query_name
            or mapping.query_length != region_length
            or mapping.query_start != 0
            or mapping.query_end != region_length
            or mapping.target_span != region_length
        ):
            continue
        stats = interval_alignment_stats(mapping, 0, region_length)
        if stats.insertions == 0 and stats.deletions == 0:
            eligible.append(mapping)
    if not eligible:
        raise PipelineError(
            f"could not infer a full-length collinear genomic locus for region from "
            f"{record.sample!r}; add contig/start/end/strand columns to assemblies.tsv"
        )
    best_matches = max(mapping.matches for mapping in eligible)
    best = [mapping for mapping in eligible if mapping.matches == best_matches]
    distinct = {
        (mapping.target_name, mapping.target_start, mapping.target_end, mapping.strand)
        for mapping in best
    }
    if len(distinct) != 1:
        examples = ", ".join(
            f"{chrom}:{start}-{end}({strand})"
            for chrom, start, end, strand in sorted(distinct)[:5]
        )
        raise PipelineError(
            f"region for {record.sample!r} has multiple equally good genomic loci "
            f"({examples}); add contig/start/end/strand columns to assemblies.tsv"
        )
    mapping = choose_best_alignment(best)
    assert mapping is not None
    return AssemblyRecord(
        sample=record.sample,
        genome_fasta=record.genome_fasta,
        contig=mapping.target_name,
        start=mapping.target_start,
        end=mapping.target_end,
        strand=mapping.strand,
        region_id=record.region_id,
    )


def normalized_reference_bases(record: PafRecord, query_sequence: str,
                               wanted_start: int, wanted_end: int) -> Dict[int, str]:
    """Map query-forward coordinates to aligned reference bases using cs:Z."""
    cs = record.tag("cs")
    if not cs:
        raise PipelineError(
            f"alignment for {record.query_name!r} lacks cs:Z; use minimap2 --cs=long "
            "and a rustybam version that preserves cs tags"
        )
    tokens = CS_RE.findall(cs)
    if "".join(tokens) != cs:
        raise PipelineError(f"unsupported cs tag for {record.query_name!r}: {cs[:80]}...")
    qcursor = record.query_start if record.strand == "+" else record.query_end
    result: Dict[int, str] = {}

    def put_base(oriented_ref: str, position: int) -> None:
        if wanted_start <= position < wanted_end:
            base = oriented_ref.upper()
            if record.strand == "-":
                base = base.translate(COMPLEMENT)
            result[position] = base

    for token in tokens:
        kind = token[0]
        if kind == ":":
            length = int(token[1:])
            for index in range(length):
                position = qcursor + index if record.strand == "+" else qcursor - 1 - index
                if wanted_start <= position < wanted_end:
                    # A short cs match does not expose target bases, but after
                    # normalization a matching target base is exactly the
                    # query-forward base on either strand.
                    result[position] = query_sequence[position].upper()
            qcursor += length if record.strand == "+" else -length
        elif kind == "=":
            sequence = token[1:]
            for index, base in enumerate(sequence):
                position = qcursor + index if record.strand == "+" else qcursor - 1 - index
                put_base(base, position)
            qcursor += len(sequence) if record.strand == "+" else -len(sequence)
        elif kind == "*":
            position = qcursor if record.strand == "+" else qcursor - 1
            put_base(token[1], position)
            qcursor += 1 if record.strand == "+" else -1
        elif kind == "+":
            length = len(token) - 1
            qcursor += length if record.strand == "+" else -length
        elif kind == "-":
            continue
        elif kind == "~":
            continue
    return result


def informative_counts(acceptor: PafRecord, donor: PafRecord, sample_sequence: str,
                       event_start: int, event_end: int) -> Tuple[int, int, int, int]:
    """Return total informative, tested, donor-support, acceptor-support sites."""
    acceptor_bases = normalized_reference_bases(
        acceptor, sample_sequence, event_start, event_end
    )
    event_sequence = sample_sequence[event_start:event_end]
    donor_local = normalized_reference_bases(donor, event_sequence, 0, len(event_sequence))
    donor_bases = {event_start + position: base for position, base in donor_local.items()}
    informative = tested = donor_support = acceptor_support = 0
    for position in sorted(set(acceptor_bases) & set(donor_bases)):
        acceptor_base, donor_base = acceptor_bases[position], donor_bases[position]
        query_base = sample_sequence[position].upper()
        if acceptor_base not in DNA or donor_base not in DNA or query_base not in DNA:
            continue
        if acceptor_base == donor_base:
            continue
        informative += 1
        if query_base == donor_base and query_base != acceptor_base:
            donor_support += 1
            tested += 1
        elif query_base == acceptor_base and query_base != donor_base:
            acceptor_support += 1
            tested += 1
    return informative, tested, donor_support, acceptor_support


def select_raw_acceptor_alignment(raw_records: Sequence[PafRecord],
                                  trimmed_record: PafRecord,
                                  event_start: int, event_end: int) -> PafRecord:
    """Find the original minimap row underlying a rustybam-trimmed block.

    rustybam guarantees an updated extended CIGAR, but versions differ in
    whether arbitrary tags such as cs:Z survive trimming.  The untrimmed
    minimap row retains cs:Z and is therefore the authoritative source of
    acceptor bases for the informative-site test.
    """
    compatible = [
        record for record in raw_records
        if record.query_name == trimmed_record.query_name
        and record.target_name == trimmed_record.target_name
        and record.strand == trimmed_record.strand
        and record.query_start <= event_start
        and record.query_end >= event_end
        and intervals_overlap(
            record.target_name, record.target_start, record.target_end,
            trimmed_record.target_name, trimmed_record.target_start, trimmed_record.target_end,
        ) > 0
        and record.tag("cs")
    ]
    if not compatible:
        if trimmed_record.tag("cs"):
            return trimmed_record
        raise PipelineError(
            "could not recover a cs:Z-bearing original syntenic alignment for "
            f"query interval {event_start}-{event_end}"
        )
    return max(
        compatible,
        key=lambda record: (
            min(record.query_end, event_end) - max(record.query_start, event_start),
            record.matches, record.mapq,
        ),
    )


def log_binomial_cdf_half(n: int, k: int) -> float:
    """log Pr[X <= k] for X~Binomial(n, 0.5), without scipy."""
    if n < 0:
        raise ValueError("n must be non-negative")
    if k < 0:
        return -math.inf
    if k >= n or n == 0:
        return 0.0
    if k > n // 2:
        log_tail = log_binomial_cdf_half(n, n - k - 1)
        tail = math.exp(log_tail)
        return math.log1p(-tail) if tail < 1.0 else -math.inf
    log_term = -n * math.log(2.0)
    log_sum = log_term
    for index in range(1, k + 1):
        log_term += math.log(n - index + 1) - math.log(index)
        high, low = max(log_sum, log_term), min(log_sum, log_term)
        log_sum = high + math.log1p(math.exp(low - high))
    return log_sum


def binomial_pvalue(n: int, acceptor_support: int) -> Tuple[float, float]:
    log_p = log_binomial_cdf_half(n, acceptor_support)
    log10_p = log_p / math.log(10.0) if math.isfinite(log_p) else -math.inf
    return math.exp(log_p) if log_p > -745 else 0.0, log10_p


def bh_adjust(pvalues: Sequence[float]) -> List[float]:
    if not pvalues:
        return []
    order = sorted(range(len(pvalues)), key=lambda index: pvalues[index])
    adjusted = [1.0] * len(pvalues)
    running = 1.0
    count = len(pvalues)
    for rank_index in range(count - 1, -1, -1):
        original_index = order[rank_index]
        rank = rank_index + 1
        running = min(running, pvalues[original_index] * count / rank)
        adjusted[original_index] = min(1.0, running)
    return adjusted


@dataclass
class WindowRecord:
    window_id: str
    haplotype: str
    sample: str
    qstart: int
    qend: int
    block_index: int
    acceptor_chrom: str
    acceptor_start: int
    acceptor_end: int
    acceptor_strand: str
    acceptor_stats: AlignmentStats


@dataclass
class CandidateWindow:
    window: WindowRecord
    donor: PafRecord


class UnionFind:
    def __init__(self, count: int):
        self.parent = list(range(count))

    def find(self, value: int) -> int:
        while self.parent[value] != value:
            self.parent[value] = self.parent[self.parent[value]]
            value = self.parent[value]
        return value

    def union(self, left: int, right: int) -> None:
        left_root, right_root = self.find(left), self.find(right)
        if left_root != right_root:
            self.parent[right_root] = left_root


def merge_candidate_windows(candidates: Sequence[CandidateWindow], merge_gap: int = 0) -> List[List[CandidateWindow]]:
    if not candidates:
        return []
    ordered = sorted(candidates, key=lambda item: (item.window.qstart, item.window.qend))
    union = UnionFind(len(ordered))
    for left_index, left in enumerate(ordered):
        for right_index in range(left_index + 1, len(ordered)):
            right = ordered[right_index]
            if right.window.qstart > left.window.qend + merge_gap:
                break
            if left.window.block_index != right.window.block_index:
                continue
            if left.donor.target_name != right.donor.target_name or left.donor.strand != right.donor.strand:
                continue
            query_connected = min(left.window.qend, right.window.qend) - max(
                left.window.qstart, right.window.qstart
            ) > -merge_gap
            donor_connected = min(left.donor.target_end, right.donor.target_end) - max(
                left.donor.target_start, right.donor.target_start
            ) > -merge_gap
            if query_connected and donor_connected:
                union.union(left_index, right_index)
    groups: Dict[int, List[CandidateWindow]] = defaultdict(list)
    for index, candidate in enumerate(ordered):
        groups[union.find(index)].append(candidate)
    return sorted(groups.values(), key=lambda group: min(item.window.qstart for item in group))


class CommandRunner:
    def __init__(self, plan_path: Path, dry_run: bool, resume: bool):
        self.plan_path = plan_path
        self.dry_run = dry_run
        self.resume = resume
        self.commands: List[str] = []

    def run(self, command: Sequence[str], output: Optional[Path] = None) -> None:
        command_text = shlex.join([str(value) for value in command])
        if output is not None:
            command_text += " > " + shlex.quote(str(output))
        self.commands.append(command_text)
        if self.dry_run:
            return
        if output is not None and self.resume and output.is_file() and output.stat().st_size > 0:
            return
        if output is not None:
            output.parent.mkdir(parents=True, exist_ok=True)
            temporary = output.with_name(output.name + ".tmp")
            with temporary.open("w", encoding="utf-8") as handle:
                completed = subprocess.run(command, stdout=handle, stderr=subprocess.PIPE, text=True)
            if completed.returncode:
                temporary.unlink(missing_ok=True)
                raise PipelineError(
                    f"command failed ({completed.returncode}): {command_text}\n{completed.stderr[-4000:]}"
                )
            temporary.replace(output)
        else:
            completed = subprocess.run(command, stderr=subprocess.PIPE, text=True)
            if completed.returncode:
                raise PipelineError(
                    f"command failed ({completed.returncode}): {command_text}\n{completed.stderr[-4000:]}"
                )

    def write_plan(self) -> None:
        self.plan_path.parent.mkdir(parents=True, exist_ok=True)
        self.plan_path.write_text("#!/usr/bin/env bash\nset -euo pipefail\n" + "\n".join(self.commands) + "\n")
        self.plan_path.chmod(0o755)


def select_references(groups: Mapping[str, HaplotypeGroup], assemblies: Mapping[str, AssemblyRecord],
                      fasta: FastaStore) -> Tuple[Dict[str, str], List[Dict[str, object]]]:
    selected: Dict[str, str] = {}
    manifest: List[Dict[str, object]] = []
    for haplotype, group in groups.items():
        missing = [sample for sample in group.samples if sample not in assemblies]
        if missing:
            raise PipelineError(
                f"haplotype {haplotype!r} has samples absent from assembly table: {', '.join(missing[:5])}"
            )
        missing_regions = [
            sample for sample in group.samples if assemblies[sample].region_id not in fasta.entries
        ]
        if missing_regions:
            raise PipelineError(
                f"haplotype {haplotype!r} has samples absent from region FASTA: "
                + ", ".join(missing_regions[:5])
            )
        if group.explicit_references:
            reference = group.explicit_references[0]
            reason = "explicit"
        else:
            lengths = [fasta.entries[assemblies[sample].region_id].length for sample in group.samples]
            middle = median(lengths)
            reference = min(
                group.samples,
                key=lambda sample: (
                    fasta.entries[assemblies[sample].region_id].ambiguous
                    / fasta.entries[assemblies[sample].region_id].length,
                    abs(fasta.entries[assemblies[sample].region_id].length - middle),
                    group.samples.index(sample),
                    sample,
                ),
            )
            reason = "automatic_low_N_then_median_length"
        selected[haplotype] = reference
        entry = fasta.entries[assemblies[reference].region_id]
        manifest.append({
            "haplotype": haplotype,
            "reference_sample": reference,
            "selection_reason": reason,
            "member_count": len(group.samples),
            "region_id": assemblies[reference].region_id,
            "region_length": entry.length,
            "ambiguous_bases": entry.ambiguous,
            "genome_fasta": str(assemblies[reference].genome_fasta),
            "contig": assemblies[reference].contig,
            "start": assemblies[reference].start,
            "end": assemblies[reference].end,
            "strand": assemblies[reference].strand,
            "coordinate_source": (
                "provided" if assemblies[reference].has_genomic_coordinates
                else "pending_region_to_genome_inference"
            ),
        })
    return selected, manifest


def write_tsv(path: Path, rows: Sequence[Mapping[str, object]], fields: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(fields), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def generate_windows(sample_sequence: str, syntenic: Sequence[PafRecord], reference: AssemblyRecord,
                     haplotype: str, sample: str, window_size: int, step: int,
                     min_mapped_fraction: float) -> Tuple[List[WindowRecord], List[Tuple[str, str]]]:
    windows: List[WindowRecord] = []
    fasta_records: List[Tuple[str, str]] = []
    candidates: Dict[Tuple[int, int], Tuple[Tuple[int, int, int], int, PafRecord]] = {}
    for block_index, block in enumerate(syntenic):
        first = ((block.query_start + step - 1) // step) * step
        for start in range(first, block.query_end - window_size + 1, step):
            end = start + window_size
            projected = project_query_interval(block, start, end)
            if projected is None or projected[2] < window_size * min_mapped_fraction:
                continue
            rank = (block.mapq, block.matches, block.query_span)
            key = (start, end)
            if key not in candidates or rank > candidates[key][0]:
                candidates[key] = (rank, block_index, block)
    for serial, ((start, end), (_, block_index, block)) in enumerate(sorted(candidates.items()), 1):
        projected = project_query_interval(block, start, end)
        assert projected is not None
        local_start, local_end, _ = projected
        chrom, acceptor_start, acceptor_end, local_strand = local_to_genome(
            reference, local_start, local_end
        )
        acceptor_strand = "+" if block.strand == local_strand else "-"
        window_id = f"W{serial:08d}"
        stats = interval_alignment_stats(block, start, end)
        windows.append(WindowRecord(
            window_id, haplotype, sample, start, end, block_index, chrom,
            acceptor_start, acceptor_end, acceptor_strand, stats,
        ))
        fasta_records.append((window_id, sample_sequence[start:end]))
    return windows, fasta_records


def format_float(value: float) -> str:
    if math.isnan(value):
        return "nan"
    if value == 0:
        return "0"
    return f"{value:.12g}"


class IntermediateCleaner:
    """Remove only explicitly named disposable outputs, never directory trees."""

    def __init__(self, root: Path, enabled: bool):
        self.root = root.resolve()
        self.enabled = enabled
        self.removed_files = 0
        self.removed_bytes = 0

    def remove(self, *paths: Path) -> None:
        if not self.enabled:
            return
        for path in paths:
            # Do not follow symlinks, including ancestors outside the output root.
            try:
                relative = path.parent.resolve().relative_to(self.root) / path.name
            except ValueError as error:
                raise PipelineError(f"refusing cleanup outside output directory: {path}") from error
            if path.is_symlink():
                raise PipelineError(f"refusing cleanup of symlink: {path}")
            if not path.exists():
                continue
            if not path.is_file():
                raise PipelineError(f"refusing cleanup of non-file: {path}")
            log = self.root / "cleanup.log.tsv"
            if log.is_symlink():
                raise PipelineError(f"refusing symlink cleanup log: {log}")
            size = path.stat().st_size
            # Open the audit log before deleting; append across resumed runs.
            with log.open("a", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                if handle.tell() == 0:
                    writer.writerow(("path", "bytes"))
                path.unlink()
                writer.writerow((str(relative), size))
            self.removed_files += 1
            self.removed_bytes += size


def pipeline(args: argparse.Namespace) -> None:
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    cleaner = IntermediateCleaner(output_dir, not args.keep_intermediates and not args.dry_run)
    groups = read_haplotypes(args.haplotypes)
    assemblies = read_assemblies(args.assemblies)
    fasta = FastaStore(args.region_fasta)
    selected, manifest = select_references(groups, assemblies, fasta)

    all_samples = {sample for group in groups.values() for sample in group.samples}
    coordinate_sources = {
        sample: (
            "provided" if assemblies[sample].has_genomic_coordinates
            else "pending_region_to_genome_inference"
        )
        for sample in all_samples
    }
    extras = sorted(set(assemblies) - all_samples)
    length_mismatches = []
    for sample in sorted(all_samples):
        assembly = assemblies[sample]
        observed = fasta.entries[assembly.region_id].length
        if assembly.region_length is not None and observed != assembly.region_length:
            length_mismatches.append((sample, observed, assembly.region_length))
    if length_mismatches and not args.allow_region_length_mismatch:
        sample, observed, expected = length_mismatches[0]
        raise PipelineError(
            f"region length mismatch for {sample!r}: FASTA={observed}, interval={expected}; "
            "fix coordinates or use --allow-region-length-mismatch only if the local-to-genome "
            "projection is intentionally approximate"
        )

    manifest_fields = (
        "haplotype", "reference_sample", "selection_reason", "member_count", "region_id",
        "region_length", "ambiguous_bases", "genome_fasta", "contig", "start", "end", "strand",
        "coordinate_source",
    )
    sample_coordinate_fields = (
        "haplotype", "sample", "region_id", "genome_fasta", "chrom", "start", "end",
        "strand", "coordinate_source",
    )
    write_tsv(output_dir / "reference_manifest.tsv", manifest, manifest_fields)

    minimap2 = args.minimap2
    rustybam = args.rustybam
    if not args.dry_run:
        if shutil.which(minimap2) is None and not Path(minimap2).is_file():
            raise PipelineError(f"minimap2 executable not found: {minimap2}")
        if rustybam is None:
            rustybam = shutil.which("rustybam") or shutil.which("rb")
        if rustybam is None or (shutil.which(rustybam) is None and not Path(rustybam).is_file()):
            raise PipelineError("rustybam executable not found (tried rustybam and rb)")
    else:
        rustybam = rustybam or "rustybam"

    runner = CommandRunner(output_dir / "commands.sh", args.dry_run, args.resume)
    candidate_fields = (
        "haplotype", "reference_sample", "sample", "window_id", "query_start", "query_end",
        "sample_chrom", "sample_start", "sample_end", "sample_strand",
        "acceptor_chrom", "acceptor_start", "acceptor_end", "donor_chrom", "donor_start",
        "donor_end", "donor_strand", "acceptor_matches", "acceptor_mismatches",
        "donor_matches", "donor_mismatches", "donor_mapq", "overlap_bp", "is_candidate",
    )
    candidate_path = output_dir / "candidate_windows.tsv"
    candidate_temporary = output_dir / "candidate_windows.tsv.tmp"
    candidate_handle = candidate_temporary.open("w", encoding="utf-8", newline="")
    candidate_writer = csv.DictWriter(
        candidate_handle, delimiter="\t", fieldnames=candidate_fields, lineterminator="\n"
    )
    candidate_writer.writeheader()
    candidate_window_count = 0
    candidate_window_total = 0
    event_rows: List[Dict[str, object]] = []
    sample_qc_rows: List[Dict[str, object]] = []
    event_serial = 0

    for haplotype, group in groups.items():
        reference_sample = selected[haplotype]
        reference = assemblies[reference_sample]
        if not args.dry_run and not reference.genome_fasta.is_file():
            raise PipelineError(
                f"selected reference genome FASTA does not exist for {reference_sample}: "
                f"{reference.genome_fasta}"
            )
        hap_dir = output_dir / "haplotypes" / safe_name(haplotype)
        reference_region = hap_dir / "reference_region.fa"
        reference_sequence = fasta.fetch(reference.region_id)
        write_fasta(reference_region, [("REFERENCE_REGION", reference_sequence)])
        index = hap_dir / "reference_genome.mmi"
        if args.no_index:
            genome_target = reference.genome_fasta
        else:
            if not (args.resume and index.is_file() and index.stat().st_size > 0):
                runner.run([
                    minimap2, "-x", args.preset, "-t", str(args.threads), "-d", str(index),
                    str(reference.genome_fasta),
                ])
            genome_target = index

        if not reference.has_genomic_coordinates:
            locus_paf = hap_dir / "reference_region_to_genome.paf"
            runner.run([
                minimap2, "-t", str(args.threads), "-c", "--eqx", "--cs=long",
                "-x", args.preset, "-N", "50", "-p", "0.5",
                str(genome_target), str(reference_region),
            ], locus_paf)
            if not args.dry_run:
                reference = infer_reference_coordinates(
                    reference, len(reference_sequence), read_paf(locus_paf)
                )
                assemblies[reference_sample] = reference
                coordinate_sources[reference_sample] = "inferred_region_to_genome"
                manifest_row = next(
                    row for row in manifest if row["haplotype"] == haplotype
                )
                manifest_row.update({
                    "contig": reference.contig,
                    "start": reference.start,
                    "end": reference.end,
                    "strand": reference.strand,
                    "coordinate_source": "inferred_region_to_genome",
                })
                cleaner.remove(locus_paf)

        for sample in group.samples:
            if sample == reference_sample and not args.include_reference:
                sample_qc_rows.append({
                    "haplotype": haplotype, "reference_sample": reference_sample,
                    "sample": sample, "status": "reference_skipped",
                })
                continue
            sample_sequence = fasta.fetch(assemblies[sample].region_id)
            sample_dir = hap_dir / "samples" / safe_name(sample)
            query_fasta = sample_dir / "query_region.fa"
            write_fasta(query_fasta, [("QUERY_REGION", sample_sequence)])
            sample_assembly = assemblies[sample]
            if not sample_assembly.has_genomic_coordinates:
                if not args.dry_run and not sample_assembly.genome_fasta.is_file():
                    raise PipelineError(
                        f"sample genome FASTA does not exist for {sample}: "
                        f"{sample_assembly.genome_fasta}"
                    )
                sample_locus_paf = sample_dir / "query_region_to_sample_genome.paf"
                sample_genome_target = (
                    genome_target
                    if sample_assembly.genome_fasta == reference.genome_fasta
                    else sample_assembly.genome_fasta
                )
                runner.run([
                    minimap2, "-t", str(args.threads), "-c", "--eqx", "--cs=long",
                    "-x", args.preset, "-N", "50", "-p", "0.5",
                    str(sample_genome_target), str(query_fasta),
                ], sample_locus_paf)
                if not args.dry_run:
                    sample_assembly = infer_reference_coordinates(
                        sample_assembly, len(sample_sequence), read_paf(sample_locus_paf),
                        query_name="QUERY_REGION",
                    )
                    assemblies[sample] = sample_assembly
                    coordinate_sources[sample] = "inferred_region_to_genome"
                    cleaner.remove(sample_locus_paf)
            raw_paf = sample_dir / "syntenic.raw.paf"
            trim_paf = sample_dir / "syntenic.trimmed.paf"
            broken_paf = sample_dir / "syntenic.trimmed_broken.paf"
            filtered_paf = sample_dir / "syntenic.filtered.paf"
            runner.run([
                minimap2, "-t", str(args.threads), "-c", "--eqx", "--cs=long",
                "-x", args.preset, "--secondary=no", "-s", str(args.min_chain_score),
                "-K", args.minimap_batch, str(reference_region), str(query_fasta),
            ], raw_paf)
            trim_command = [str(rustybam), "trim-paf"]
            if args.trim_remove_contained:
                trim_command.append("--remove-contained")
            trim_command.append(str(raw_paf))
            runner.run(trim_command, trim_paf)
            runner.run([
                str(rustybam), "break-paf", "--max-size", str(args.break_sv), str(trim_paf)
            ], broken_paf)
            if args.dry_run:
                sample_qc_rows.append({
                    "haplotype": haplotype, "reference_sample": reference_sample,
                    "sample": sample, "status": "planned",
                })
                continue
            syntenic_all = read_paf(broken_paf)
            raw_syntenic = read_paf(raw_paf)
            syntenic = [
                record for record in syntenic_all
                if record.target_span >= record.target_length * args.min_syntenic_fraction
            ]
            selected_lines = {record.source_line for record in syntenic}
            with open_text(broken_paf) as source, filtered_paf.open("w", encoding="utf-8") as target:
                for line_number, line in enumerate(source, 1):
                    if line_number in selected_lines:
                        target.write(line)
            cleaner.remove(trim_paf, broken_paf)
            if not syntenic:
                sample_qc_rows.append({
                    "haplotype": haplotype, "reference_sample": reference_sample,
                    "sample": sample, "status": "no_retained_syntenic_alignment",
                    "raw_syntenic_alignments": len(raw_syntenic),
                    "postbreak_alignments": len(syntenic_all), "retained_alignments": 0,
                })
                cleaner.remove(raw_paf)
                continue

            windows, window_fasta_records = generate_windows(
                sample_sequence, syntenic, reference, haplotype, sample,
                args.window, args.step, args.min_window_mapped_fraction,
            )
            if not windows:
                sample_qc_rows.append({
                    "haplotype": haplotype, "reference_sample": reference_sample,
                    "sample": sample, "status": "no_complete_windows",
                    "raw_syntenic_alignments": len(raw_syntenic),
                    "postbreak_alignments": len(syntenic_all),
                    "retained_alignments": len(syntenic), "windows": 0,
                })
                cleaner.remove(raw_paf)
                continue
            windows_fasta = sample_dir / "windows.fa"
            window_paf = sample_dir / "windows.best.paf"
            write_fasta(windows_fasta, window_fasta_records)
            runner.run([
                minimap2, "-K", args.minimap_batch, "-t", str(args.threads), "-c", "--eqx",
                "--cs=long", "-x", args.preset, "-k", str(args.window_kmer),
                "--secondary=no", str(genome_target), str(windows_fasta),
            ], window_paf)
            alignments_by_window: Dict[str, List[PafRecord]] = defaultdict(list)
            for alignment in read_paf(window_paf):
                alignments_by_window[alignment.query_name].append(alignment)
            cleaner.remove(windows_fasta, window_paf)
            candidates: List[CandidateWindow] = []
            for window in windows:
                donor = choose_best_alignment(alignments_by_window.get(window.window_id, []))
                if donor is None:
                    continue
                overlap = intervals_overlap(
                    window.acceptor_chrom, window.acceptor_start, window.acceptor_end,
                    donor.target_name, donor.target_start, donor.target_end,
                )
                donor_stats = interval_alignment_stats(donor, donor.query_start, donor.query_end)
                aligned_enough = donor.query_span >= args.window * args.min_window_aligned_fraction
                donor_not_worse = (
                    donor_stats.aligned_bases
                    >= args.min_donor_relative_aligned * window.acceptor_stats.aligned_bases
                    and donor_stats.matches >= window.acceptor_stats.matches
                )
                is_candidate = overlap == 0 and aligned_enough and donor_not_worse
                sample_chrom, sample_start, sample_end, sample_strand = local_to_genome(
                    assemblies[sample], window.qstart, window.qend
                )
                window_row = {
                    "haplotype": haplotype, "reference_sample": reference_sample,
                    "sample": sample, "window_id": window.window_id,
                    "query_start": window.qstart, "query_end": window.qend,
                    "sample_chrom": sample_chrom, "sample_start": sample_start,
                    "sample_end": sample_end, "sample_strand": sample_strand,
                    "acceptor_chrom": window.acceptor_chrom,
                    "acceptor_start": window.acceptor_start,
                    "acceptor_end": window.acceptor_end,
                    "donor_chrom": donor.target_name, "donor_start": donor.target_start,
                    "donor_end": donor.target_end, "donor_strand": donor.strand,
                    "acceptor_matches": window.acceptor_stats.matches,
                    "acceptor_mismatches": window.acceptor_stats.mismatches,
                    "donor_matches": donor_stats.matches,
                    "donor_mismatches": donor_stats.mismatches,
                    "donor_mapq": donor.mapq, "overlap_bp": overlap,
                    "is_candidate": int(is_candidate),
                }
                candidate_writer.writerow(window_row)
                candidate_window_total += 1
                candidate_window_count += int(is_candidate)
                if is_candidate:
                    candidates.append(CandidateWindow(window, donor))
            merged = merge_candidate_windows(candidates, args.merge_gap)
            if not merged:
                sample_qc_rows.append({
                    "haplotype": haplotype, "reference_sample": reference_sample,
                    "sample": sample, "status": "complete_no_candidates",
                    "raw_syntenic_alignments": len(raw_syntenic),
                    "postbreak_alignments": len(syntenic_all),
                    "retained_alignments": len(syntenic), "windows": len(windows),
                    "candidate_windows": len(candidates), "merged_events": 0,
                    "reported_events": 0,
                })
                cleaner.remove(raw_paf)
                continue
            event_records: List[Tuple[str, str]] = []
            event_metadata: Dict[str, Tuple[int, int, int, List[CandidateWindow]]] = {}
            for event_group in merged:
                event_serial += 1
                event_id = f"GC{event_serial:08d}"
                qstart = min(item.window.qstart for item in event_group)
                qend = max(item.window.qend for item in event_group)
                block_index = event_group[0].window.block_index
                event_records.append((event_id, sample_sequence[qstart:qend]))
                event_metadata[event_id] = (qstart, qend, block_index, event_group)
            events_fasta = sample_dir / "candidate_events.fa"
            events_paf = sample_dir / "candidate_events.best.paf"
            write_fasta(events_fasta, event_records)
            runner.run([
                minimap2, "-K", args.minimap_batch, "-t", str(args.threads), "-c", "--eqx",
                "--cs=long", "-x", args.preset, "-k", str(args.window_kmer),
                "--secondary=no", str(genome_target), str(events_fasta),
            ], events_paf)
            event_alignments: Dict[str, List[PafRecord]] = defaultdict(list)
            for alignment in read_paf(events_paf):
                event_alignments[alignment.query_name].append(alignment)
            cleaner.remove(events_fasta)
            reported_before = len(event_rows)
            for event_id, (qstart, qend, block_index, event_group) in event_metadata.items():
                donor = choose_best_alignment(event_alignments.get(event_id, []))
                if donor is None:
                    continue
                acceptor = syntenic[block_index]
                projected = project_query_interval(acceptor, qstart, qend)
                if projected is None:
                    continue
                acceptor_chrom, acceptor_start, acceptor_end, region_strand = local_to_genome(
                    reference, projected[0], projected[1]
                )
                acceptor_strand = "+" if acceptor.strand == region_strand else "-"
                overlap = intervals_overlap(
                    acceptor_chrom, acceptor_start, acceptor_end,
                    donor.target_name, donor.target_start, donor.target_end,
                )
                acceptor_stats = interval_alignment_stats(acceptor, qstart, qend)
                donor_stats = interval_alignment_stats(donor, donor.query_start, donor.query_end)
                base_acceptor = select_raw_acceptor_alignment(
                    raw_syntenic, acceptor, qstart, qend
                )
                informative, tested, donor_support, acceptor_support = informative_counts(
                    base_acceptor, donor, sample_sequence, qstart, qend
                )
                # The paper defines n as every informative difference between
                # donor and acceptor.  Sites matching neither allele are shown
                # separately but remain part of n for the published test.
                p_value, log10_p = binomial_pvalue(informative, acceptor_support)
                mismatch_improvement = acceptor_stats.mismatches - donor_stats.mismatches
                donor_better = (
                    donor_stats.aligned_bases
                    >= args.min_donor_relative_aligned * acceptor_stats.aligned_bases
                    and donor_stats.matches >= acceptor_stats.matches
                    and donor_stats.identity_all > acceptor_stats.identity_all
                )
                is_candidate = overlap == 0 and donor_better
                ratio = (
                    math.inf if donor_stats.mismatches == 0 and acceptor_stats.mismatches > 0
                    else acceptor_stats.mismatches / donor_stats.mismatches
                    if donor_stats.mismatches else 0.0
                )
                paper_support_gate = (
                    mismatch_improvement >= 2 * (qend - qstart) / 10000
                    or ratio > 2
                )
                donor_substitution_identity = (
                    donor_stats.matches / donor_stats.aligned_bases
                    if donor_stats.aligned_bases else 0.0
                )
                passes_alignment = (
                    is_candidate
                    and donor_substitution_identity >= args.min_donor_identity
                    and paper_support_gate
                )
                sample_chrom, sample_start, sample_end, sample_strand = local_to_genome(
                    assemblies[sample], qstart, qend
                )
                event_rows.append({
                    "event_id": event_id, "haplotype": haplotype,
                    "reference_sample": reference_sample, "sample": sample,
                    "query_start": qstart, "query_end": qend,
                    "sample_chrom": sample_chrom, "sample_start": sample_start,
                    "sample_end": sample_end, "sample_strand": sample_strand,
                    "event_length": qend - qstart,
                    "window_count": len(event_group),
                    "acceptor_chrom": acceptor_chrom,
                    "acceptor_start": acceptor_start, "acceptor_end": acceptor_end,
                    "acceptor_strand": acceptor_strand,
                    "donor_chrom": donor.target_name, "donor_start": donor.target_start,
                    "donor_end": donor.target_end, "donor_strand": donor.strand,
                    "donor_mapq": donor.mapq,
                    "acceptor_matches": acceptor_stats.matches,
                    "acceptor_mismatches": acceptor_stats.mismatches,
                    "acceptor_insertions": acceptor_stats.insertions,
                    "acceptor_deletions": acceptor_stats.deletions,
                    "acceptor_identity": format_float(acceptor_stats.identity_all),
                    "donor_matches": donor_stats.matches,
                    "donor_mismatches": donor_stats.mismatches,
                    "donor_insertions": donor_stats.insertions,
                    "donor_deletions": donor_stats.deletions,
                    "donor_identity": format_float(donor_stats.identity_all),
                    "donor_substitution_identity": format_float(donor_substitution_identity),
                    "mismatch_improvement": mismatch_improvement,
                    "informative_sites_total": informative,
                    "informative_sites_tested": tested,
                    "donor_supporting_snvs": donor_support,
                    "acceptor_supporting_snvs": acceptor_support,
                    "other_informative_sites": informative - tested,
                    "p_value": format_float(p_value), "log10_p_value": format_float(log10_p),
                    "acceptor_donor_overlap_bp": overlap,
                    "is_candidate": int(is_candidate),
                    "passes_paper_alignment_filters": int(passes_alignment),
                    "high_confidence_p05": int(
                        passes_alignment and p_value < HIGH_CONFIDENCE_P
                    ),
                    "bh_fdr": "", "high_confidence_fdr05": "",
                })
            sample_qc_rows.append({
                "haplotype": haplotype, "reference_sample": reference_sample,
                "sample": sample, "status": "complete",
                "raw_syntenic_alignments": len(raw_syntenic),
                "postbreak_alignments": len(syntenic_all),
                "retained_alignments": len(syntenic), "windows": len(windows),
                "candidate_windows": len(candidates), "merged_events": len(merged),
                "reported_events": len(event_rows) - reported_before,
            })
            cleaner.remove(raw_paf)

        # All samples in this haplotype have finished using its genome index.
        if not args.no_index:
            cleaner.remove(index)

    sample_coordinate_rows = []
    for haplotype, group in groups.items():
        for sample in group.samples:
            record = assemblies[sample]
            sample_coordinate_rows.append({
                "haplotype": haplotype,
                "sample": sample,
                "region_id": record.region_id,
                "genome_fasta": str(record.genome_fasta),
                "chrom": record.contig,
                "start": record.start,
                "end": record.end,
                "strand": record.strand,
                "coordinate_source": coordinate_sources[sample],
            })
    write_tsv(
        output_dir / "sample_coordinates.tsv", sample_coordinate_rows,
        sample_coordinate_fields,
    )
    write_tsv(output_dir / "reference_manifest.tsv", manifest, manifest_fields)
    runner.write_plan()
    candidate_handle.close()
    if args.dry_run:
        candidate_temporary.unlink()
    else:
        candidate_temporary.replace(candidate_path)
    sample_qc_fields = (
        "haplotype", "reference_sample", "sample", "status", "raw_syntenic_alignments",
        "postbreak_alignments", "retained_alignments", "windows", "candidate_windows",
        "merged_events", "reported_events",
    )
    write_tsv(output_dir / "sample_qc.tsv", sample_qc_rows, sample_qc_fields)
    if args.dry_run:
        metadata = {
            "version": VERSION, "dry_run": True,
            "haplotype_count": len(groups), "sample_count": len(all_samples),
            "extra_assembly_rows": extras, "length_mismatches": length_mismatches,
        }
        (output_dir / "run_summary.json").write_text(json.dumps(metadata, indent=2) + "\n")
        return

    pvalues = [float(row["p_value"]) for row in event_rows]
    adjusted = bh_adjust(pvalues)
    for row, q_value in zip(event_rows, adjusted):
        row["bh_fdr"] = format_float(q_value)
        row["high_confidence_fdr05"] = int(
            bool(row["passes_paper_alignment_filters"])
            and q_value < HIGH_CONFIDENCE_P
        )
    event_fields = (
        "event_id", "haplotype", "reference_sample", "sample", "query_start", "query_end",
        "sample_chrom", "sample_start", "sample_end", "sample_strand",
        "event_length", "window_count", "acceptor_chrom", "acceptor_start", "acceptor_end",
        "acceptor_strand", "donor_chrom", "donor_start", "donor_end", "donor_strand",
        "donor_mapq", "acceptor_matches", "acceptor_mismatches", "acceptor_insertions",
        "acceptor_deletions", "acceptor_identity", "donor_matches", "donor_mismatches",
        "donor_insertions", "donor_deletions", "donor_identity",
        "donor_substitution_identity", "mismatch_improvement",
        "informative_sites_total", "informative_sites_tested", "donor_supporting_snvs",
        "acceptor_supporting_snvs", "other_informative_sites", "p_value", "log10_p_value",
        "bh_fdr", "acceptor_donor_overlap_bp", "is_candidate",
        "passes_paper_alignment_filters", "high_confidence_p05", "high_confidence_fdr05",
    )
    write_tsv(output_dir / "candidate_events.tsv", event_rows, event_fields)
    bed_rows = []
    for row in event_rows:
        if row["is_candidate"]:
            bed_rows.append({
                "chrom": row["acceptor_chrom"], "start": row["acceptor_start"],
                "end": row["acceptor_end"], "name": row["event_id"],
                "score": min(1000, int(row["donor_supporting_snvs"])),
                "strand": row["acceptor_strand"], "donor_chrom": row["donor_chrom"],
                "donor_start": row["donor_start"], "donor_end": row["donor_end"],
                "sample": row["sample"], "haplotype": row["haplotype"],
                "sample_chrom": row["sample_chrom"],
                "sample_start": row["sample_start"], "sample_end": row["sample_end"],
                "sample_strand": row["sample_strand"],
                "p_value": row["p_value"], "bh_fdr": row["bh_fdr"],
            })
    bed_fields = (
        "chrom", "start", "end", "name", "score", "strand", "donor_chrom", "donor_start",
        "donor_end", "sample", "haplotype", "sample_chrom", "sample_start", "sample_end",
        "sample_strand", "p_value", "bh_fdr",
    )
    bed_path = output_dir / "candidate_events.bed"
    with bed_path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("#" + "\t".join(bed_fields) + "\n")
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=bed_fields, lineterminator="\n")
        for row in bed_rows:
            writer.writerow(row)
    high_confidence = [row for row in event_rows if row["high_confidence_p05"]]
    write_tsv(output_dir / "high_confidence_events.tsv", high_confidence, event_fields)

    summary = {
        "version": VERSION, "completed": True, "dry_run": False,
        "inputs": {
            "haplotypes": str(args.haplotypes.resolve()),
            "assemblies": str(args.assemblies.resolve()),
            "region_fasta": str(args.region_fasta.resolve()),
        },
        "parameters": {
            "window": args.window, "step": args.step, "break_sv": args.break_sv,
            "min_syntenic_fraction": args.min_syntenic_fraction,
            "min_donor_identity": args.min_donor_identity,
            "high_confidence_p_threshold": HIGH_CONFIDENCE_P,
        },
        "counts": {
            "haplotypes": len(groups), "samples": len(all_samples),
            "mapped_windows_reported": candidate_window_total,
            "candidate_windows": candidate_window_count,
            "candidate_events": sum(bool(row["is_candidate"]) for row in event_rows),
            "paper_alignment_filtered_events": sum(
                bool(row["passes_paper_alignment_filters"]) for row in event_rows
            ),
            "high_confidence_p05_events": len(high_confidence),
            "high_confidence_fdr05_events": sum(
                bool(row["high_confidence_fdr05"]) for row in event_rows
            ),
        },
        "notes": {
            "coordinates": "0-based half-open",
            "p_value": "one-sided Binomial(n, 0.5) CDF; no multiple-testing correction",
            "bh_fdr": "Benjamini-Hochberg value supplied as an additional field",
        },
        "extra_assembly_rows": extras,
        "length_mismatches": length_mismatches,
        "cleanup": {
            "enabled": cleaner.enabled,
            "removed_files": cleaner.removed_files,
            "removed_bytes": cleaner.removed_bytes,
            "log": "cleanup.log.tsv" if cleaner.removed_files else None,
            "variant_analysis_inputs_preserved": True,
        },
    }
    (output_dir / "run_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    if cleaner.removed_files:
        print(f"Cleaned {cleaner.removed_files} disposable intermediates "
              f"({cleaner.removed_bytes / 1024**3:.3f} GiB); "
              "variant-analysis inputs retained. See cleanup.log.tsv.", file=sys.stderr)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Find gene-conversion candidates with one reference per structural haplotype",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--haplotypes", type=Path, required=True,
                        help="two-column haplotype/sample TSV; optional third is_reference column")
    parser.add_argument("--assemblies", type=Path, required=True,
                        help=(
                            "assembly TSV: sample/genome_fasta/region_id, with optional "
                            "contig/start/end/strand coordinates"
                        ))
    parser.add_argument("--region-fasta", type=Path, required=True,
                        help="uncompressed FASTA containing one target-region record per sample")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--minimap2", default="minimap2")
    parser.add_argument("--rustybam", default=None,
                        help="rustybam executable; auto-detect rustybam then rb when omitted")
    parser.add_argument("--preset", default="asm20")
    parser.add_argument("--min-chain-score", type=int, default=25000)
    parser.add_argument("--minimap-batch", default="8G")
    parser.add_argument("--break-sv", type=int, default=10000)
    parser.add_argument("--min-syntenic-fraction", type=float, default=0.10,
                        help="minimum post-break target span / structural-reference region length")
    parser.add_argument("--window", type=int, default=1000)
    parser.add_argument("--step", type=int, default=100)
    parser.add_argument("--window-kmer", type=int, default=15)
    parser.add_argument("--min-window-mapped-fraction", type=float, default=0.90)
    parser.add_argument("--min-window-aligned-fraction", type=float, default=0.90)
    parser.add_argument("--min-donor-relative-aligned", type=float, default=0.90)
    parser.add_argument("--min-donor-identity", type=float, default=0.995,
                        help="paper-style final donor identity filter; raw candidates are retained")
    parser.add_argument("--merge-gap", type=int, default=0,
                        help="maximum gap allowed while connecting windows on both query and donor")
    parser.add_argument("--trim-remove-contained", action="store_true",
                        help="pass --remove-contained to rustybam trim-paf")
    parser.add_argument("--include-reference", action="store_true",
                        help="also analyze the chosen structural reference against itself")
    parser.add_argument("--allow-region-length-mismatch", action="store_true")
    parser.add_argument("--no-index", action="store_true",
                        help="map directly to genome FASTA rather than building a reusable .mmi")
    parser.add_argument("--resume", action="store_true",
                        help="reuse retained non-empty external alignment outputs; cleaned outputs are regenerated")
    parser.add_argument("--keep-intermediates", action="store_true",
                        help="disable incremental cleanup of disposable FASTA/PAF files and generated .mmi indexes")
    parser.add_argument("--dry-run", action="store_true",
                        help="validate inputs, choose references, and write initial commands.sh only")
    return parser


def validate_args(args: argparse.Namespace) -> None:
    if args.threads < 1:
        raise PipelineError("--threads must be at least 1")
    for name in ("break_sv", "window", "step", "window_kmer", "min_chain_score"):
        if getattr(args, name) < 1:
            raise PipelineError(f"--{name.replace('_', '-')} must be positive")
    if args.step > args.window:
        raise PipelineError("--step cannot exceed --window")
    for name in (
        "min_syntenic_fraction", "min_window_mapped_fraction",
        "min_window_aligned_fraction", "min_donor_relative_aligned", "min_donor_identity",
    ):
        value = getattr(args, name)
        if not 0 <= value <= 1:
            raise PipelineError(f"--{name.replace('_', '-')} must be in [0, 1]")
    if args.merge_gap < 0:
        raise PipelineError("--merge-gap must be non-negative")


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        validate_args(args)
        pipeline(args)
    except (PipelineError, OSError) as error:
        parser.exit(2, f"error: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
