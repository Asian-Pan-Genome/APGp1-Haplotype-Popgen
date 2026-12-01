#!/usr/bin/env python3
"""Describe Q-versus-acceptor variants and donor support in called IGC events.

Uses saved FASTA/PAF files from find_gene_conversion.py; no aligner or genome
FASTA is required. Acceptor alleles refer to the representative reference,
not a reconstructed historical ancestor. Output alleles use the acceptor
assembly's forward strand; all coordinates are zero-based, half-open.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

if __package__:
    from .find_gene_conversion import (
        AssemblyRecord, CS_RE, DNA, FastaStore, PafRecord, PipelineError,
        choose_best_alignment, cigar_ops, local_to_genome, parse_bool,
        project_query_interval, read_paf, reverse_complement, safe_name,
    )
else:
    from find_gene_conversion import (
        AssemblyRecord, CS_RE, DNA, FastaStore, PafRecord, PipelineError,
        choose_best_alignment, cigar_ops, local_to_genome, parse_bool,
        project_query_interval, read_paf, reverse_complement, safe_name,
    )


VERSION = "1.0.0"
TYPES = ("SNV", "INS", "DEL", "DELINS")
SUPPORTS = ("donor_supported", "acceptor_like", "other", "unresolved")
EVENT_REQUIRED = (
    "event_id", "haplotype", "reference_sample", "sample", "query_start", "query_end",
    "acceptor_chrom", "acceptor_start", "acceptor_end", "acceptor_strand",
    "donor_chrom", "donor_start", "donor_end", "donor_strand",
)
VARIANT_FIELDS = (
    "event_id", "variant_id", "haplotype", "reference_sample", "sample",
    "variant_type", "query_start", "query_end",
    "sample_chrom", "sample_start", "sample_end", "sample_strand",
    "sample_coordinate_source", "acceptor_chrom", "acceptor_start", "acceptor_end",
    "acceptor_strand", "ref_allele", "alt_allele", "ref_length", "alt_length",
    "length_change", "donor_support", "support_method", "support_reason",
    "donor_allele", "donor_chrom", "donor_evidence_start", "donor_evidence_end",
    "donor_strand", "evidence_query_start", "evidence_query_end",
    "acceptor_context", "sample_context", "donor_context", "event_p_value", "event_bh_fdr",
)
SUMMARY_FIELDS = (
    *EVENT_REQUIRED, "p_value", "bh_fdr", "event_length", "analysis_status", "error",
    "variant_count", *(f"{kind.lower()}_count" for kind in TYPES),
    *(f"{support}_count" for support in SUPPORTS),
    *(f"donor_supported_{kind.lower()}_count" for kind in TYPES),
    "inserted_bases", "deleted_bases", "donor_supported_inserted_bases",
    "donor_supported_deleted_bases", "excluded_ambiguous_count", "boundary_indel_count",
    "donor_aligned_query_bases", "sample_coordinate_source",
)


def read_table(path: Path, required: Sequence[str]) -> List[Dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(required) - set(reader.fieldnames or ())
        if missing:
            raise PipelineError(f"{path}: missing columns: {', '.join(sorted(missing))}")
        rows = []
        for line, row in enumerate(reader, 2):
            if None in row or any(row.get(key) in {None, ""} for key in required):
                raise PipelineError(f"{path}: malformed or incomplete row {line}")
            rows.append(row)
    return rows


def required_file(path: Path) -> Path:
    if not path.is_file():
        raise PipelineError(f"required pipeline intermediate is missing: {path}")
    return path


def coordinates(row: Mapping[str, str], sample: str, chrom_column: str) -> AssemblyRecord:
    record = AssemblyRecord(
        sample, Path(row.get("genome_fasta") or "."), row[chrom_column],
        int(row["start"]), int(row["end"]), row["strand"], row.get("region_id", sample),
    )
    if not record.contig or record.strand not in {"+", "-"} or record.start < 0 or record.end <= record.start:
        raise PipelineError(f"invalid coordinate manifest for {sample!r}")
    return record


@dataclass(frozen=True)
class Column:
    """One aligned base, or one complete gap run, in query-forward orientation."""

    qstart: int
    qend: int
    tstart: int
    tend: int
    ref: str
    alt: str


@dataclass
class AlignmentView:
    mapping: PafRecord
    query: str
    target: str
    target_offset: int
    columns: List[Column]
    bases: Dict[int, Tuple[str, int]]

    def between(self, left: int, right: int) -> Tuple[str, int, int]:
        """Target haplotype including two query anchors, oriented as the query."""
        tleft, tright = self.bases[left][1], self.bases[right][1]
        start, end = min(tleft, tright), max(tleft, tright) + 1
        seq = self.target[start - self.target_offset:end - self.target_offset]
        if self.mapping.strand == "-":
            seq = reverse_complement(seq)
        return seq, start, end


def build_view(mapping: PafRecord, query: str, target: str, start: int, end: int,
               target_offset: int = 0, query_offset: int = 0) -> AlignmentView:
    """Expand only the requested interval; obtain alleles from actual sequence."""
    if mapping.query_length + query_offset > len(query):
        raise PipelineError("PAF query length disagrees with saved query FASTA")
    if not (target_offset <= mapping.target_start <= mapping.target_end <= target_offset + len(target)):
        raise PipelineError("PAF target coordinates disagree with saved target sequence")
    operations = cigar_ops(mapping)
    for length, op in operations:
        if length <= 0 or op not in {"=", "X", "M", "I", "D"}:
            raise PipelineError(f"unsupported genomic alignment CIGAR operation {length}{op}")
    if (sum(length for length, op in operations if op != "D") != mapping.query_span
            or sum(length for length, op in operations if op != "I") != mapping.target_span):
        raise PipelineError("CIGAR consumption does not match PAF endpoints")
    qcursor = query_offset + (mapping.query_start if mapping.strand == "+" else mapping.query_end)
    tcursor = mapping.target_start
    columns = []
    forward = mapping.strand == "+"
    for length, op in operations:
        consumes_q, consumes_t = op != "D", op != "I"
        q0 = qcursor if forward or not consumes_q else qcursor - length
        q1 = qcursor + length if forward and consumes_q else qcursor
        if op in {"=", "X", "M"}:
            for qpos in range(max(start, q0), min(end, q1)):
                tpos = tcursor + (qpos - q0 if forward else q1 - 1 - qpos)
                ref = target[tpos - target_offset].upper()
                if not forward:
                    ref = reverse_complement(ref)
                alt = query[qpos].upper()
                if ref in DNA and alt in DNA and (
                    (op == "=" and ref != alt) or (op == "X" and ref == alt)
                ):
                    raise PipelineError("CIGAR disagrees with saved FASTA; check that results are from the same run")
                columns.append(Column(qpos, qpos + 1, tpos, tpos + 1, ref, alt))
        elif op == "I" and q0 < end and q1 > start:
            columns.append(Column(q0, q1, tcursor, tcursor, "", query[q0:q1].upper()))
        elif op == "D" and start <= qcursor <= end:
            ref = target[tcursor - target_offset:tcursor - target_offset + length].upper()
            if not forward:
                ref = reverse_complement(ref)
            columns.append(Column(qcursor, qcursor, tcursor, tcursor + length, ref, ""))
        if consumes_q:
            qcursor += length if forward else -length
        if consumes_t:
            tcursor += length
    expected_query_end = query_offset + (mapping.query_end if forward else mapping.query_start)
    if qcursor != expected_query_end or tcursor != mapping.target_end:
        raise PipelineError("CIGAR consumption does not match PAF endpoints")
    # qstart puts an insertion before a following deletion; at the same boundary
    # a target-only deletion precedes a query base. Relative order of gaps is
    # handled by joining contiguous gap runs below.
    columns.sort(key=lambda col: (col.qstart, col.qend))
    bases = {
        col.qstart: (col.ref, col.tstart)
        for col in columns if col.ref and col.alt
    }
    return AlignmentView(mapping, query, target, target_offset, columns, bases)


def donor_target_sequence(mapping: PafRecord, event_query: str) -> str:
    """Reconstruct target-forward donor sequence from a validated minimap2 cs tag."""
    cs = mapping.tag("cs") or ""
    tokens = CS_RE.findall(cs)
    if not cs or "".join(tokens) != cs:
        raise PipelineError("donor PAF requires a valid cs:Z tag; regenerate with --cs=long")
    if mapping.query_length != len(event_query):
        raise PipelineError("event donor PAF query length disagrees with event interval")
    query = event_query[mapping.query_start:mapping.query_end].upper()
    if mapping.strand == "-":
        query = reverse_complement(query)
    parts, cursor = [], 0
    for token in tokens:
        op = token[0]
        if op == "~":
            raise PipelineError("spliced donor alignments are not supported")
        if op == "-":
            parts.append(token[1:].upper())
            continue
        if op == ":":
            count = int(token[1:])
            expected = query[cursor:cursor + count]
            if len(expected) != count:
                raise PipelineError("cs match exceeds query alignment")
            parts.append(expected)
        elif op == "*":
            count, expected = 1, token[2].upper()
            parts.append(token[1].upper())
        else:
            count, expected = len(token) - 1, token[1:].upper()
            if op == "=":
                parts.append(expected)
        if query[cursor:cursor + count] != expected:
            raise PipelineError("donor cs tag disagrees with saved event sequence")
        cursor += count
    result = "".join(parts)
    if cursor != len(query) or len(result) != mapping.target_span:
        raise PipelineError("donor cs tag consumption does not match PAF endpoints")
    return result


def variant_type(col: Column) -> str:
    if not col.ref:
        return "INS"
    if not col.alt:
        return "DEL"
    return "SNV" if len(col.ref) == len(col.alt) == 1 else "DELINS"


def differences(view: AlignmentView, start: int, end: int) -> Tuple[List[Column], Counter]:
    """Keep SNVs separate; join consecutive insertion/deletion operations."""
    edits, counts, gap = [], Counter(), []

    def emit(col: Column) -> None:
        if col.ref == col.alt:
            return
        if col.qstart < start or col.qend > end or (col.qstart == col.qend and col.qstart in {start, end}):
            counts["boundary_indel_count"] += 1
        elif any(base not in DNA for base in col.ref + col.alt):
            counts["excluded_ambiguous_count"] += 1
        else:
            edits.append(col)

    def flush() -> None:
        if not gap:
            return
        # Target sequence, unlike gap operation order, defines a complex allele.
        tstart, tend = min(col.tstart for col in gap), max(col.tend for col in gap)
        qstart, qend = min(col.qstart for col in gap), max(col.qend for col in gap)
        ref = view.target[tstart - view.target_offset:tend - view.target_offset]
        if view.mapping.strand == "-":
            ref = reverse_complement(ref)
        emit(Column(qstart, qend, tstart, tend, ref, view.query[qstart:qend]))
        gap.clear()

    for col in view.columns:
        relevant = col.qstart < end and col.qend > start if col.qend > col.qstart else start <= col.qstart <= end
        if not relevant:
            flush()
            continue
        if not col.ref or not col.alt:
            gap.append(col)
        else:
            flush()
            emit(col)
    flush()
    return edits, counts


def leftmost_gap_start(edit: Column, query: str, lower_bound: int) -> int:
    """Find the leftmost equivalent pure indel boundary in query coordinates.

    Only used to expand evidence bounds, never to rewrite reported alleles.
    Cycling through the gap allele avoids repeatedly allocating long strings.
    """
    if bool(edit.ref) == bool(edit.alt):
        return edit.qstart
    sequence = edit.ref or edit.alt
    pos, shift = edit.qstart, 0
    while pos > lower_bound and query[pos - 1] in DNA and query[pos - 1] == sequence[-1 - shift % len(sequence)]:
        pos -= 1
        shift += 1
    return pos


def donor_evidence(edit: Column, acceptor: AlignmentView, donor: AlignmentView,
                   event_start: int, event_end: int, anchor_search: int) -> Dict[str, object]:
    result: Dict[str, object] = {
        "donor_support": "unresolved", "support_method": "base",
        "support_reason": "donor_not_aligned_at_variant", "donor_allele": None,
        "donor_evidence_start": "", "donor_evidence_end": "",
        "evidence_query_start": edit.qstart, "evidence_query_end": edit.qend,
        "acceptor_context": edit.ref, "sample_context": edit.alt, "donor_context": None,
    }
    if variant_type(edit) == "SNV":
        base = donor.bases.get(edit.qstart)
        if base is None:
            return result
        allele, position = base
        result.update(donor_allele=allele, donor_context=allele,
                      donor_evidence_start=position, donor_evidence_end=position + 1)
        if allele not in DNA:
            result["support_reason"] = "ambiguous_donor_base"
            return result
        reference, sample = edit.ref, edit.alt
    else:
        result["support_method"] = "flanked_haplotype"

        def shared_anchor(qpos: int) -> bool:
            a, d = acceptor.bases.get(qpos), donor.bases.get(qpos)
            return bool(a and d and a[0] in DNA and a[0] == d[0] == acceptor.query[qpos])

        # A homopolymer/tandem-repeat gap may occur at different CIGAR offsets
        # in Q-A and Q-D. Include all equivalent gap placements before choosing
        # anchors; otherwise the same donor deletion could look like support.
        lower, upper = edit.qstart, edit.qend
        equivalent_lower = leftmost_gap_start(edit, acceptor.query, event_start)
        gaps = []
        for view in (acceptor, donor):
            for col in view.columns:
                if bool(col.ref) == bool(col.alt):
                    continue
                gaps.append((leftmost_gap_start(col, acceptor.query, event_start), col))
        previous = None
        while previous != (equivalent_lower, lower, upper):
            previous = equivalent_lower, lower, upper
            for normalized, col in gaps:
                if normalized <= upper and col.qend >= equivalent_lower:
                    equivalent_lower = min(equivalent_lower, normalized)
                    # Enclose observed gaps, not every theoretical repeat
                    # placement: an unobserved placement at the event boundary
                    # need not discard evidence with valid internal anchors.
                    lower = min(lower, col.qstart)
                    upper = max(upper, col.qend)
        left = next((pos for pos in range(lower - 1, max(event_start, lower - anchor_search) - 1, -1)
                     if shared_anchor(pos)), None)
        right = next((pos for pos in range(upper, min(event_end, upper + anchor_search))
                      if shared_anchor(pos)), None)
        if left is None or right is None:
            result["support_reason"] = "missing_shared_flanking_anchors"
            return result
        reference, _, _ = acceptor.between(left, right)
        allele, dstart, dend = donor.between(left, right)
        sample = acceptor.query[left:right + 1]
        result.update(
            donor_evidence_start=dstart, donor_evidence_end=dend,
            evidence_query_start=left, evidence_query_end=right + 1,
            acceptor_context=reference, sample_context=sample, donor_context=allele,
        )
        if any(base not in DNA for base in reference + sample + allele):
            result["support_reason"] = "ambiguous_context_sequence"
            return result
        if reference == sample:
            result["support_reason"] = "alignment_difference_without_net_context_change"
            return result
    if allele == sample:
        result.update(donor_support="donor_supported", support_reason="matches_sample",
                      donor_allele=edit.alt)
    elif allele == reference:
        result.update(donor_support="acceptor_like", support_reason="matches_acceptor",
                      donor_allele=edit.ref)
    else:
        result.update(donor_support="other", support_reason="matches_neither_haplotype")
    return result


def recover_acceptor(event: Mapping[str, str], records: Sequence[PafRecord],
                     reference: AssemblyRecord, query_length: int) -> PafRecord:
    start, end = int(event["query_start"]), int(event["query_end"])
    matching = []
    for record in records:
        if record.query_name != "QUERY_REGION" or record.target_name != "REFERENCE_REGION":
            continue
        if record.query_length != query_length or record.query_start > start or record.query_end < end:
            continue
        projected = project_query_interval(record, start, end)
        if projected is None:
            continue
        chrom, tstart, tend, region_strand = local_to_genome(reference, *projected[:2])
        strand = "+" if record.strand == region_strand else "-"
        if (chrom, tstart, tend, strand) == (
            event["acceptor_chrom"], int(event["acceptor_start"]), int(event["acceptor_end"]),
            event["acceptor_strand"],
        ):
            matching.append(record)
    best = choose_best_alignment(matching)
    if best is None:
        raise PipelineError("no saved syntenic alignment reproduces this event's acceptor coordinates")
    return best


def recover_donor(event: Mapping[str, str], records: Sequence[PafRecord]) -> PafRecord:
    matching = [record for record in records if (
        record.query_name == event["event_id"] and record.target_name == event["donor_chrom"]
        and record.target_start == int(event["donor_start"])
        and record.target_end == int(event["donor_end"])
        and record.strand == event["donor_strand"]
    )]
    best = choose_best_alignment(matching)
    if best is None:
        raise PipelineError("no saved event alignment reproduces this event's donor coordinates")
    return best


def sample_projection(event: Mapping[str, str], record: Optional[AssemblyRecord],
                      start: int, end: int) -> Dict[str, object]:
    if record is not None:
        chrom, low, high, strand = local_to_genome(record, start, end)
        source = "sample_coordinates.tsv"
    elif all(event.get(field) for field in ("sample_chrom", "sample_start", "sample_end", "sample_strand")):
        qstart, qend = int(event["query_start"]), int(event["query_end"])
        sstart, send = int(event["sample_start"]), int(event["sample_end"])
        chrom, strand = event["sample_chrom"], event["sample_strand"]
        if send - sstart != qend - qstart or strand not in {"+", "-"}:
            raise PipelineError("sample event coordinates are not a collinear projection of query coordinates")
        if strand == "+":
            low, high = sstart + start - qstart, sstart + end - qstart
        else:
            low, high = send - (end - qstart), send - (start - qstart)
        source = "event_columns"
    else:
        chrom, low, high, strand, source = "", "", "", "", "unavailable"
    return dict(sample_chrom=chrom, sample_start=low, sample_end=high,
                sample_strand=strand, sample_coordinate_source=source)


def analyze_event(event: Mapping[str, str], query: str, reference_seq: str,
                  reference: AssemblyRecord, sample: Optional[AssemblyRecord],
                  acceptor_records: Sequence[PafRecord], donor_records: Sequence[PafRecord],
                  anchor_search: int) -> Tuple[List[Dict[str, object]], Dict[str, object]]:
    start, end = int(event["query_start"]), int(event["query_end"])
    if not 0 <= start < end <= len(query):
        raise PipelineError("event query interval is outside the saved query sequence")
    if reference.region_length != len(reference_seq):
        raise PipelineError("reference coordinates and region FASTA length differ; exact variant projection is unavailable")
    if sample is not None and sample.region_length != len(query):
        raise PipelineError("sample coordinates and query FASTA length differ; exact variant projection is unavailable")
    amapping = recover_acceptor(event, acceptor_records, reference, len(query))
    if amapping.target_length != len(reference_seq):
        raise PipelineError("syntenic PAF target length disagrees with reference region FASTA")
    dmapping = recover_donor(event, donor_records)
    donor_seq = donor_target_sequence(dmapping, query[start:end])
    aview = build_view(amapping, query, reference_seq, start, end)
    dview = build_view(dmapping, query, donor_seq, start, end,
                       target_offset=dmapping.target_start, query_offset=start)
    edits, exclusions = differences(aview, start, end)
    rows = []
    flip = event["acceptor_strand"] == "-"

    def allele(value: Optional[str]) -> str:
        if value is None:
            return "."
        return (reverse_complement(value) if flip else value) or "-"

    for index, edit in enumerate(edits, 1):
        chrom, low, high, _ = local_to_genome(reference, edit.tstart, edit.tend)
        evidence = donor_evidence(edit, aview, dview, start, end, anchor_search)
        for key in ("donor_allele", "acceptor_context", "sample_context", "donor_context"):
            evidence[key] = allele(evidence[key])
        rows.append({
            "event_id": event["event_id"], "variant_id": f"{event['event_id']}.V{index:06d}",
            "haplotype": event["haplotype"], "reference_sample": event["reference_sample"],
            "sample": event["sample"], "variant_type": variant_type(edit),
            "query_start": edit.qstart, "query_end": edit.qend,
            **sample_projection(event, sample, edit.qstart, edit.qend),
            "acceptor_chrom": chrom, "acceptor_start": low, "acceptor_end": high,
            "acceptor_strand": event["acceptor_strand"], "ref_allele": allele(edit.ref),
            "alt_allele": allele(edit.alt), "ref_length": len(edit.ref),
            "alt_length": len(edit.alt), "length_change": len(edit.alt) - len(edit.ref),
            **evidence, "donor_chrom": dmapping.target_name, "donor_strand": dmapping.strand,
            "event_p_value": event.get("p_value", ""), "event_bh_fdr": event.get("bh_fdr", ""),
        })
    counts = Counter(row["variant_type"].lower() + "_count" for row in rows)
    counts.update(row["donor_support"] + "_count" for row in rows)
    supported = [row for row in rows if row["donor_support"] == "donor_supported"]
    counts.update("donor_supported_" + row["variant_type"].lower() + "_count" for row in supported)
    summary = {key: event.get(key, "") for key in SUMMARY_FIELDS}
    summary.update({key: 0 for key in SUMMARY_FIELDS if key.endswith("_count")})
    summary.update(counts)
    summary.update(exclusions)
    summary.update(
        variant_count=len(rows), analysis_status="ok", error="", event_length=end - start,
        inserted_bases=sum(row["alt_length"] for row in rows if row["variant_type"] in {"INS", "DELINS"}),
        deleted_bases=sum(row["ref_length"] for row in rows if row["variant_type"] in {"DEL", "DELINS"}),
        donor_supported_inserted_bases=sum(row["alt_length"] for row in supported if row["variant_type"] in {"INS", "DELINS"}),
        donor_supported_deleted_bases=sum(row["ref_length"] for row in supported if row["variant_type"] in {"DEL", "DELINS"}),
        donor_aligned_query_bases=dmapping.query_span,
        sample_coordinate_source=sample_projection(event, sample, start, end)["sample_coordinate_source"],
    )
    return rows, summary


def run(args: argparse.Namespace) -> Dict[str, object]:
    pipeline_dir = args.pipeline_dir.resolve()
    events_path = (args.events or pipeline_dir / "high_confidence_events.tsv").resolve()
    output_dir = (args.output_dir or pipeline_dir / "event_variants").resolve()
    selected_events = read_table(events_path, EVENT_REQUIRED)
    selected_events = [event for event in selected_events if (
        args.selection == "all" or parse_bool(event.get(args.selection, ""))
    )]
    if args.selection != "all":
        # Validate the requested selection even when the table has no data rows.
        read_table(events_path, (*EVENT_REQUIRED, args.selection))
    event_ids = [event["event_id"] for event in selected_events]
    if len(event_ids) != len(set(event_ids)):
        raise PipelineError("duplicate selected event_id values; use results from a single pipeline run")
    references = read_table(pipeline_dir / "reference_manifest.tsv", (
        "haplotype", "reference_sample", "contig", "start", "end", "strand",
    ))
    reference_map = {}
    for row in references:
        key = row["haplotype"], row["reference_sample"]
        if key in reference_map:
            raise PipelineError(f"duplicate reference manifest entry: {key}")
        reference_map[key] = coordinates(row, row["reference_sample"], "contig")
    sample_map = {}
    sample_path = pipeline_dir / "sample_coordinates.tsv"
    if sample_path.is_file():
        for row in read_table(sample_path, ("haplotype", "sample", "chrom", "start", "end", "strand")):
            key = row["haplotype"], row["sample"]
            if key in sample_map:
                raise PipelineError(f"duplicate sample coordinate entry: {key}")
            sample_map[key] = coordinates(row, row["sample"], "chrom")
    grouped = defaultdict(list)
    for event in selected_events:
        grouped[event["haplotype"], event["reference_sample"], event["sample"]].append(event)
    output_dir.mkdir(parents=True, exist_ok=True)
    names = ("event_variants.tsv", "donor_supported_variants.tsv", "event_variant_summary.tsv")
    destinations = [output_dir / name for name in (*names, "run_summary.json")]
    if events_path in destinations:
        raise PipelineError("output path would overwrite the input event table")
    totals = Counter(events_selected=len(selected_events))
    # Stage output so a failed run cannot replace a previous successful table.
    import tempfile
    with tempfile.TemporaryDirectory(prefix=".variants-", dir=output_dir) as temp:
        staging = Path(temp)
        with (staging / names[0]).open("w", newline="") as all_handle, \
             (staging / names[1]).open("w", newline="") as donor_handle, \
             (staging / names[2]).open("w", newline="") as summary_handle:
            writers = [csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
                       for handle, fields in ((all_handle, VARIANT_FIELDS), (donor_handle, VARIANT_FIELDS),
                                              (summary_handle, SUMMARY_FIELDS))]
            for writer in writers:
                writer.writeheader()
            for (haplotype, reference_sample, sample), events in grouped.items():
                load_error = None
                try:
                    reference = reference_map.get((haplotype, reference_sample))
                    if reference is None:
                        raise PipelineError("event reference is absent from reference_manifest.tsv")
                    hap_dir = pipeline_dir / "haplotypes" / safe_name(haplotype)
                    sample_dir = hap_dir / "samples" / safe_name(sample)
                    query = FastaStore(required_file(sample_dir / "query_region.fa")).fetch("QUERY_REGION")
                    reference_seq = FastaStore(required_file(hap_dir / "reference_region.fa")).fetch("REFERENCE_REGION")
                    # The filtered CIGAR defines the actual acceptor used to call
                    # the event, and raw CIGAR is a fallback for older directories.
                    syntenic_path = sample_dir / "syntenic.filtered.paf"
                    if not syntenic_path.is_file():
                        syntenic_path = sample_dir / "syntenic.raw.paf"
                    acceptors = read_paf(required_file(syntenic_path))
                    donors_by_id = defaultdict(list)
                    for mapping in read_paf(required_file(sample_dir / "candidate_events.best.paf")):
                        donors_by_id[mapping.query_name].append(mapping)
                except (PipelineError, OSError, ValueError) as error:
                    load_error = str(error)
                for event in events:
                    try:
                        if load_error:
                            raise PipelineError(load_error)
                        rows, summary = analyze_event(
                            event, query, reference_seq, reference, sample_map.get((haplotype, sample)),
                            acceptors, donors_by_id.get(event["event_id"], []), args.anchor_search,
                        )
                    except (PipelineError, OSError, ValueError) as error:
                        message = f"{event['event_id']}: {error}"
                        if not args.keep_going:
                            raise PipelineError(message) from error
                        print(f"warning: {message}", file=sys.stderr)
                        summary = {key: event.get(key, "") for key in SUMMARY_FIELDS}
                        summary.update(analysis_status="error", error=str(error))
                        writers[2].writerow(summary)
                        totals["events_failed"] += 1
                        continue
                    writers[2].writerow(summary)
                    totals["events_analyzed"] += 1
                    totals["variants"] += len(rows)
                    totals["excluded_ambiguous_count"] += summary["excluded_ambiguous_count"]
                    totals["boundary_indel_count"] += summary["boundary_indel_count"]
                    for row in rows:
                        writers[0].writerow(row)
                        totals[row["donor_support"]] += 1
                        if row["donor_support"] == "donor_supported":
                            writers[1].writerow(row)
        report = {
            "version": VERSION, "pipeline_dir": str(pipeline_dir), "events": str(events_path),
            "selection": args.selection, "anchor_search": args.anchor_search,
            "counts": {key: totals[key] for key in (
                "events_selected", "events_analyzed", "events_failed", "variants", *SUPPORTS,
                "excluded_ambiguous_count", "boundary_indel_count",
            )},
            "complete": totals["events_failed"] == 0,
            "notes": {
                "coordinates": "0-based half-open; zero-width intervals represent insertion/deletion boundaries",
                "alleles": "acceptor genome forward; '-' empty allele; '.' unavailable allele",
                "acceptor": "representative reference proxy, not a reconstructed ancestor",
                "indels": "alignment-defined, not VCF-normalized; donor support compares shared-flank haplotypes",
                "donor": "support from the candidate reference donor is not proof of historical origin",
                "p_values": "event-level values copied unchanged; no variant-level significance test",
            },
        }
        (staging / "run_summary.json").write_text(json.dumps(report, indent=2) + "\n")
        for name in (*names, "run_summary.json"):
            (staging / name).replace(output_dir / name)
    print(f"Analyzed {totals['events_analyzed']} events: {totals['variants']} variants, "
          f"{totals['donor_supported']} donor-supported; output: {output_dir}")
    return report


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--pipeline-dir", type=Path, required=True, help="completed gene-conversion output directory")
    parser.add_argument("--events", type=Path, help="event TSV; defaults to pipeline-dir/high_confidence_events.tsv")
    parser.add_argument("--output-dir", type=Path, help="defaults to pipeline-dir/event_variants")
    parser.add_argument("--selection", choices=("high_confidence_p05", "high_confidence_fdr05", "all"),
                        default="high_confidence_p05", help="event-table flag required for analysis")
    parser.add_argument("--anchor-search", type=int, default=50,
                        help="query flank bases to search beyond repeat-adjusted indel bounds")
    parser.add_argument("--keep-going", action="store_true", help="record failed events and continue; exits 1 if any fail")
    args = parser.parse_args(argv)
    if args.anchor_search < 1:
        parser.error("--anchor-search must be positive")
    try:
        report = run(args)
    except (PipelineError, OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    return 0 if report["complete"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
