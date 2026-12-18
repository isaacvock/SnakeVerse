#!/usr/bin/env python3
"""Fragment-accurate oligo/amplicon & paired-end span counting with target-level UMI deduplication.

Reads coordinate-sorted raw aligner BAMs directly so paired-end mates are evaluated
jointly without upstream per-record samtools filtering orphaning mates, and collapses
UMIs per target (`contig` or `(contig, start, end, strand)`) rather than by 5'-trimmed
alignment coordinate so 1-2 bp adapter/quality trim jitter cannot split PCR duplicate
families.
"""

from __future__ import annotations

from collections import Counter, defaultdict, deque
import argparse
import csv
import gzip
from pathlib import Path
import re
from typing import Iterable

import pysam

BARCODE_STAMP_RE = re.compile(
    r"\|BC=(?P<label>[A-Za-z0-9_.-]+):(?P<seq>[ACGTRYSWKMBDHVN]+)(?=_|$)"
)
UMI_ALPHABET = ("A", "C", "G", "T", "N")

SUMMARY_FIELDS = (
    "sample",
    "layout",
    "mode",
    "strand_mode",
    "umi_enabled",
    "total_fragments",
    "counted_fragments_pre_dedup",
    "final_molecules_or_fragments",
    "detected_constructs",
    "zero_count_constructs",
    "detected_spans",
    "unmapped_or_qcfail",
    "rejected_chimeric_or_unpaired",
    "rejected_orientation",
    "rejected_strand",
    "rejected_mapq",
    "rejected_aligned_length",
    "rejected_fragment_length",
    "rejected_edit_distance",
    "rejected_umi",
)


def _strip_barcode_stamp(qname: str) -> str:
    match = BARCODE_STAMP_RE.search(qname)
    if match is None:
        return qname
    return qname[: match.start()] + qname[match.end() :]


def _hamming(a: str, b: str) -> int:
    dist = 0
    for ca, cb in zip(a, b):
        if ca != cb:
            dist += 1
    return dist


def dedup_umi_counts(
    umi_counts: Counter[str], method: str = "directional", edit_distance: int = 1
) -> int:
    """Collapse a target's UMI frequency map into an estimated molecule count.

    Implements UMI-tools' `unique` and `directional` (`count_u >= 2 * count_v - 1`)
    network clustering rules directly on the target's UMI multiset.
    """
    if not umi_counts:
        return 0
    if method == "unique" or edit_distance <= 0 or len(umi_counts) <= 1:
        return len(umi_counts)
    if method != "directional":
        raise ValueError(f"Unsupported UMI deduplication method: {method}")

    by_len: dict[int, list[str]] = defaultdict(list)
    for umi in umi_counts:
        by_len[len(umi)].append(umi)

    molecules = 0
    for length, umis in by_len.items():
        if len(umis) <= 1 or length == 0:
            molecules += len(umis)
            continue

        ordered = sorted(umis, key=lambda u: (-umi_counts[u], u))
        adj: dict[str, list[str]] = defaultdict(list)

        if edit_distance == 1:
            present = {u: umi_counts[u] for u in ordered}
            for u in ordered:
                cu = present[u]
                for idx in range(length):
                    orig = u[idx]
                    prefix = u[:idx]
                    suffix = u[idx + 1 :]
                    for base in UMI_ALPHABET:
                        if base == orig:
                            continue
                        v = prefix + base + suffix
                        cv = present.get(v)
                        if cv is not None and cu >= 2 * cv - 1:
                            adj[u].append(v)
        else:
            for i, u in enumerate(ordered):
                cu = umi_counts[u]
                for j in range(i + 1, len(ordered)):
                    v = ordered[j]
                    cv = umi_counts[v]
                    if cu < 2 * cv - 1:
                        continue
                    if _hamming(u, v) <= edit_distance:
                        adj[u].append(v)
                        if cv >= 2 * cu - 1:
                            adj[v].append(u)

        visited: set[str] = set()
        for root in ordered:
            if root in visited:
                continue
            molecules += 1
            visited.add(root)
            queue = deque([root])
            while queue:
                curr = queue.popleft()
                for nxt in adj.get(curr, ()):
                    if nxt not in visited:
                        visited.add(nxt)
                        queue.append(nxt)

    return molecules


def _record_nm(record: pysam.AlignedSegment) -> int:
    if not record.has_tag("NM"):
        raise SystemExit(
            f"BAM record '{record.query_name}' is missing the NM edit-distance tag "
            "required by modules.oligo_counts.max_edit_distance."
        )
    return int(record.get_tag("NM"))


def _is_valid_inward_pair(
    r1: pysam.AlignedSegment, r2: pysam.AlignedSegment
) -> bool:
    if r1.is_reverse == r2.is_reverse:
        return False
    plus_mate = r2 if r1.is_reverse else r1
    minus_mate = r1 if r1.is_reverse else r2
    if (
        plus_mate.reference_end is None
        or minus_mate.reference_end is None
    ):
        return False
    if plus_mate.reference_start <= minus_mate.reference_start:
        return True
    # Allow up to 2 bp 5'-end soft-clip/trim jitter when short amplicon mates completely overlap
    overlap = min(plus_mate.reference_end, minus_mate.reference_end) - max(
        plus_mate.reference_start, minus_mate.reference_start
    )
    min_span = min(
        plus_mate.reference_end - plus_mate.reference_start,
        minus_mate.reference_end - minus_mate.reference_start,
    )
    return (
        min_span > 0
        and overlap >= max(1, min_span - 2)
        and (plus_mate.reference_start - minus_mate.reference_start) <= 2
    )


def run_sample(args: argparse.Namespace) -> None:
    umi_pattern = None
    if args.umi_enabled:
        umi_pattern = re.compile(args.umi_regex)
        if "umi" not in umi_pattern.groupindex:
            raise SystemExit("--umi-regex must contain a named group '(?P<umi>...)'")

    Path(args.out_counts).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_summary).parent.mkdir(parents=True, exist_ok=True)

    stats: dict[str, int] = {
        "unmapped_or_qcfail": 0,
        "rejected_chimeric_or_unpaired": 0,
        "rejected_orientation": 0,
        "rejected_strand": 0,
        "rejected_mapq": 0,
        "rejected_aligned_length": 0,
        "rejected_fragment_length": 0,
        "rejected_edit_distance": 0,
        "rejected_umi": 0,
        "counted_fragments_pre_dedup": 0,
        "final_molecules_or_fragments": 0,
    }

    def extract_umi(qname: str) -> str | None:
        assert umi_pattern is not None
        clean = _strip_barcode_stamp(qname)
        match = umi_pattern.search(clean)
        if match is None:
            raise SystemExit(
                f"Read name '{qname}' does not match oligo_counts UMI regex: {args.umi_regex}"
            )
        umi = match.group("umi").upper()
        if args.umi_drop_n and "N" in umi:
            return None
        return umi

    with pysam.AlignmentFile(args.bam, "rb") as bam, gzip.open(
        args.out_counts, "wt", encoding="utf-8", newline=""
    ) as out_gz:
        references = list(bam.references)
        ref_lengths = list(bam.lengths)

        contig_raw: list[int] = [0] * len(references)
        contig_final: list[int] = [0] * len(references)

        writer = csv.writer(out_gz, delimiter="\t", lineterminator="\n")
        writer.writerow(
            ["record_type", "contig", "start", "end", "strand", "raw_count", "final_count"]
        )

        current_tid: int | None = None
        pending_mates: dict[str, pysam.AlignedSegment] = {}
        contig_umi_counts: Counter[str] = Counter()
        contig_frag_count = 0
        span_frag_counts: Counter[tuple[int, int, str]] = Counter()
        span_umi_counts: dict[tuple[int, int, str], Counter[str]] = defaultdict(Counter)
        detected_spans = 0

        def flush_current_contig() -> None:
            nonlocal contig_frag_count, detected_spans
            if current_tid is None:
                return
            if pending_mates:
                stats["rejected_chimeric_or_unpaired"] += len(pending_mates)
                pending_mates.clear()

            contig_name = references[current_tid]
            if args.mode == "contig":
                raw_c = contig_frag_count
                final_c = (
                    dedup_umi_counts(
                        contig_umi_counts, args.umi_method, args.umi_edit_distance
                    )
                    if args.umi_enabled
                    else raw_c
                )
                contig_raw[current_tid] = raw_c
                contig_final[current_tid] = final_c
                stats["final_molecules_or_fragments"] += final_c
            else:
                c_raw_sum = 0
                c_final_sum = 0
                for (start, end, strand) in sorted(span_frag_counts):
                    s_raw = span_frag_counts[(start, end, strand)]
                    s_final = (
                        dedup_umi_counts(
                            span_umi_counts[(start, end, strand)],
                            args.umi_method,
                            args.umi_edit_distance,
                        )
                        if args.umi_enabled
                        else s_raw
                    )
                    c_raw_sum += s_raw
                    c_final_sum += s_final
                    if s_final > 0:
                        detected_spans += 1
                    writer.writerow(
                        ["span", contig_name, start, end, strand, s_raw, s_final]
                    )
                contig_raw[current_tid] = c_raw_sum
                contig_final[current_tid] = c_final_sum
                stats["final_molecules_or_fragments"] += c_final_sum

            contig_umi_counts.clear()
            contig_frag_count = 0
            span_frag_counts.clear()
            span_umi_counts.clear()

        def accept_fragment(
            qname: str,
            frag_start: int,
            frag_end: int,
            frag_strand: str,
            mapq: int,
            aligned_len: int,
            nm_total: int | None,
        ) -> None:
            nonlocal contig_frag_count
            if args.strand_mode == "forward" and frag_strand != "+":
                stats["rejected_strand"] += 1
                return
            if args.strand_mode == "reverse" and frag_strand != "-":
                stats["rejected_strand"] += 1
                return
            if mapq < args.min_mapq:
                stats["rejected_mapq"] += 1
                return
            if aligned_len < args.min_aligned_length:
                stats["rejected_aligned_length"] += 1
                return
            frag_len = frag_end - frag_start
            if (
                args.min_fragment_length is not None
                and frag_len < args.min_fragment_length
            ) or (
                args.max_fragment_length is not None
                and frag_len > args.max_fragment_length
            ):
                stats["rejected_fragment_length"] += 1
                return
            if args.max_edit_distance is not None:
                assert nm_total is not None
                if nm_total > args.max_edit_distance:
                    stats["rejected_edit_distance"] += 1
                    return

            umi_val: str | None = None
            if args.umi_enabled:
                umi_val = extract_umi(qname)
                if umi_val is None:
                    stats["rejected_umi"] += 1
                    return

            stats["counted_fragments_pre_dedup"] += 1
            if args.mode == "contig":
                contig_frag_count += 1
                if umi_val is not None:
                    contig_umi_counts[umi_val] += 1
            else:
                key = (frag_start, frag_end, frag_strand)
                span_frag_counts[key] += 1
                if umi_val is not None:
                    span_umi_counts[key][umi_val] += 1

        for record in bam.fetch(until_eof=True):
            if record.is_secondary or record.is_supplementary:
                continue

            if args.layout == "single":
                if record.is_qcfail or record.is_unmapped or record.reference_id < 0:
                    stats["unmapped_or_qcfail"] += 1
                    continue
                if record.reference_id != current_tid:
                    flush_current_contig()
                    current_tid = record.reference_id
                if record.reference_end is None:
                    stats["unmapped_or_qcfail"] += 1
                    continue
                nm = (
                    _record_nm(record)
                    if args.max_edit_distance is not None
                    else None
                )
                accept_fragment(
                    qname=record.query_name or "",
                    frag_start=record.reference_start,
                    frag_end=record.reference_end,
                    frag_strand="-" if record.is_reverse else "+",
                    mapq=record.mapping_quality,
                    aligned_len=record.query_alignment_length,
                    nm_total=nm,
                )
            else:
                if not record.is_paired:
                    stats["rejected_chimeric_or_unpaired"] += 1
                    continue
                if record.is_unmapped:
                    if record.mate_is_unmapped and not record.is_read2:
                        stats["unmapped_or_qcfail"] += 1
                    continue
                if record.mate_is_unmapped:
                    stats["unmapped_or_qcfail"] += 1
                    continue
                if record.reference_id < 0 or record.reference_id != record.next_reference_id:
                    if not record.is_read2:
                        stats["rejected_chimeric_or_unpaired"] += 1
                    continue

                if record.reference_id != current_tid:
                    flush_current_contig()
                    current_tid = record.reference_id

                qname = record.query_name or ""
                mate = pending_mates.pop(qname, None)
                if mate is None:
                    pending_mates[qname] = record
                    continue

                if record.is_qcfail or mate.is_qcfail:
                    stats["unmapped_or_qcfail"] += 1
                    continue

                r1, r2 = (
                    (record, mate)
                    if (record.is_read1 and not mate.is_read1)
                    else (mate, record)
                )
                if not _is_valid_inward_pair(r1, r2):
                    stats["rejected_orientation"] += 1
                    continue
                assert r1.reference_end is not None and r2.reference_end is not None

                frag_start = min(r1.reference_start, r2.reference_start)
                frag_end = max(r1.reference_end, r2.reference_end)
                frag_strand = "-" if r1.is_reverse else "+"
                mapq = min(r1.mapping_quality, r2.mapping_quality)
                aligned_len = min(
                    r1.query_alignment_length, r2.query_alignment_length
                )
                nm = (
                    _record_nm(r1) + _record_nm(r2)
                    if args.max_edit_distance is not None
                    else None
                )
                accept_fragment(
                    qname=qname,
                    frag_start=frag_start,
                    frag_end=frag_end,
                    frag_strand=frag_strand,
                    mapq=mapq,
                    aligned_len=aligned_len,
                    nm_total=nm,
                )

        flush_current_contig()

        for tid, contig_name in enumerate(references):
            writer.writerow(
                [
                    "contig",
                    contig_name,
                    0,
                    ref_lengths[tid],
                    ".",
                    contig_raw[tid],
                    contig_final[tid],
                ]
            )

    detected_constructs = sum(1 for c in contig_final if c > 0)
    zero_constructs = len(references) - detected_constructs
    total_fragments = (
        stats["counted_fragments_pre_dedup"]
        + stats["unmapped_or_qcfail"]
        + stats["rejected_chimeric_or_unpaired"]
        + stats["rejected_orientation"]
        + stats["rejected_strand"]
        + stats["rejected_mapq"]
        + stats["rejected_aligned_length"]
        + stats["rejected_fragment_length"]
        + stats["rejected_edit_distance"]
        + stats["rejected_umi"]
    )

    summary_row = {
        "sample": args.sample,
        "layout": args.layout,
        "mode": args.mode,
        "strand_mode": args.strand_mode,
        "umi_enabled": str(bool(args.umi_enabled)).lower(),
        "total_fragments": total_fragments,
        "counted_fragments_pre_dedup": stats["counted_fragments_pre_dedup"],
        "final_molecules_or_fragments": stats["final_molecules_or_fragments"],
        "detected_constructs": detected_constructs,
        "zero_count_constructs": zero_constructs,
        "detected_spans": detected_spans,
        "unmapped_or_qcfail": stats["unmapped_or_qcfail"],
        "rejected_chimeric_or_unpaired": stats["rejected_chimeric_or_unpaired"],
        "rejected_orientation": stats["rejected_orientation"],
        "rejected_strand": stats["rejected_strand"],
        "rejected_mapq": stats["rejected_mapq"],
        "rejected_aligned_length": stats["rejected_aligned_length"],
        "rejected_fragment_length": stats["rejected_fragment_length"],
        "rejected_edit_distance": stats["rejected_edit_distance"],
        "rejected_umi": stats["rejected_umi"],
    }

    with Path(args.out_summary).open("w", encoding="utf-8", newline="") as sf:
        sw = csv.DictWriter(sf, fieldnames=list(SUMMARY_FIELDS), delimiter="\t", lineterminator="\n")
        sw.writeheader()
        sw.writerow(summary_row)


def _read_fasta_contigs(fasta_path: str | None) -> list[tuple[str, int]]:
    if not fasta_path:
        return []
    path = Path(fasta_path)
    if not path.exists():
        return []
    opener = gzip.open if path.suffix == ".gz" else open
    contigs: list[tuple[str, int]] = []
    curr_name: str | None = None
    curr_len = 0
    with opener(path, "rt", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if curr_name is not None:
                    contigs.append((curr_name, curr_len))
                curr_name = line[1:].split()[0]
                curr_len = 0
            else:
                curr_len += len(line)
    if curr_name is not None:
        contigs.append((curr_name, curr_len))
    return contigs


def run_merge(args: argparse.Namespace) -> None:
    if len(args.samples) != len(args.sample_counts) or len(args.samples) != len(
        args.sample_summaries
    ):
        raise SystemExit(
            "--samples, --sample-counts, and --sample-summaries must have identical lengths"
        )

    samples: list[str] = list(args.samples)
    contig_order: list[str] = []
    contig_lengths: dict[str, int] = {}

    for name, length in _read_fasta_contigs(args.fasta):
        if name not in contig_lengths:
            contig_order.append(name)
            contig_lengths[name] = length

    per_sample_final: dict[str, dict[str, int]] = {s: {} for s in samples}
    per_sample_raw: dict[str, dict[str, int]] = {s: {} for s in samples}
    span_final: dict[tuple[str, int, int, str], dict[str, int]] = defaultdict(dict)

    for sample, count_path in zip(samples, args.sample_counts):
        with gzip.open(count_path, "rt", encoding="utf-8", newline="") as gz:
            reader = csv.DictReader(gz, delimiter="\t")
            for row in reader:
                rtype = row["record_type"]
                contig = row["contig"]
                raw_c = int(row["raw_count"])
                final_c = int(row["final_count"])
                if rtype == "contig":
                    if contig not in contig_lengths:
                        contig_order.append(contig)
                        contig_lengths[contig] = int(row["end"])
                    per_sample_raw[sample][contig] = raw_c
                    per_sample_final[sample][contig] = final_c
                elif rtype == "span" and final_c > 0:
                    key = (contig, int(row["start"]), int(row["end"]), row["strand"])
                    span_final[key][sample] = final_c

    Path(args.out_construct_counts).parent.mkdir(parents=True, exist_ok=True)
    with Path(args.out_construct_counts).open("w", encoding="utf-8", newline="") as cf:
        cw = csv.writer(cf, delimiter="\t", lineterminator="\n")
        cw.writerow(["construct_id", "length", *samples])
        for contig in contig_order:
            cw.writerow(
                [
                    contig,
                    contig_lengths[contig],
                    *(per_sample_final[s].get(contig, 0) for s in samples),
                ]
            )

    if args.out_read_counts:
        Path(args.out_read_counts).parent.mkdir(parents=True, exist_ok=True)
        with Path(args.out_read_counts).open("w", encoding="utf-8", newline="") as rf:
            rw = csv.writer(rf, delimiter="\t", lineterminator="\n")
            rw.writerow(["construct_id", "length", *samples])
            for contig in contig_order:
                rw.writerow(
                    [
                        contig,
                        contig_lengths[contig],
                        *(per_sample_raw[s].get(contig, 0) for s in samples),
                    ]
                )

    if args.out_span_counts:
        Path(args.out_span_counts).parent.mkdir(parents=True, exist_ok=True)
        contig_rank = {c: idx for idx, c in enumerate(contig_order)}
        sorted_spans = sorted(
            span_final,
            key=lambda k: (contig_rank.get(k[0], len(contig_order)), k[0], k[1], k[2], k[3]),
        )
        with gzip.open(
            args.out_span_counts, "wt", encoding="utf-8", newline=""
        ) as sf:
            sw = csv.writer(sf, delimiter="\t", lineterminator="\n")
            sw.writerow(
                [
                    "span_id",
                    "contig",
                    "start",
                    "end",
                    "strand",
                    "orientation",
                    "length",
                    *samples,
                ]
            )
            for contig, start, end, strand in sorted_spans:
                orient = "revcomp" if strand == "-" else "sense"
                span_id = f"{contig}:{start}-{end}:{orient}"
                counts_map = span_final[(contig, start, end, strand)]
                sw.writerow(
                    [
                        span_id,
                        contig,
                        start,
                        end,
                        strand,
                        orient,
                        end - start,
                        *(counts_map.get(s, 0) for s in samples),
                    ]
                )

    Path(args.out_summary).parent.mkdir(parents=True, exist_ok=True)
    with Path(args.out_summary).open("w", encoding="utf-8", newline="") as qf:
        qw = csv.DictWriter(
            qf, fieldnames=list(SUMMARY_FIELDS), delimiter="\t", lineterminator="\n"
        )
        qw.writeheader()
        for summary_path in args.sample_summaries:
            with Path(summary_path).open("r", encoding="utf-8", newline="") as sp:
                sr = csv.DictReader(sp, delimiter="\t")
                for row in sr:
                    qw.writerow(row)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    sp = sub.add_parser("sample", help="Count one sample BAM into per-target counts.")
    sp.add_argument("--bam", required=True)
    sp.add_argument("--sample", required=True)
    sp.add_argument("--layout", choices=["single", "paired"], required=True)
    sp.add_argument("--mode", choices=["contig", "fragment_span"], default="contig")
    sp.add_argument(
        "--strand-mode",
        choices=["unstranded", "forward", "reverse"],
        default="unstranded",
    )
    sp.add_argument("--min-mapq", type=int, default=10)
    sp.add_argument("--max-edit-distance", type=int, default=None)
    sp.add_argument("--min-aligned-length", type=int, default=20)
    sp.add_argument("--min-fragment-length", type=int, default=None)
    sp.add_argument("--max-fragment-length", type=int, default=None)
    sp.add_argument("--umi-enabled", action="store_true")
    sp.add_argument(
        "--umi-method", choices=["directional", "unique"], default="directional"
    )
    sp.add_argument("--umi-edit-distance", type=int, default=1)
    sp.add_argument("--umi-regex", default=r"_(?P<umi>[ACGTN]+)$")
    sp.add_argument("--umi-drop-n", action="store_true")
    sp.add_argument("--out-counts", required=True)
    sp.add_argument("--out-summary", required=True)
    sp.set_defaults(func=run_sample)

    mp = sub.add_parser("merge", help="Merge per-sample oligo count tables.")
    mp.add_argument("--fasta", default="")
    mp.add_argument("--samples", nargs="+", required=True)
    mp.add_argument("--sample-counts", nargs="+", required=True)
    mp.add_argument("--sample-summaries", nargs="+", required=True)
    mp.add_argument("--out-construct-counts", required=True)
    mp.add_argument("--out-read-counts", default="")
    mp.add_argument("--out-span-counts", default="")
    mp.add_argument("--out-summary", required=True)
    mp.set_defaults(func=run_merge)
    return parser


def main(argv: Iterable[str] | None = None) -> None:
    parser = build_parser()
    args = parser.parse_args(list(argv) if argv is not None else None)
    args.func(args)


if __name__ == "__main__":
    main()
