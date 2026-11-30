#!/usr/bin/env python3
"""Generate deterministic aligned BAM fixtures on chr21 for NR-seq aligned_bam tests."""

from __future__ import annotations

from pathlib import Path
import subprocess

import pysam


ROOT = Path(__file__).resolve().parents[2]
FASTA = ROOT / ".test" / "data" / "genome" / "genome.fasta"
OUT_DIR = ROOT / ".test" / "generated" / "nrseq"


def load_chr21_slice(start_0: int, end_0: int) -> tuple[str, int]:
    seq_chunks: list[str] = []
    with FASTA.open("r", encoding="ascii") as fh:
        for line in fh:
            if line.startswith(">"):
                continue
            seq_chunks.append(line.strip().upper())
    full = "".join(seq_chunks)
    return full[start_0:end_0], len(full)


def build_md_and_seq(ref_window: str, mut_offsets_to_alt: dict[int, str]) -> tuple[str, str]:
    seq = list(ref_window)
    md_parts: list[str] = []
    run_len = 0
    for idx, ref_b in enumerate(ref_window):
        alt = mut_offsets_to_alt.get(idx)
        if alt and alt != ref_b:
            md_parts.append(str(run_len))
            md_parts.append(ref_b)
            seq[idx] = alt
            run_len = 0
        else:
            run_len += 1
    md_parts.append(str(run_len))
    return "".join(seq), "".join(md_parts)


def make_pair(
    qname: str,
    start_0: int,
    ref_window: str,
    mut_offsets: dict[int, str],
) -> list[pysam.AlignedSegment]:
    # MSTRG.9150.1 is on '-' strand; in a reverse-stranded PE library:
    # R1 is forward (flag 99), R2 is reverse (flag 147) so RNA '-' T->C corresponds to + ref A->G.
    seq_str, md_str = build_md_and_seq(ref_window, mut_offsets)
    quals = pysam.qualitystring_to_array("I" * len(seq_str))
    recs = []
    for flag in (99, 147):
        seg = pysam.AlignedSegment()
        seg.query_name = qname
        seg.query_sequence = seq_str
        seg.flag = flag
        seg.reference_id = 0
        seg.reference_start = start_0
        seg.next_reference_id = 0
        seg.next_reference_start = start_0
        seg.template_length = len(seq_str) if flag == 99 else -len(seq_str)
        seg.mapping_quality = 60
        seg.cigarstring = f"{len(seq_str)}M"
        seg.query_qualities = quals
        seg.set_tag("MD", md_str, value_type="Z")
        recs.append(seg)
    return recs


def write_sample_bam(path: Path, chrom_len: int, records: list[pysam.AlignedSegment]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    unsorted = path.with_suffix(".unsorted.bam")
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr21", "LN": chrom_len}]}
    with pysam.AlignmentFile(unsorted, "wb", header=header) as out_sf:
        for rec in records:
            out_sf.write(rec)
    subprocess.run(["samtools", "sort", "-o", str(path), str(unsorted)], check=True)
    subprocess.run(["samtools", "index", str(path)], check=True)
    unsorted.unlink()


def main() -> None:
    # Exon 1 of MSTRG.9150.1 (- strand): 1-based 5116319..5117231
    start_0 = 5116400
    ref_win, chrom_len = load_chr21_slice(start_0, start_0 + 60)
    a_positions = [idx for idx, base in enumerate(ref_win) if base == "A" and 5 <= idx <= 54]
    snp_idx = a_positions[0]
    tc1_idx = a_positions[1]
    tc2_idx = a_positions[2]

    for sample, labeled in (("WT_1", True), ("WT_2", True), ("WT_ctl", False)):
        recs: list[pysam.AlignedSegment] = []
        for i in range(8):
            muts = {snp_idx: "G"} if i < 6 else {}
            if labeled and i < 4:
                muts[tc1_idx] = "G"
                if i < 2:
                    muts[tc2_idx] = "G"
            recs.extend(make_pair(f"{sample}_frag_{i}", start_0, ref_win, muts))
        write_sample_bam(OUT_DIR / f"{sample}.bam", chrom_len, recs)


if __name__ == "__main__":
    main()
