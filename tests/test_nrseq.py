from __future__ import annotations

from array import array
import csv
import gzip
import json
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from copy import deepcopy
from pathlib import Path

import pyBigWig
import pysam
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "lib"))
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

from mutprof import anomaly_calling_selection, render_anomaly_calling_args  # noqa: E402
from nrseq import (  # noqa: E402
    ezbakr_table_targets,
    minqual_from_phred,
    mutation_track_targets,
    render_nrseq_fc_args,
    resolve_nrseq_tec_mode,
    sample_3utr_bedgraph_flags,
)
from params import render_star_alignment  # noqa: E402
from refs import generated_index_dir, hisat3n_base_change  # noqa: E402
from samples import load_samples, required_columns_for_assay  # noqa: E402
from validation import validate_resolved_config  # noqa: E402


def make_nrseq_sample(
    sample_id: str,
    library_type: str = "treated",
    strandedness: str = "reverse",
    fastq_2: str = "R2.fastq.gz",
    bam: str = "",
    layout: str = "",
) -> dict[str, str]:
    return {
        "sample_id": sample_id,
        "unit_id": "L001",
        "fastq_1": "" if bam else "R1.fastq.gz",
        "fastq_2": "" if bam else fastq_2,
        "bam": bam,
        "layout": layout,
        "condition": "WT",
        "replicate": "1",
        "strandedness": strandedness,
        "library_type": library_type,
        "pool_id": "",
        "inline_barcodes": "",
        "sra_id": "",
        "sra_layout": "",
    }


def make_nrseq_config() -> dict:
    return {
        "schema_version": 2,
        "project": {"name": "test", "run_name": "nrseq_test"},
        "assay": "nrseq",
        "samples": "samples.tsv",
        "results_dir": "results/nrseq_test",
        "preprocessing": {"input_stage": "raw"},
        "reference": {
            "name": "hg38_test",
            "genome_build": "hg38",
            "fasta": "genome.fa",
            "gtf": "genes.gtf",
            "indexes": {"star": "", "hisat3n": ""},
        },
        "tools": {
            "fastqc": {"tool": "fastqc", "params": {}},
            "fastp": {"tool": "fastp", "params": {}},
            "cutadapt": {"tool": "cutadapt", "params": {}, "extra": {"demultiplex": "", "trim": ""}},
            "star": {
                "tool": "star",
                "params": {
                    "align": {
                        "outSAMattributes": "NH HI AS NM MD",
                        "quantMode": "GeneCounts TranscriptomeSAM",
                    }
                },
                "extra": {"index": "", "align": ""},
            },
            "hisat3n": {
                "tool": "hisat3n",
                "params": {
                    "index": {"repeat_index": False},
                    "align": {"no_softclip": True, "directional_mapping": True},
                },
                "extra": {"index": "", "align": ""},
            },
            "samtools": {"tool": "samtools", "params": {}, "extra": {"sort": "", "filter": ""}},
            "bedtools": {"tool": "bedtools", "params": {}},
            "featurecounts": {"tool": "featurecounts", "params": {}},
            "rsem": {
                "tool": "rsem",
                "params": {"prepare_reference": {}, "quant": {"no_bam_output": False}},
                "extra": {"prepare_reference": "", "quant": ""},
            },
            "multiqc": {"tool": "multiqc", "params": {}},
        },
        "modules": {
            "fastq_qc": {"enabled": True},
            "inline_barcode_demultiplexing": {"enabled": False},
            "umi_extraction": {"enabled": False},
            "trimming": {
                "enabled": True,
                "tool": "fastp",
                "adapters": {"mode": "auto"},
            },
            "alignment": {
                "enabled": True,
                "tool": "star",
                "transcriptome_bam": False,
                "params": {"align": {"outFilterMismatchNoverReadLmax": 0.08}},
            },
            "mark_duplicates": {"enabled": False},
            "bam_filter": {
                "enabled": True,
                "min_mapq": 10,
                "excluded_flags": 2820,
                "keep_duplicates": True,
            },
            "umi_deduplication": {"enabled": False},
            "bam_qc": {"enabled": True},
            "rsem_quantification": {
                "enabled": False,
                "gene_results": True,
                "isoform_results": True,
            },
            "anomaly_calling": {
                "enabled": True,
                "mode": "controls_only",
                "min_base_quality": 30,
                "min_depth": 5,
                "min_alt": 3,
                "min_freq": 0.25,
                "target_min_freq": 0.90,
                "err_rate": 0.002,
                "p_cutoff": 1e-4,
                "no_control": {
                    "min_depth": 20,
                    "min_freq": 0.35,
                    "err_rate": 0.10,
                    "max_samples": 2,
                    "sample_strategy": "depth",
                    "random_seed": 42,
                    "samples": [],
                },
            },
            "feature_assignment": {
                "enabled": True,
                "features": {
                    "genes": True,
                    "exons": True,
                    "tec": False,
                    "exonic_bins": False,
                    "junctions": False,
                    "three_prime_utr": False,
                    "transcripts": False,
                },
                "tec": {"mode": "auto", "end_overhang": 2},
                "junctions": {"filter_by_sj_out": True},
                "three_prime_utr": {"mode": "annotated", "coverage_cutoff": 10},
            },
            "read_mutation_counts": {
                "enabled": True,
                "mut_types": ["TC"],
                "min_base_quality": 30,
                "min_end_distance": 2,
                "indel_flank": 3,
                "overlap_resolution": "quality_first",
            },
            "ezbakr_tables": {
                "enabled": True,
                "formats": {"arrow": True, "cB": True, "cUP": False},
                "max_duckdb_memory": "4GB",
            },
            "site_mutation_counts": {
                "enabled": False,
                "min_coverage": 5,
                "max_coverage": 10000,
            },
            "mutation_tracks": {
                "enabled": True,
                "format": "bigwig",
                "emit_igv_session": True,
                "normalize": True,
                "use_exons_only": True,
            },
            "multiqc": {"enabled": True},
        },
    }


def _make_seg(
    qname: str,
    seq: str,
    start_0: int,
    md: str,
    flag: int = 0,
    cigar: str | None = None,
    quals: list[int] | None = None,
    tags: list[tuple] | None = None,
) -> pysam.AlignedSegment:
    seg = pysam.AlignedSegment()
    seg.query_name = qname
    seg.query_sequence = seq
    seg.flag = flag
    seg.reference_id = 0
    seg.reference_start = start_0
    seg.mapping_quality = 255
    seg.cigarstring = cigar or f"{len(seq)}M"
    seg.query_qualities = pysam.qualitystring_to_array(
        "".join(chr(q + 33) for q in (quals or [37] * len(seq)))
    )
    seg.set_tag("MD", md, value_type="Z")
    for tag_name, tag_val, tag_type in tags or []:
        if tag_type is None:
            seg.set_tag(tag_name, tag_val)
        else:
            seg.set_tag(tag_name, tag_val, value_type=tag_type)
    return seg


def _write_bam(
    bam_path: Path,
    chrom: str,
    chrom_len: int,
    records: list[pysam.AlignedSegment],
    sort_by_qname: bool = True,
) -> None:
    unsorted = bam_path.with_suffix(".unsorted.bam")
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": chrom, "LN": chrom_len}]}
    with pysam.AlignmentFile(unsorted, "wb", header=header) as out_sf:
        for rec in records:
            out_sf.write(rec)
    if sort_by_qname:
        subprocess.run(
            ["samtools", "sort", "-n", "-o", str(bam_path), str(unsorted)],
            check=True,
        )
    else:
        subprocess.run(
            ["samtools", "sort", "-o", str(bam_path), str(unsorted)],
            check=True,
        )
        subprocess.run(["samtools", "index", str(bam_path)], check=True)
    unsorted.unlink()


def test_ngsflow_init_explain_and_validate_all_nrseq_recipes(tmp_path: Path) -> None:
    shutil.copytree(ROOT / "config", tmp_path / "config")
    (tmp_path / "workflow").mkdir()
    shutil.copytree(ROOT / "workflow" / "lib", tmp_path / "workflow" / "lib")

    # Populate dummy reference files so reference validation passes without missing-key errors
    ref_yaml = tmp_path / "config" / "references" / "hg38.yaml"
    recipes = (
        "timelapse_star",
        "isoform_star_rsem",
        "conversion_hisat3n",
        "quantseq_3putr",
        "from_bam",
    )

    for idx, recipe in enumerate(recipes):
        run_name = f"smoke_{recipe}"
        subprocess.run(
            [
                sys.executable,
                str(tmp_path / "config" / "bin" / "ngsflow.py"),
                "init-run",
                "--assay",
                "nrseq",
                "--recipe",
                recipe,
                "--genome",
                "hg38",
                "--run-name",
                run_name,
            ],
            cwd=tmp_path,
            check=True,
        )
        if idx == 0:
            txt = ref_yaml.read_text(encoding="utf-8")
            txt = txt.replace("fasta:", "fasta: dummy.fa", 1)
            txt = txt.replace("gtf:", "gtf: dummy.gtf", 1)
            ref_yaml.write_text(txt, encoding="utf-8")

        for topic in ([], ["mutations"], ["features"], ["ezbakr"], ["preprocessing"]):
            subprocess.run(
                [
                    sys.executable,
                    str(tmp_path / "config" / "bin" / "ngsflow.py"),
                    "explain",
                    *topic,
                ],
                cwd=tmp_path,
                check=True,
            )
        subprocess.run(
            [
                sys.executable,
                str(tmp_path / "config" / "bin" / "ngsflow.py"),
                "validate",
            ],
            cwd=tmp_path,
            check=True,
        )


def test_nrseq_validation_and_helper_semantics(tmp_path: Path) -> None:
    cfg = make_nrseq_config()
    samples = [
        make_nrseq_sample("WT_1", "treated"),
        make_nrseq_sample("WT_ctl", "negative_control"),
    ]
    errors, _ = validate_resolved_config(cfg, samples)
    assert errors == []

    # Phred Q=30 -> minQual=62 so (qual+33) > 62 <=> qual >= 30
    assert minqual_from_phred(30) == 62

    # Target expansion
    ez_targets = ezbakr_table_targets(cfg, samples, "results/nrseq_test")
    assert "results/nrseq_test/ezbakr/cB.csv.gz" in ez_targets
    assert (
        "results/nrseq_test/ezbakr/arrow_dataset/sample=WT_1/part-0.parquet"
        in ez_targets
    )
    track_targets = mutation_track_targets(cfg, samples, "results/nrseq_test")
    # 2 samples * 1 mut_type * 6 bins * 2 strands + 1 igv_session.xml = 25
    assert len(track_targets) == 25
    assert (
        "results/nrseq_test/tracks/mutation_stratified/bigwig/igv_session.xml"
        in track_targets
    )
    assert (
        "results/nrseq_test/tracks/mutation_stratified/bigwig/WT_1.TC.0.pos.bw"
        in track_targets
    )

    # STAR auto-appends jI jM when junctions feature is enabled
    j_cfg = deepcopy(cfg)
    j_cfg["modules"]["feature_assignment"]["features"]["junctions"] = True
    rendered_star = render_star_alignment(j_cfg, False)
    assert "jI" in rendered_star and "jM" in rendered_star

    # HISAT-3N base_change auto-derivation & conversion-safe index slug
    h3n_cfg = deepcopy(cfg)
    h3n_cfg["modules"]["alignment"] = {"enabled": True, "tool": "hisat3n"}
    h3n_cfg["modules"]["read_mutation_counts"]["mut_types"] = ["GA"]
    assert hisat3n_base_change(h3n_cfg) == "G,A"
    assert generated_index_dir(h3n_cfg, "results/r", "hisat3n").endswith("/hg38_test_GA")
    assert resolve_nrseq_tec_mode(h3n_cfg) == "genome"

    # Error: tec.mode=transcriptome on HISAT-3N
    bad_tec = deepcopy(h3n_cfg)
    bad_tec["modules"]["feature_assignment"]["features"]["tec"] = True
    bad_tec["modules"]["feature_assignment"]["tec"]["mode"] = "transcriptome"
    errs_tec, _ = validate_resolved_config(bad_tec, samples)
    assert any("tec.mode: transcriptome requires STAR" in e for e in errs_tec)

    # Error: RSEM no_bam_output=true when RSEM supplies TEC BAM
    bad_rsem = deepcopy(cfg)
    bad_rsem["modules"]["rsem_quantification"]["enabled"] = True
    bad_rsem["modules"]["feature_assignment"]["features"]["tec"] = True
    bad_rsem["tools"]["rsem"]["params"]["quant"]["no_bam_output"] = True
    errs_rsem, _ = validate_resolved_config(bad_rsem, samples)
    assert any("no_bam_output must be false" in e for e in errs_rsem)

    # Error: defunct eej/eij feature keys rejected
    bad_feat = deepcopy(cfg)
    bad_feat["modules"]["feature_assignment"]["features"]["eej"] = True
    errs_feat, _ = validate_resolved_config(bad_feat, samples)
    assert any("eej" in e for e in errs_feat)

    # Error: 3'-UTR rejects unstranded samples; QuantSeq SE forward vs PE reverse flags
    utr_cfg = deepcopy(cfg)
    utr_cfg["modules"]["feature_assignment"]["features"]["three_prime_utr"] = True
    unstr_samples = [make_nrseq_sample("U1", "treated", strandedness="unstranded")]
    errs_utr, _ = validate_resolved_config(utr_cfg, unstr_samples)
    assert any("three_prime_utr requires forward or reverse" in e for e in errs_utr)

    se_fwd = [make_nrseq_sample("Q1", "treated", strandedness="forward", fastq_2="")]
    assert "-s 1" in render_nrseq_fc_args(utr_cfg, se_fwd, "Q1", "three_prime_utr")
    assert "--read2pos 3" in render_nrseq_fc_args(utr_cfg, se_fwd, "Q1", "three_prime_utr")
    assert sample_3utr_bedgraph_flags(utr_cfg, se_fwd, "Q1", "plus") == "-strand + -3"
    assert "-s 2" in render_nrseq_fc_args(utr_cfg, samples, "WT_1", "three_prime_utr")
    assert "--read2pos 5" in render_nrseq_fc_args(utr_cfg, samples, "WT_1", "three_prime_utr")
    assert sample_3utr_bedgraph_flags(utr_cfg, samples, "WT_1", "plus") == "-strand - -5"

    # Controls-only with zero controls is valid (emits empty snps.txt without FASTA needed)
    treated_only = [make_nrseq_sample("WT_1", "treated")]
    no_ctl_cfg = deepcopy(cfg)
    no_ctl_cfg["reference"]["fasta"] = ""
    no_ctl_cfg["modules"]["alignment"] = {"enabled": False}
    no_ctl_cfg["preprocessing"]["input_stage"] = "aligned_bam"
    bam_samples = [
        make_nrseq_sample("WT_1", "treated", bam="a.bam", layout="paired"),
    ]
    req_bam_cols = required_columns_for_assay("nrseq", "aligned_bam")
    assert "bam" in req_bam_cols and "layout" in req_bam_cols
    assert "fastq_1" not in req_bam_cols
    errs_bam, _ = validate_resolved_config(no_ctl_cfg, bam_samples)
    assert errs_bam == []

    # Auto mode with zero controls applies no_control overrides and subsampling args
    auto_nc = deepcopy(cfg)
    auto_nc["modules"]["anomaly_calling"]["mode"] = "auto"
    sel, uses_t = anomaly_calling_selection(auto_nc, treated_only)
    assert sel == ["WT_1"]
    assert uses_t is True
    rendered_nc = render_anomaly_calling_args(auto_nc, treated_only)
    assert "--min-depth 20" in rendered_nc
    assert "--min-freq 0.35" in rendered_nc
    assert "--err-rate 0.1" in rendered_nc
    assert "--max-samples 2" in rendered_nc
    assert "--sample-strategy depth" in rendered_nc

    # Explicit no_control.samples narrows candidate treated samples (e.g. multi-cell-line runs)
    multi_treated = [
        make_nrseq_sample("CL1_1", "treated"),
        make_nrseq_sample("CL1_2", "treated"),
        make_nrseq_sample("CL2_1", "treated"),
        make_nrseq_sample("CL2_2", "treated"),
    ]
    explicit_nc = deepcopy(auto_nc)
    explicit_nc["modules"]["anomaly_calling"]["no_control"]["samples"] = [
        "CL1_1",
        "CL2_2",
    ]
    sel_exp, uses_t_exp = anomaly_calling_selection(explicit_nc, multi_treated)
    assert sel_exp == ["CL1_1", "CL2_2"]
    assert uses_t_exp is True

    # Sample loading in aligned_bam mode
    bam_tsv = tmp_path / "from_bam.tsv"
    bam_tsv.write_text(
        "sample_id\tunit_id\tbam\tlayout\tcondition\treplicate\tstrandedness\tlibrary_type\n"
        "B1\tL1\tbams/B1.bam\tpaired\tWT\t1\treverse\ttreated\n",
        encoding="utf-8",
    )
    loaded_bam = load_samples(bam_tsv, "nrseq", tmp_path, "aligned_bam")
    assert loaded_bam[0]["bam"] == "bams/B1.bam"
    assert loaded_bam[0]["layout"] == "paired"


def test_nrseq_scripts_end_to_end(tmp_path: Path) -> None:
    # 1) Test call_snps.py .bai depth subsampling (--max-samples 1 --sample-strategy depth)
    ref_seq = "T" * 120 + "A" * 120
    fasta = tmp_path / "ref.fa"
    fasta.write_text(f">chrTest\n{ref_seq}\n", encoding="ascii")
    subprocess.run(["samtools", "faidx", str(fasta)], check=True)

    # shallow.bam has 2 reads (no SNP); deep.bam has 8 reads with homozygous A->G SNP at 1-based 151 (0-based 150)
    shallow_recs = [_make_seg(f"sh_{i}", "A" * 30, 140, "30") for i in range(2)]
    deep_recs = []
    for i in range(8):
        s = list("A" * 30)
        s[10] = "G"
        deep_recs.append(_make_seg(f"dp_{i}", "".join(s), 140, "10A19"))
    shallow_bam = tmp_path / "shallow.bam"
    deep_bam = tmp_path / "deep.bam"
    _write_bam(shallow_bam, "chrTest", len(ref_seq), shallow_recs, sort_by_qname=False)
    _write_bam(deep_bam, "chrTest", len(ref_seq), deep_recs, sort_by_qname=False)

    snps_out = tmp_path / "snps.txt"
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "workflow" / "scripts" / "call_snps.py"),
            "-f",
            str(fasta),
            "-o",
            str(snps_out),
            "--max-samples",
            "1",
            "--sample-strategy",
            "depth",
            "-b",
            str(shallow_bam),
            str(deep_bam),
        ],
        check=True,
    )
    assert snps_out.read_text(encoding="utf-8").strip().splitlines() == [
        "A:G:chrTest:151"
    ]

    # 2) Test mut_call.py (quality_first vs prefer_mutant + minDist denominator consistency)
    # Forward-stranded PE pair (--strandedness F): R1 forward (99), R2 reverse (147) covering 0..9 on 'TTTTTTTTTT'
    # At pos 4: R1 has low-Q (Q31) 'C' (mutant), R2 has high-Q (Q39) 'T' (ref).
    # At pos 0 & pos 9: end_dist == 0 (< minDist=2 -> excluded from BOTH TC and nT!).
    # At pos 5: concordant high-Q 'C' (mutant) on both mates.
    r1_seq = list("TTTTTTTTTT")
    r1_seq[0] = "C"  # masked by minDist=2
    r1_seq[4] = "C"  # discordant: Q31 mutant vs R2 Q39 ref
    r1_seq[5] = "C"  # concordant mutant
    r1_quals = [38] * 10
    r1_quals[4] = 31

    r2_seq = list("TTTTTTTTTT")
    r2_seq[5] = "C"
    r2_quals = [39] * 10

    pair_recs = [
        _make_seg("frag1", "".join(r1_seq), 0, "0T3T0T4", flag=99, quals=r1_quals),
        _make_seg("frag1", "".join(r2_seq), 0, "5T4", flag=147, quals=r2_quals),
        # Spliced fragment for junction/TEC/track testing: 10M20N10M starting at 20 -> [20,30) and [50,60), intron 31..50
        _make_seg(
            "frag2",
            "C" + ("T" * 19),
            20,
            "0T19",
            flag=0,
            cigar="10M20N10M",
            tags=[("jM", array("b", [21]), None), ("jI", array("i", [31, 50]), None)],
        ),
    ]
    qname_bam = tmp_path / "s1.qname.bam"
    _write_bam(qname_bam, "chrTest", len(ref_seq), pair_recs, sort_by_qname=True)

    counts_qf = tmp_path / "s1_counts.csv.gz"
    cu_qf = tmp_path / "s1_cU.csv.gz"
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "workflow" / "scripts" / "mut_call.py"),
            "-b",
            str(qname_bam),
            "-o",
            str(counts_qf),
            "--cUOutput",
            str(cu_qf),
            "--mutType",
            "TC",
            "--minQual",
            "62",
            "--minDist",
            "2",
            "--overlapMode",
            "quality_first",
            "--strandedness",
            "F",
            "--reads",
            "PE",
            "--mutPos",
        ],
        check=True,
    )
    with gzip.open(counts_qf, "rt", encoding="utf-8") as fh:
        rows_qf = {r["qname"]: r for r in csv.DictReader(fh)}
    # frag1: 10 bases minus 2 bases on each end (minDist=2 excludes 0,1 and 8,9) -> nT == 6!
    # Under quality_first, pos 4 picks R2 Q39 'T', so only pos 5 is TC -> TC == 1!
    assert int(rows_qf["frag1"]["nT"]) == 6
    assert int(rows_qf["frag1"]["TC"]) == 1

    counts_pm = tmp_path / "s1_pm_counts.csv.gz"
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "workflow" / "scripts" / "mut_call.py"),
            "-b",
            str(qname_bam),
            "-o",
            str(counts_pm),
            "--mutType",
            "TC",
            "--minQual",
            "62",
            "--minDist",
            "2",
            "--overlapMode",
            "prefer_mutant",
            "--strandedness",
            "F",
            "--reads",
            "PE",
        ],
        check=True,
    )
    with gzip.open(counts_pm, "rt", encoding="utf-8") as fh:
        rows_pm = {r["qname"]: r for r in csv.DictReader(fh)}
    assert int(rows_pm["frag1"]["nT"]) == 6
    assert int(rows_pm["frag1"]["TC"]) == 2

    # 3) Test merge_cu_tables.py (merge_cu + concat_csv)
    mutpos_gz = tmp_path / "mutpos.csv.gz"
    mutpos_flt = tmp_path / "mutpos_filtered.csv.gz"
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "workflow" / "scripts" / "merge_cu_tables.py"),
            "--mode",
            "merge_cu",
            "--samples",
            "S.weird_name",
            "--inputs",
            str(cu_qf),
            "--out-mutpos",
            str(mutpos_gz),
            "--out-filtered",
            str(mutpos_flt),
            "--min-coverage",
            "1",
            "--max-coverage",
            "100",
        ],
        check=True,
    )
    with gzip.open(mutpos_gz, "rt", encoding="utf-8") as fh:
        mp_rows = list(csv.DictReader(fh))
    assert any(r["sample"] == "S.weird_name" and r["gloc"] == "6" for r in mp_rows)

    # 4) Test build_mutation_tracks.py (.bw + igv_session.xml) & nrseq_qc.py
    scale_tsv = tmp_path / "scale.tsv"
    scale_tsv.write_text("S1\t2.0\n", encoding="utf-8")
    tracks_dir = tmp_path / "tracks"
    bw_dir = tracks_dir / "bigwig"
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "workflow" / "scripts" / "build_mutation_tracks.py"),
            "--bam",
            str(qname_bam),
            "--counts",
            str(counts_qf),
            "--sample",
            "S1",
            "--mut-types",
            "TC",
            "--strand",
            "F",
            "--format",
            "bigwig",
            "--out-dir",
            str(tracks_dir),
            "--scale",
            str(scale_tsv),
            "--normalize",
            "True",
        ],
        check=True,
    )
    assert not list(tracks_dir.glob("*.bw"))
    with pyBigWig.open(str(bw_dir / "S1.TC.1.pos.bw")) as bw:
        # frag1 covers 0..10 with TC=1 and 2 mates in BAM (+2 * scale 2.0 = 4.0)
        assert bw.values("chrTest", 4, 5)[0] == pytest.approx(4.0)
    with pyBigWig.open(str(bw_dir / "S1.TC.0.pos.bw")) as bw:
        # Spliced frag2 (20..30, intron 30..50, 50..60) has 0 coverage across intron 35..45
        assert bw.values("chrTest", 22, 23)[0] == pytest.approx(2.0)
        val_intron = bw.values("chrTest", 35, 36)[0]
        assert val_intron == 0.0 or val_intron != val_intron  # 0 or NaN outside intervals

    xml_out = bw_dir / "igv_session.xml"
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "workflow" / "scripts" / "build_mutation_tracks.py"),
            "--write-igv-session",
            str(xml_out),
            "--samples",
            "S1",
            "S2",
            "--mut-types",
            "TC",
            "--genome-id",
            "/oak/stanford/refs/hg38/hg38.fa",
            "--igv-genome",
        ],
        check=True,
    )
    tree = ET.parse(xml_out)
    assert tree.getroot().attrib.get("genome") == "hg38"
    merged_tracks = tree.findall(".//Track[@clazz='org.broad.igv.track.MergedTracks']")
    assert [el.attrib["name"] for el in merged_tracks] == [
        "S1 TC (+)",
        "S1 TC (-)",
        "S2 TC (+)",
        "S2 TC (-)",
    ]
    assert all(el.attrib.get("alpha") == "1.0" for el in merged_tracks)
    assert all(len(el.findall("DataRange")) == 1 for el in merged_tracks)

    mqc_gen = tmp_path / "gen_mqc.yaml"
    mqc_spec = tmp_path / "spec_mqc.yaml"
    mqc_hist = tmp_path / "hist_mqc.yaml"
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "workflow" / "scripts" / "nrseq_qc.py"),
            "--samples",
            "S1",
            "--counts",
            str(counts_qf),
            "--mut-types",
            "TC",
            "--snps",
            str(snps_out),
            "--out-general",
            str(mqc_gen),
            "--out-spectrum",
            str(mqc_spec),
            "--out-hist",
            str(mqc_hist),
        ],
        check=True,
    )
    gen_doc = json.loads(mqc_gen.read_text(encoding="utf-8"))
    assert gen_doc["namespace"] == "NR-seq"
    assert gen_doc["pconfig"] == gen_doc["headers"]
    assert all(isinstance(v, dict) for v in gen_doc["pconfig"].values())
    assert gen_doc["data"]["S1"]["masked_snps"] == 1
    assert gen_doc["data"]["S1"]["nrseq_fragments"] == 2

    # 5) Test flatten_annotation.py, extract_splice_sites.py, genome_tec_assignment.py, junction_assignment.py
    gtf = tmp_path / "annot.gtf"
    gtf.write_text(
        'chrTest\ttest\tgene\t21\t60\t.\t+\t.\tgene_id "G1";\n'
        'chrTest\ttest\ttranscript\t21\t60\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chrTest\ttest\texon\t21\t30\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chrTest\ttest\texon\t51\t60\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n',
        encoding="utf-8",
    )
    flat_gtf = tmp_path / "flat.gtf"
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "workflow" / "scripts" / "flatten_annotation.py"),
            "-g",
            str(gtf),
            "-o",
            str(flat_gtf),
        ],
        check=True,
    )
    assert 'exonic_part_number "001"' in flat_gtf.read_text(encoding="utf-8")

    ss_proc = subprocess.run(
        [
            sys.executable,
            str(ROOT / "workflow" / "scripts" / "extract_splice_sites.py"),
            str(gtf),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert ss_proc.stdout.strip() == "chrTest\t29\t50\t+"

    tec_csv = tmp_path / "tec.csv"
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "workflow" / "scripts" / "genome_tec_assignment.py"),
            "-b",
            str(qname_bam),
            "-g",
            str(gtf),
            "-o",
            str(tec_csv),
            "-s",
            "forward",
        ],
        check=True,
    )
    tec_rows = {r["qname"]: r["bamfile_transcripts"] for r in csv.DictReader(tec_csv.open())}
    assert tec_rows["frag2"] == "T1"

    junc_gz = tmp_path / "junc.csv.gz"
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "workflow" / "scripts" / "junction_assignment.py"),
            "-b",
            str(qname_bam),
            "-o",
            str(junc_gz),
        ],
        check=True,
    )
    with gzip.open(junc_gz, "rt", encoding="utf-8") as fh:
        j_rows = {r["qname"]: (r["junction_start"], r["junction_end"]) for r in csv.DictReader(fh)}
    assert j_rows["frag2"] == ("31", "50")


def test_parallel_tec_and_streaming_multi_mut_tracks(tmp_path: Path) -> None:
    import build_mutation_tracks as bt_mod
    import genome_tec_assignment as gtec_mod
    import transcript_assignment as tx_mod

    # 1) Verify 256-entry SAM flag LUT parity across all strandedness modes
    for strand in ("reverse", "forward", "unstranded"):
        lut = tx_mod.build_flag_lut(strand)
        for flag in range(256):
            seg = pysam.AlignedSegment()
            seg.flag = flag
            if flag & 0x4:
                assert lut[flag] == 0
            else:
                expected = (
                    1 if tx_mod.is_sense_transcriptome_alignment(seg, strand) else -1
                )
                assert lut[flag] == expected

    # 2) Parallel vs single-thread parity on RSEM (ZW-filtered) & STAR transcriptome BAMs
    tx_refs = [f"ENST{i:08d}" for i in range(1, 17)]
    header = {
        "HD": {"VN": "1.6", "SO": "unsorted"},
        "SQ": [{"SN": name, "LN": 2000} for name in tx_refs],
    }
    rsem_bam = tmp_path / "rsem_tx.bam"
    star_bam = tmp_path / "star_tx.bam"
    seq = "A" * 80
    quals = pysam.qualitystring_to_array("I" * 80)

    with pysam.AlignmentFile(rsem_bam, "wb", header=header) as r_out, pysam.AlignmentFile(
        star_bam, "wb", header=header
    ) as s_out:
        for idx in range(600):
            qname = f"frag_{idx:05d}"
            tids = [idx % 12, (idx % 12) + 1, (idx % 12) + 2]
            zws = [0.7, 0.0, 0.3]
            f1, f2 = (99, 147) if (idx % 10 == 9) else (83, 163)
            for tid, zw in zip(tids, zws):
                for flg, pos in ((f1, 40), (f2, 120)):
                    seg = pysam.AlignedSegment(r_out.header)
                    seg.query_name = qname
                    seg.query_sequence = seq
                    seg.flag = flg
                    seg.reference_id = tid
                    seg.reference_start = pos
                    seg.mapping_quality = 255
                    seg.cigar = ((0, 80),)
                    seg.next_reference_id = tid
                    seg.next_reference_start = 120 if pos == 40 else 40
                    seg.template_length = 160 if pos == 40 else -160
                    seg.query_qualities = quals
                    s_out.write(seg)
                    seg.set_tag("ZW", float(zw), value_type="f")
                    r_out.write(seg)

    for label, b_path, expect_iso_count in (
        ("rsem", rsem_bam, 2),
        ("star", star_bam, 3),
    ):
        out_t1 = tmp_path / f"{label}_t1.csv"
        out_t4 = tmp_path / f"{label}_t4.csv"
        tx_mod.run_transcript_assignment(
            str(b_path), str(out_t1), strandedness="reverse", threads=1
        )
        tx_mod.run_transcript_assignment(
            str(b_path),
            str(out_t4),
            strandedness="reverse",
            threads=4,
            min_parallel_bytes=1,
        )
        txt1 = out_t1.read_text(encoding="utf-8")
        assert txt1 == out_t4.read_text(encoding="utf-8")
        rows = list(csv.DictReader(txt1.splitlines()))
        assert len(rows) == 540
        assert len(rows[0]["bamfile_transcripts"].split("+")) == expect_iso_count

    # 3) Multi-worker genome_tec_assignment parity
    gtf_p = tmp_path / "mini.gtf"
    gtf_p.write_text(
        'chr1\tsrc\tgene\t101\t900\t.\t+\t.\tgene_id "G1";\n'
        'chr1\tsrc\texon\t101\t300\t.\t+\t.\tgene_id "G1"; transcript_id "TX_A";\n'
        'chr1\tsrc\texon\t501\t900\t.\t+\t.\tgene_id "G1"; transcript_id "TX_A";\n'
        'chr1\tsrc\texon\t101\t900\t.\t+\t.\tgene_id "G1"; transcript_id "TX_B";\n',
        encoding="utf-8",
    )
    g_bam = tmp_path / "genome.qname.bam"
    g_hdr = {"HD": {"VN": "1.6", "SO": "queryname"}, "SQ": [{"SN": "chr1", "LN": 5000}]}
    with pysam.AlignmentFile(g_bam, "wb", header=g_hdr) as gout:
        for idx in range(400):
            seg = pysam.AlignedSegment(gout.header)
            seg.query_name = f"gf_{idx:04d}"
            seg.query_sequence = seq
            seg.flag = 16
            seg.reference_id = 0
            seg.mapping_quality = 255
            seg.query_qualities = quals
            if idx % 2 == 0:
                seg.reference_start = 150
                seg.cigar = ((0, 80),)
            else:
                seg.reference_start = 260
                seg.cigar = ((0, 40), (3, 200), (0, 40))
            gout.write(seg)

    g_t1 = tmp_path / "g_t1.csv"
    g_t4 = tmp_path / "g_t4.csv"
    gtec_mod.run_genome_tec_assignment(
        str(g_bam), str(gtf_p), str(g_t1), strandedness="reverse", threads=1
    )
    gtec_mod.run_genome_tec_assignment(
        str(g_bam),
        str(gtf_p),
        str(g_t4),
        strandedness="reverse",
        threads=4,
        min_parallel_bytes=1,
    )
    assert g_t1.read_text(encoding="utf-8") == g_t4.read_text(encoding="utf-8")

    # 4) Streaming multi-mutation (TC,GA) BigWig builder with skipped qnames
    counts_multi = tmp_path / "multi_counts.csv.gz"
    with gzip.open(counts_multi, "wt", encoding="utf-8") as gz:
        gz.write("qname,TC,GA,nT\n")
        for idx in range(400):
            if idx % 5 == 0:
                continue  # skipped read in lockstep
            gz.write(f"gf_{idx:04d},{idx % 4},{idx % 3},30\n")
    out_trk = tmp_path / "multi_tracks"
    bt_mod.main(
        [
            "--bam",
            str(g_bam),
            "--counts",
            str(counts_multi),
            "--sample",
            "S1",
            "--mut-types",
            "TC,GA",
            "--strand",
            "R",
            "--format",
            "bigwig",
            "--out-dir",
            str(out_trk),
            "--normalize",
            "False",
        ]
    )
    with pyBigWig.open(str(out_trk / "bigwig" / "S1.TC.0.pos.bw")) as bw_tc, pyBigWig.open(
        str(out_trk / "bigwig" / "S1.GA.0.pos.bw")
    ) as bw_ga:
        # Total >=0 coverage must match identically between TC and GA tracks (200 even reads * 4/5 non-skipped = 160)
        assert bw_tc.values("chr1", 160, 170) == bw_ga.values("chr1", 160, 170)
        assert bw_tc.values("chr1", 160, 161)[0] == pytest.approx(160.0)
