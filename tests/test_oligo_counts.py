from __future__ import annotations

from collections import Counter
from copy import deepcopy
import csv
import gzip
import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pysam
import yaml

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "workflow" / "lib") not in sys.path:
    sys.path.insert(0, str(ROOT / "workflow" / "lib"))
if str(ROOT / "workflow" / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import count_oligos  # noqa: E402
from oligo import oligo_counts_targets, render_oligo_sample_args  # noqa: E402
from validation import validate_resolved_config as lib_validate  # noqa: E402


def _load_ngsflow():
    spec = importlib.util.spec_from_file_location(
        "ngsflow", ROOT / "config" / "bin" / "ngsflow.py"
    )
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _make_sample(
    sample_id: str = "S1",
    paired: bool = True,
    sra_id: str = "",
    sra_layout: str = "",
) -> dict[str, str]:
    return {
        "sample_id": sample_id,
        "unit_id": "L001",
        "fastq_1": "" if sra_id else "R1.fastq.gz",
        "fastq_2": "" if (sra_id or not paired) else "R2.fastq.gz",
        "sra_id": sra_id,
        "sra_layout": sra_layout,
        "pool_id": "",
        "inline_barcodes": "",
        "input_sample_id": "",
        "library_type": "",
        "target": "",
    }


def _make_oligo_config(tmp_path: Path) -> dict:
    fa = tmp_path / "oligos.fa"
    fa.write_text(
        ">oligo_WT\n" + ("ACGT" * 40) + "\n>oligo_MUT\n" + ("TGCA" * 40) + "\n>oligo_ZERO\n" + ("AAAA" * 40) + "\n",
        encoding="utf-8",
    )
    (tmp_path / "R1.fastq.gz").write_bytes(b"")
    (tmp_path / "R2.fastq.gz").write_bytes(b"")
    return {
        "schema_version": 2,
        "project": {"name": "mpra_test", "run_name": "mpra_run"},
        "assay": "generic",
        "samples": "samples.tsv",
        "results_dir": "results/mpra_run",
        "preprocessing": {"input_stage": "raw"},
        "_ngsflow": {"project_root": tmp_path.as_posix()},
        "reference": {
            "name": "custom_oligos",
            "fasta": fa.as_posix(),
            "gtf": "",
            "indexes": {"bowtie2": "", "hisat3n": ""},
        },
        "tools": {
            "fastqc": {"tool": "fastqc", "params": {}},
            "fastp": {"tool": "fastp", "params": {}},
            "cutadapt": {"tool": "cutadapt", "params": {}},
            "bowtie2": {"tool": "bowtie2", "params": {}},
            "hisat3n": {"tool": "hisat3n", "params": {}},
            "samtools": {"tool": "samtools", "params": {}},
            "umi_tools": {"tool": "umi_tools", "params": {}},
            "sra_tools": {"tool": "sra_tools", "params": {}},
            "multiqc": {"tool": "multiqc", "params": {}},
        },
        "modules": {
            "fastq_qc": {"enabled": True},
            "umi_extraction": {
                "enabled": True,
                "method": "regex",
                "read1": {
                    "pattern": r"^(?P<umi_1>[ACGTN]{15})(?P<discard_1>[ACGTN]{35})",
                    "location": "5prime",
                    "role": "biological",
                },
                "read2": {"pattern": "", "location": "5prime", "role": "biological"},
            },
            "trimming": {
                "enabled": True,
                "tool": "fastp",
                "adapters": {"mode": "auto"},
            },
            "alignment": {"enabled": True, "tool": "bowtie2"},
            "mark_duplicates": {"enabled": False},
            "bam_filter": {"enabled": False},
            "umi_deduplication": {"enabled": False},
            "bam_qc": {"enabled": True},
            "oligo_counts": {
                "enabled": True,
                "mode": "contig",
                "strand_mode": "reverse",
                "min_mapq": 10,
                "max_edit_distance": 0,
                "min_aligned_length": 20,
                "min_fragment_length": None,
                "max_fragment_length": None,
                "umi": {
                    "enabled": True,
                    "method": "directional",
                    "edit_distance": 1,
                    "qname_regex": r"_(?P<umi>[ACGTN]+)$",
                    "drop_n": True,
                },
            },
            "coverage": {"enabled": False, "strand_mode": "none"},
            "multiqc": {"enabled": True},
        },
    }


def test_init_run_custom_reference_and_oligo_amplicon_in_snakedeploy_workspace(
    tmp_path: Path,
):
    ws = tmp_path / "snakedeploy_mpra"
    shutil.copytree(ROOT / "config", ws / "config")
    assert not (ws / "workflow").exists()

    clean_env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    py_exe = "/home/isaac/miniforge3/envs/snakeverse-dev/bin/python"
    if not Path(py_exe).exists():
        py_exe = sys.executable

    def run_nf(*nf_args: str, check: bool = True) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [py_exe, "config/bin/ngsflow.py", *nf_args],
            cwd=str(ws),
            env=clean_env,
            capture_output=True,
            text=True,
            check=check,
        )

    out = run_nf(
        "init-run",
        "--assay",
        "generic",
        "--recipe",
        "oligo_amplicon",
        "--genome",
        "maputr_c1sp1_oligos",
        "--run-name",
        "fu2024_c1sp1",
    )
    assert "config/references/maputr_c1sp1_oligos.yaml" in out.stdout
    ref_file = ws / "config/references/maputr_c1sp1_oligos.yaml"
    assert ref_file.exists()
    ref_doc = yaml.safe_load(ref_file.read_text(encoding="utf-8"))
    assert ref_doc["reference"]["name"] == "maputr_c1sp1_oligos"
    assert (ws / "config/tools/umi_tools.yaml").exists()
    assert (ws / "config/tools/hisat3n.yaml").exists()

    explain_out = run_nf("explain", "oligos")
    assert "oligo_counts" in explain_out.stdout

    fa = ws / "oligos.fa"
    fa.write_text(">oligo_1\n" + ("ACGT" * 30) + "\n", encoding="utf-8")
    ref_doc["reference"]["fasta"] = str(fa)
    ref_file.write_text(yaml.safe_dump(ref_doc, sort_keys=False), encoding="utf-8")
    (ws / "config/samples/fu2024_c1sp1.tsv").write_text(
        "sample_id\tunit_id\tfastq_1\tfastq_2\tsra_id\tsra_layout\n"
        "DNA_rep1\tL001\t\t\tSRR24572001\tpaired\n"
        "RNA_rep1\tL001\t\t\tSRR24572002\tpaired\n",
        encoding="utf-8",
    )
    val = run_nf("validate")
    assert "Valid SnakeVerse configuration: config/runs/fu2024_c1sp1.yaml" in val.stdout


def test_oligo_counts_and_generic_validation_parity(tmp_path: Path):
    nf = _load_ngsflow()
    samples = [_make_sample("DNA_1"), _make_sample("RNA_1")]
    base = _make_oligo_config(tmp_path)

    def assert_parity(cfg: dict, smp: list[dict[str, str]]):
        nf_res = nf.validate_resolved_config(deepcopy(cfg), deepcopy(smp))
        lib_res = lib_validate(deepcopy(cfg), deepcopy(smp))
        assert nf_res == lib_res
        return lib_res

    errs, warns = assert_parity(base, samples)
    assert errs == []
    assert warns == []

    # Target selection includes read_counts when UMI enabled and span_counts in fragment_span mode
    assert oligo_counts_targets(base, "results/r") == [
        "results/r/counts/oligo_counts/construct_counts.tsv",
        "results/r/qc/oligo_counts/oligo_counts_summary.tsv",
        "results/r/counts/oligo_counts/construct_read_counts.tsv",
    ]
    rendered = render_oligo_sample_args(base, "paired")
    assert "--max-edit-distance 0" in rendered
    assert "--umi-enabled" in rendered

    # Mutual exclusion with umi_deduplication
    bad_dedup = deepcopy(base)
    bad_dedup["modules"]["umi_deduplication"] = {"enabled": True}
    errs, _ = assert_parity(bad_dedup, samples)
    assert any("mutually exclusive" in e for e in errs)

    # fragment_span rejects single-end processed samples
    bad_span = deepcopy(base)
    bad_span["modules"]["oligo_counts"]["mode"] = "fragment_span"
    se_samples = [_make_sample("SE_1", paired=False)]
    errs, _ = assert_parity(bad_span, se_samples)
    assert any("fragment_span requires paired-end" in e for e in errs)

    # HISAT-3N under generic warns if base_change is blank, passes cleanly with base_change="C,T",
    # and errors on invalid base_change
    h3n = deepcopy(base)
    h3n["modules"]["alignment"] = {"enabled": True, "tool": "hisat3n", "base_change": ""}
    errs, warns = assert_parity(h3n, samples)
    assert errs == []
    assert any("HISAT-3N alignment has no explicit modules.alignment.base_change" in w for w in warns)

    h3n_ct = deepcopy(h3n)
    h3n_ct["modules"]["alignment"]["base_change"] = "C,T"
    errs, warns = assert_parity(h3n_ct, samples)
    assert errs == []
    assert warns == []

    h3n_bad = deepcopy(h3n)
    h3n_bad["modules"]["alignment"]["base_change"] = "C,X"
    errs, _ = assert_parity(h3n_bad, samples)
    assert any("Invalid HISAT-3N base_change" in e for e in errs)

    # SRA without sra_layout in generic emits a warning
    sra_samples = [_make_sample("SRA_1", sra_id="SRR123456", sra_layout="")]
    no_umi = deepcopy(base)
    no_umi["modules"]["umi_extraction"]["enabled"] = False
    no_umi["modules"]["oligo_counts"]["umi"]["enabled"] = False
    errs, warns = assert_parity(no_umi, sra_samples)
    assert errs == []
    assert any("has no sra_layout; defaulting to single-end" in w for w in warns)


def test_dedup_umi_counts_directional_and_unique():
    # Directional: root AAAAA (10) absorbs 1-mismatch AAAAC (5) because 10 >= 2*5 - 1 = 9,
    # and AAAAC (5) chains to AAAAG (2) because 5 >= 2*2 - 1 = 3 -> 1 molecule;
    # TTTTT (4) is distant -> 2 molecules total.
    counts = Counter({"AAAAA": 10, "AAAAC": 5, "AAAAG": 2, "TTTTT": 4})
    assert count_oligos.dedup_umi_counts(counts, method="directional", edit_distance=1) == 2
    assert count_oligos.dedup_umi_counts(counts, method="unique", edit_distance=1) == 4

    # When cv is too large (10 < 2*6 - 1 = 11), AAAAC is NOT merged into AAAAA -> 2 molecules
    two_real = Counter({"AAAAA": 10, "AAAAC": 6})
    assert count_oligos.dedup_umi_counts(two_real, method="directional", edit_distance=1) == 2


def _write_test_bam(bam_path: Path, header: dict, segments: list[pysam.AlignedSegment]) -> None:
    unsorted = bam_path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(unsorted, "wb", header=header) as out:
        for seg in segments:
            out.write(seg)
    pysam.sort("-o", str(bam_path), str(unsorted))
    pysam.index(str(bam_path))
    unsorted.unlink(missing_ok=True)


def _paired_segs(
    header: pysam.AlignmentHeader,
    qname: str,
    tid1: int,
    pos1: int,
    len1: int,
    rev1: bool,
    nm1: int,
    tid2: int,
    pos2: int,
    len2: int,
    rev2: bool,
    nm2: int,
    mapq1: int = 40,
    mapq2: int = 40,
) -> list[pysam.AlignedSegment]:
    r1 = pysam.AlignedSegment(header)
    r1.query_name = qname
    r1.query_sequence = "A" * len1
    r1.flag = 0x1 | 0x2 | 0x40 | (0x10 if rev1 else 0) | (0x20 if rev2 else 0)
    r1.reference_id = tid1
    r1.reference_start = pos1
    r1.mapping_quality = mapq1
    r1.cigar = [(0, len1)]
    r1.next_reference_id = tid2
    r1.next_reference_start = pos2
    r1.query_qualities = pysam.qualitystring_to_array("I" * len1)
    r1.set_tag("NM", nm1, value_type="i")

    r2 = pysam.AlignedSegment(header)
    r2.query_name = qname
    r2.query_sequence = "A" * len2
    r2.flag = 0x1 | 0x2 | 0x80 | (0x10 if rev2 else 0) | (0x20 if rev1 else 0)
    r2.reference_id = tid2
    r2.reference_start = pos2
    r2.mapping_quality = mapq2
    r2.cigar = [(0, len2)]
    r2.next_reference_id = tid1
    r2.next_reference_start = pos1
    r2.query_qualities = pysam.qualitystring_to_array("I" * len2)
    r2.set_tag("NM", nm2, value_type="i")
    return [r1, r2]


def test_count_oligos_contig_umi_jitter_snv_and_chimera_filtering(tmp_path: Path):
    """Verify paired-end target-level `(contig, UMI)` deduplication collapses 5'-trim jitter,
    rejects cross-contig chimeras, enforces `max_edit_distance=0`, and preserves zero-count FASTA oligos.
    """
    fa = tmp_path / "library.fa"
    fa.write_text(
        ">oligo_WT\n" + ("A" * 160) + "\n>oligo_MUT\n" + ("C" * 160) + "\n>oligo_DROPOUT\n" + ("G" * 160) + "\n",
        encoding="utf-8",
    )
    header_dict = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": "oligo_WT", "LN": 160},
            {"SN": "oligo_MUT", "LN": 160},
            {"SN": "oligo_DROPOUT", "LN": 160},
        ],
    }
    header = pysam.AlignmentHeader.from_dict(header_dict)

    # MapUTR-like reverse-stranded pairs: R1 is reverse (-), R2 is forward (+)
    segs: list[pysam.AlignedSegment] = []
    # 3 PCR duplicates of UMI AAAAAAAAAAAAAAA (plus 1-bp error AAAAAAAAAAAAAAC) WITH 1-2 bp 5'/3' coordinate jitter!
    # Coordinate-based umi_tools dedup would falsely split these into 3 molecules; target-level oligo_counts collapses to 1!
    segs += _paired_segs(header, "frag1_AAAAAAAAAAAAAAA", 0, 50, 100, True, 0, 0, 0, 140, False, 0)
    segs += _paired_segs(header, "frag2_AAAAAAAAAAAAAAA", 0, 52, 97, True, 0, 0, 2, 138, False, 0)
    segs += _paired_segs(header, "frag3_AAAAAAAAAAAAAAC", 0, 51, 99, True, 0, 0, 1, 139, False, 0)
    # Second distinct UMI on oligo_WT
    segs += _paired_segs(header, "frag4_CCCCCCCCCCCCCCC", 0, 50, 100, True, 0, 0, 0, 140, False, 0)
    # Read with 1 mismatch (NM=1) on oligo_WT -> rejected when max_edit_distance=0!
    segs += _paired_segs(header, "frag_mismatch_GGGGGGGGGGGGGGG", 0, 50, 100, True, 1, 0, 0, 140, False, 0)
    # Cross-contig PCR chimera (R1 on oligo_WT, R2 on oligo_MUT) -> rejected!
    segs += _paired_segs(header, "frag_chimera_TTTTTTTTTTTTTTT", 0, 50, 100, True, 0, 1, 0, 140, False, 0)
    # Wrong-strand pair (R1 forward +, R2 reverse -) under strand_mode=reverse -> rejected!
    segs += _paired_segs(header, "frag_wrongstrand_ACACACACACACACA", 0, 0, 100, False, 0, 0, 50, 100, True, 0)
    # Valid exact match on oligo_MUT
    segs += _paired_segs(header, "frag_mut1_GGGGGGGGGGGGGGG", 1, 50, 100, True, 0, 1, 0, 140, False, 0)
    # Ambiguous N-containing UMI -> dropped when --umi-drop-n
    segs += _paired_segs(header, "frag_mutN_GGGGGGGGGGGGGGN", 1, 50, 100, True, 0, 1, 0, 140, False, 0)

    bam_s1 = tmp_path / "S1.bam"
    _write_test_bam(bam_s1, header_dict, segs)

    c_s1 = tmp_path / "S1.counts.tsv.gz"
    sum_s1 = tmp_path / "S1.summary.tsv"
    count_oligos.main(
        [
            "sample",
            "--bam",
            str(bam_s1),
            "--sample",
            "S1",
            "--layout",
            "paired",
            "--mode",
            "contig",
            "--strand-mode",
            "reverse",
            "--min-mapq",
            "10",
            "--max-edit-distance",
            "0",
            "--min-aligned-length",
            "20",
            "--umi-enabled",
            "--umi-method",
            "directional",
            "--umi-edit-distance",
            "1",
            "--umi-drop-n",
            "--out-counts",
            str(c_s1),
            "--out-summary",
            str(sum_s1),
        ]
    )

    merged_constructs = tmp_path / "construct_counts.tsv"
    merged_reads = tmp_path / "construct_read_counts.tsv"
    merged_summary = tmp_path / "oligo_counts_summary.tsv"
    count_oligos.main(
        [
            "merge",
            "--fasta",
            str(fa),
            "--samples",
            "S1",
            "--sample-counts",
            str(c_s1),
            "--sample-summaries",
            str(sum_s1),
            "--out-construct-counts",
            str(merged_constructs),
            "--out-read-counts",
            str(merged_reads),
            "--out-summary",
            str(merged_summary),
        ]
    )

    with merged_constructs.open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    by_id = {r["construct_id"]: int(r["S1"]) for r in rows}
    assert by_id == {"oligo_WT": 2, "oligo_MUT": 1, "oligo_DROPOUT": 0}

    with merged_reads.open("r", encoding="utf-8") as fh:
        raw_rows = {r["construct_id"]: int(r["S1"]) for r in csv.DictReader(fh, delimiter="\t")}
    assert raw_rows == {"oligo_WT": 4, "oligo_MUT": 1, "oligo_DROPOUT": 0}

    with merged_summary.open("r", encoding="utf-8") as fh:
        srow = next(csv.DictReader(fh, delimiter="\t"))
    assert int(srow["counted_fragments_pre_dedup"]) == 5
    assert int(srow["final_molecules_or_fragments"]) == 3
    assert int(srow["rejected_edit_distance"]) == 1
    assert int(srow["rejected_chimeric_or_unpaired"]) == 1
    assert int(srow["rejected_strand"]) == 1
    assert int(srow["rejected_umi"]) == 1


def test_count_oligos_fragment_span_resa_mode(tmp_path: Path):
    """Verify `mode=fragment_span` separates `sense` (+) vs `revcomp` (-) sonicated RESA fragments
    and enforces `[min_fragment_length, max_fragment_length]`.
    """
    fa = tmp_path / "resa_utrs.fa"
    fa.write_text(">utr_1\n" + ("ACGT" * 100) + "\n", encoding="utf-8")
    header_dict = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "utr_1", "LN": 400}],
    }
    header = pysam.AlignmentHeader.from_dict(header_dict)

    segs: list[pysam.AlignedSegment] = []
    # Sense fragment [100, 180) (length 80, R1+, R2-) x 2
    segs += _paired_segs(header, "s1", 0, 100, 50, False, 0, 0, 130, 50, True, 0)
    segs += _paired_segs(header, "s2", 0, 100, 50, False, 0, 0, 130, 50, True, 0)
    # Revcomp fragment [100, 180) (length 80, R1-, R2+) x 1 -> control orientation!
    segs += _paired_segs(header, "rc1", 0, 130, 50, True, 0, 0, 100, 50, False, 0)
    # Too-long fragment [50, 250) (length 200 > 129) -> rejected_fragment_length!
    segs += _paired_segs(header, "long1", 0, 50, 50, False, 0, 0, 200, 50, True, 0)

    bam_p = tmp_path / "RESA_0h.bam"
    _write_test_bam(bam_p, header_dict, segs)

    c_p = tmp_path / "RESA_0h.counts.tsv.gz"
    s_p = tmp_path / "RESA_0h.summary.tsv"
    count_oligos.main(
        [
            "sample",
            "--bam",
            str(bam_p),
            "--sample",
            "RESA_0h",
            "--layout",
            "paired",
            "--mode",
            "fragment_span",
            "--strand-mode",
            "unstranded",
            "--min-fragment-length",
            "56",
            "--max-fragment-length",
            "129",
            "--out-counts",
            str(c_p),
            "--out-summary",
            str(s_p),
        ]
    )

    out_c = tmp_path / "construct_counts.tsv"
    out_spans = tmp_path / "fragment_span_counts.tsv.gz"
    out_sum = tmp_path / "summary.tsv"
    count_oligos.main(
        [
            "merge",
            "--fasta",
            str(fa),
            "--samples",
            "RESA_0h",
            "--sample-counts",
            str(c_p),
            "--sample-summaries",
            str(s_p),
            "--out-construct-counts",
            str(out_c),
            "--out-span-counts",
            str(out_spans),
            "--out-summary",
            str(out_sum),
        ]
    )

    with gzip.open(out_spans, "rt", encoding="utf-8") as gz:
        spans = list(csv.DictReader(gz, delimiter="\t"))
    by_span = {r["span_id"]: (r["orientation"], int(r["length"]), int(r["RESA_0h"])) for r in spans}
    assert by_span == {
        "utr_1:100-180:sense": ("sense", 80, 2),
        "utr_1:100-180:revcomp": ("revcomp", 80, 1),
    }
