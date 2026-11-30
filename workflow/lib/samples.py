from __future__ import annotations

import csv
import io
import re
from collections import defaultdict
from pathlib import Path
from typing import Any

GENERIC_REQUIRED_COLUMNS = ["sample_id", "unit_id", "fastq_1"]
RNASEQ_REQUIRED_COLUMNS = [
    "sample_id",
    "unit_id",
    "fastq_1",
    "condition",
    "replicate",
    "strandedness",
]
ATACSEQ_REQUIRED_COLUMNS = [
    "sample_id",
    "unit_id",
    "fastq_1",
    "condition",
    "replicate",
]
ECLIP_REQUIRED_COLUMNS = [
    "sample_id",
    "unit_id",
    "fastq_1",
    "condition",
    "replicate",
    "library_type",
    "target",
]
MUTATIONAL_PROFILING_REQUIRED_COLUMNS = [
    "sample_id",
    "unit_id",
    "fastq_1",
    "condition",
    "replicate",
    "strandedness",
    "library_type",
]
NRSEQ_REQUIRED_COLUMNS = [
    "sample_id",
    "unit_id",
    "fastq_1",
    "condition",
    "replicate",
    "strandedness",
    "library_type",
]


def required_columns_for_assay(assay: str, stage: str = "raw") -> list[str]:
    if assay == "rnaseq":
        base = list(RNASEQ_REQUIRED_COLUMNS)
    elif assay == "atacseq":
        base = list(ATACSEQ_REQUIRED_COLUMNS)
    elif assay == "eclip":
        base = list(ECLIP_REQUIRED_COLUMNS)
    elif assay == "mutational_profiling":
        base = list(MUTATIONAL_PROFILING_REQUIRED_COLUMNS)
    elif assay == "nrseq":
        base = list(NRSEQ_REQUIRED_COLUMNS)
    else:
        base = list(GENERIC_REQUIRED_COLUMNS)

    if stage == "aligned_bam":
        return [
            col
            for col in base
            if col != "fastq_1"
        ] + ["bam", "layout"]
    return base


def project_path(path: str | Path, project_root: str | Path | None = None) -> Path:
    candidate = Path(path)
    if candidate.is_absolute():
        return candidate
    root = Path(project_root) if project_root else Path.cwd()
    return (root / candidate).resolve()


def load_samples(
    path: str | Path,
    assay: str,
    project_root: str | Path | None = None,
    stage: str = "raw",
) -> list[dict[str, str]]:
    sample_path = project_path(path, project_root)
    if not sample_path.exists():
        raise FileNotFoundError(f"Samples file does not exist: {sample_path}")

    with sample_path.open("r", encoding="utf-8", newline="") as handle:
        text = "".join(line for line in handle if not line.lstrip().startswith("#"))
        reader = csv.DictReader(io.StringIO(text), delimiter="\t")
        fieldnames = reader.fieldnames or []
        effective_stage = (
            "aligned_bam"
            if (stage == "aligned_bam" or ("bam" in fieldnames and "fastq_1" not in fieldnames))
            else stage
        )
        missing = [
            col
            for col in required_columns_for_assay(assay, effective_stage)
            if col not in fieldnames
        ]
        if missing:
            raise ValueError(
                f"Samples file {sample_path} is missing required columns: "
                + ", ".join(missing)
            )
        rows = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
            if any((value or "").strip() for value in row.values())
        ]
        for row in rows:
            row.setdefault("fastq_1", "")
            row.setdefault("fastq_2", "")
            row.setdefault("bam", "")
            row.setdefault("layout", "")
            row.setdefault("sra_id", "")
            row.setdefault("sra_layout", "")
            row.setdefault("pool_id", "")
            row.setdefault("inline_barcodes", "")
            row.setdefault("input_sample_id", "")
            row.setdefault("library_type", "")
            row.setdefault("target", "")
            if (
                assay in {"mutational_profiling", "nrseq"}
                and row["library_type"].lower() == "negative control"
            ):
                row["library_type"] = "negative_control"

    seen_units: set[str] = set()
    for row in rows:
        unit = unit_key(row)
        if unit in seen_units:
            raise ValueError(
                f"Duplicate sample/unit combination in samples file: {unit}"
            )
        seen_units.add(unit)
    return rows


def sample_ids(samples: list[dict[str, str]]) -> list[str]:
    return sorted({row["sample_id"] for row in samples})


def unit_key(row: dict[str, str]) -> str:
    return f"{row['sample_id']}__{row['unit_id']}"


def unit_ids(samples: list[dict[str, str]]) -> list[str]:
    return [unit_key(row) for row in samples]


def units_by_sample(samples: list[dict[str, str]]) -> dict[str, list[dict[str, str]]]:
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in samples:
        grouped[row["sample_id"]].append(row)
    return dict(grouped)


def sample_by_unit(samples: list[dict[str, str]], unit: str) -> dict[str, str]:
    for row in samples:
        if unit_key(row) == unit:
            return row
    raise KeyError(f"Unknown sample unit: {unit}")


def has_sra_samples(samples: list[dict[str, str]]) -> bool:
    return any(
        row.get("sra_id") and not row.get("fastq_1") and not row.get("bam")
        for row in samples
    )


def sample_bam_inputs(samples: list[dict[str, str]], sample: str) -> list[str]:
    bams = [row.get("bam", "") for row in units_by_sample(samples)[sample] if row.get("bam")]
    if not bams:
        raise ValueError(f"Sample {sample} has no 'bam' path configured")
    return bams


def sra_fastq_path(row: dict[str, str], results_dir: str, read: str) -> str:
    suffix = "R1" if read == "R1" else "R2"
    return f"{results_dir}/fastq/sra/{unit_key(row)}_{suffix}.fastq.gz"


def row_is_paired(row: dict[str, str]) -> bool:
    if row.get("bam") and not row.get("fastq_1"):
        return row.get("layout", "").strip().lower() == "paired"
    return bool(row.get("fastq_2")) or row.get("sra_layout") == "paired"


def unit_layout(samples: list[dict[str, str]], unit: str) -> str:
    return "paired" if row_is_paired(sample_by_unit(samples, unit)) else "single"


def sample_layout(samples: list[dict[str, str]], sample: str) -> str:
    layouts = {
        "paired" if row_is_paired(row) else "single"
        for row in units_by_sample(samples)[sample]
    }
    if len(layouts) != 1:
        raise ValueError(f"Sample {sample} mixes paired-end and single-end units")
    return layouts.pop()


def run_layout(samples: list[dict[str, str]]) -> str:
    layouts = {sample_layout(samples, sample) for sample in sample_ids(samples)}
    if len(layouts) != 1:
        return "mixed"
    return layouts.pop()


def input_stage(config: dict[str, Any]) -> str:
    return str((config.get("preprocessing", {}) or {}).get("input_stage", "raw"))


def umi_read_settings(config: dict[str, Any], read: str) -> dict[str, Any]:
    value = (config.get("modules", {}) or {}).get("umi_extraction", {}) or {}
    settings = value.get(read.lower(), {}) or {}
    return settings if isinstance(settings, dict) else {}


def processed_unit_layout(
    config: dict[str, Any], samples: list[dict[str, str]], unit: str
) -> str:
    raw_layout = unit_layout(samples, unit)
    if raw_layout == "single" or input_stage(config) == "umi_extracted":
        return raw_layout
    umi = (config.get("modules", {}) or {}).get("umi_extraction", {}) or {}
    if not umi.get("enabled", False):
        return raw_layout
    r1_role = str(umi_read_settings(config, "read1").get("role", "biological"))
    r2_role = str(umi_read_settings(config, "read2").get("role", "biological"))
    if r1_role == "umi_only" and r2_role != "umi_only":
        return "single_r2"
    if r2_role == "umi_only" and r1_role != "umi_only":
        return "single"
    return raw_layout


def processed_sample_layout(
    config: dict[str, Any], samples: list[dict[str, str]], sample: str
) -> str:
    layouts = {
        processed_unit_layout(config, samples, unit_key(row))
        for row in units_by_sample(samples)[sample]
    }
    if len(layouts) != 1:
        raise ValueError(
            f"Sample {sample} mixes processed read layouts: {sorted(layouts)}"
        )
    layout = layouts.pop()
    return "single" if layout in {"single", "single_r2"} else layout


def parse_inline_barcodes(value: str) -> list[tuple[str, str]]:
    """Parse a Name=SEQUENCE comma-list without silently accepting ambiguity."""
    if not value.strip():
        return []
    result: list[tuple[str, str]] = []
    for item in value.split(","):
        pieces = item.strip().split("=", 1)
        if len(pieces) != 2 or not all(pieces):
            raise ValueError(
                f"Invalid inline barcode '{item}'; expected comma-separated Name=SEQUENCE values"
            )
        name, sequence = pieces[0].strip(), pieces[1].strip().upper()
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", name):
            raise ValueError(f"Invalid inline barcode name '{name}'")
        if not re.fullmatch(r"[ACGTRYSWKMBDHVN]+", sequence):
            raise ValueError(f"Invalid inline barcode sequence for {name}: {sequence}")
        result.append((name, sequence))
    if len({name for name, _ in result}) != len(result):
        raise ValueError("Inline barcode names must be unique within a sample unit")
    return result


def pool_rows(samples: list[dict[str, str]], pool: str) -> list[dict[str, str]]:
    return [row for row in samples if row.get("pool_id") == pool]


def pool_ids(samples: list[dict[str, str]], barcoded_only: bool = False) -> list[str]:
    values = {
        row.get("pool_id", "")
        for row in samples
        if row.get("pool_id") and (not barcoded_only or row.get("inline_barcodes"))
    }
    return sorted(values)


def pool_source_row(samples: list[dict[str, str]], pool: str) -> dict[str, str]:
    rows = pool_rows(samples, pool)
    if not rows:
        raise KeyError(f"Unknown FASTQ pool: {pool}")
    return rows[0]


def pool_fastq_for_read(
    samples: list[dict[str, str]], pool: str, read: str, results_dir: str
) -> str:
    return fastq_for_read(
        samples, unit_key(pool_source_row(samples, pool)), read, results_dir
    )


def demultiplexing_active(config: dict[str, Any]) -> bool:
    module = (config.get("modules", {}) or {}).get(
        "inline_barcode_demultiplexing", {}
    ) or {}
    return input_stage(config) == "raw" and bool(module.get("enabled", False))


def unit_has_inline_barcodes(samples: list[dict[str, str]], unit: str) -> bool:
    row = sample_by_unit(samples, unit)
    return bool(parse_inline_barcodes(row.get("inline_barcodes", "")))


def sample_has_inline_barcodes(samples: list[dict[str, str]], sample: str) -> bool:
    return any(
        bool(parse_inline_barcodes(row.get("inline_barcodes", "")))
        for row in units_by_sample(samples)[sample]
    )


def barcode_stamping_active(
    config: dict[str, Any], samples: list[dict[str, str]]
) -> bool:
    return not demultiplexing_active(config) and any(
        bool(parse_inline_barcodes(row.get("inline_barcodes", ""))) for row in samples
    )


def umi_extraction_active(config: dict[str, Any]) -> bool:
    module = (config.get("modules", {}) or {}).get("umi_extraction", {}) or {}
    return input_stage(config) != "umi_extracted" and bool(module.get("enabled", False))


def demultiplexed_fastq_path(results_dir: str, unit: str, read: str) -> str:
    return f"{results_dir}/fastq/demultiplexed/{unit}_{read}.fastq.gz"


def barcode_stamped_fastq_path(results_dir: str, unit: str, read: str) -> str:
    return f"{results_dir}/fastq/barcode_stamped/{unit}_{read}.fastq.gz"


def umi_extracted_fastq_path(results_dir: str, unit: str, read: str) -> str:
    return f"{results_dir}/fastq/umi_extracted/{unit}_{read}.fastq.gz"


def preprocessing_fastq_for_read(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    unit: str,
    read: str,
    results_dir: str,
) -> str:
    row = sample_by_unit(samples, unit)
    if parse_inline_barcodes(row.get("inline_barcodes", "")):
        if demultiplexing_active(config):
            return demultiplexed_fastq_path(results_dir, unit, read)
        return barcode_stamped_fastq_path(results_dir, unit, read)
    return fastq_for_read(samples, unit, read, results_dir)


def optional_preprocessing_fastq_for_read(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    unit: str,
    read: str,
    results_dir: str,
) -> list[str]:
    if read == "R2" and unit_layout(samples, unit) != "paired":
        return []
    return [preprocessing_fastq_for_read(config, samples, unit, read, results_dir)]


def pre_trimming_fastq_for_read(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    unit: str,
    read: str,
    results_dir: str,
) -> str:
    if umi_extraction_active(config):
        return umi_extracted_fastq_path(results_dir, unit, read)
    return preprocessing_fastq_for_read(config, samples, unit, read, results_dir)


def optional_pre_trimming_fastq_for_read(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    unit: str,
    read: str,
    results_dir: str,
) -> list[str]:
    layout = processed_unit_layout(config, samples, unit)
    if (read == "R1" and layout == "single_r2") or (
        read == "R2" and layout == "single"
    ):
        return []
    if read == "R2" and layout not in {"paired", "single_r2"}:
        return []
    return [pre_trimming_fastq_for_read(config, samples, unit, read, results_dir)]


def fastqc_input_fastq(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    source: str,
    read: str,
    results_dir: str,
) -> str:
    if demultiplexing_active(config) and source in pool_ids(samples):
        return pool_fastq_for_read(samples, source, read, results_dir)
    return fastq_for_read(samples, source, read, results_dir)


def fastq_for_read(
    samples: list[dict[str, str]], unit: str, read: str, results_dir: str | None = None
) -> str:
    row = sample_by_unit(samples, unit)
    column = "fastq_1" if read == "R1" else "fastq_2"
    value = row.get(column, "")
    if value:
        return value
    if row.get("sra_id"):
        if read == "R2" and not row_is_paired(row):
            raise ValueError(f"Sample unit {unit} is single-end and has no {column}")
        if results_dir is None:
            raise ValueError(
                f"Sample unit {unit} uses sra_id and needs results_dir to resolve {column}"
            )
        return sra_fastq_path(row, results_dir, read)
    if not value:
        raise ValueError(f"Sample unit {unit} is missing {column}")


def optional_fastq_for_read(
    samples: list[dict[str, str]], unit: str, read: str, results_dir: str | None = None
) -> list[str]:
    row = sample_by_unit(samples, unit)
    value = row.get("fastq_1" if read == "R1" else "fastq_2", "")
    if value:
        return [value]
    if row.get("sra_id") and (read == "R1" or row_is_paired(row)):
        if results_dir is None:
            raise ValueError(
                f"Sample unit {unit} uses sra_id and needs results_dir to resolve {read}"
            )
        return [sra_fastq_path(row, results_dir, read)]
    return [value] if value else []


def fastqc_targets(samples: list[dict[str, str]], results_dir: str) -> list[str]:
    targets: list[str] = []
    for row in samples:
        unit = unit_key(row)
        if row.get("fastq_1") or row.get("sra_id"):
            targets.append(f"{results_dir}/qc/fastqc/{unit}.R1")
        if row_is_paired(row):
            targets.append(f"{results_dir}/qc/fastqc/{unit}.R2")
    return targets


def input_fastqc_targets(
    config: dict[str, Any], samples: list[dict[str, str]], results_dir: str
) -> list[str]:
    if not demultiplexing_active(config):
        return fastqc_targets(samples, results_dir)
    targets: list[str] = []
    pooled_units = {
        unit_key(row)
        for row in samples
        if row.get("pool_id") and row.get("inline_barcodes")
    }
    for pool in pool_ids(samples, barcoded_only=True):
        row = pool_source_row(samples, pool)
        targets.append(f"{results_dir}/qc/fastqc/{pool}.R1")
        if row_is_paired(row):
            targets.append(f"{results_dir}/qc/fastqc/{pool}.R2")
    for row in samples:
        unit = unit_key(row)
        if unit in pooled_units:
            continue
        targets.append(f"{results_dir}/qc/fastqc/{unit}.R1")
        if row_is_paired(row):
            targets.append(f"{results_dir}/qc/fastqc/{unit}.R2")
    return targets


def trimmed_fastq_targets(
    samples: list[dict[str, str]],
    results_dir: str,
    config: dict[str, Any] | None = None,
) -> list[str]:
    targets: list[str] = []
    for row in samples:
        unit = unit_key(row)
        targets.append(f"{results_dir}/fastq/trimmed/{unit}_R1.fastq.gz")
        layout = (
            processed_unit_layout(config, samples, unit)
            if config
            else unit_layout(samples, unit)
        )
        if layout in {"paired", "single_r2"}:
            targets.append(f"{results_dir}/fastq/trimmed/{unit}_R2.fastq.gz")
    return targets


def raw_bam_targets(samples: list[dict[str, str]], results_dir: str) -> list[str]:
    return [
        item
        for sample in sample_ids(samples)
        for item in [
            f"{results_dir}/bam/raw/{sample}.bam",
            f"{results_dir}/bam/raw/{sample}.bam.bai",
        ]
    ]


def markdup_bam_targets(samples: list[dict[str, str]], results_dir: str) -> list[str]:
    return [
        item
        for sample in sample_ids(samples)
        for item in [
            f"{results_dir}/bam/markdup/{sample}.bam",
            f"{results_dir}/bam/markdup/{sample}.bam.bai",
        ]
    ]


def filtered_bam_targets(samples: list[dict[str, str]], results_dir: str) -> list[str]:
    return [
        item
        for sample in sample_ids(samples)
        for item in [
            f"{results_dir}/bam/filtered/{sample}.bam",
            f"{results_dir}/bam/filtered/{sample}.bam.bai",
        ]
    ]


def bam_qc_targets(samples: list[dict[str, str]], results_dir: str) -> list[str]:
    return [
        item
        for sample in sample_ids(samples)
        for item in [
            f"{results_dir}/qc/bam/{sample}.flagstat.txt",
            f"{results_dir}/qc/bam/{sample}.idxstats.txt",
        ]
    ]


def bigwig_targets(samples: list[dict[str, str]], results_dir: str) -> list[str]:
    return [
        f"{results_dir}/tracks/bigwig/{sample}.bw" for sample in sample_ids(samples)
    ]


def narrowpeak_targets(samples: list[dict[str, str]], results_dir: str) -> list[str]:
    return [
        f"{results_dir}/peaks/macs3/{sample}/{sample}_peaks.narrowPeak"
        for sample in sample_ids(samples)
    ]


def frip_targets(samples: list[dict[str, str]], results_dir: str) -> list[str]:
    return [
        f"{results_dir}/qc/atac/{sample}.frip.txt" for sample in sample_ids(samples)
    ]


def library_complexity_targets(
    samples: list[dict[str, str]], results_dir: str
) -> list[str]:
    return [
        f"{results_dir}/qc/atac/{sample}.library_complexity.txt"
        for sample in sample_ids(samples)
    ]


def fragment_length_targets(
    samples: list[dict[str, str]], results_dir: str
) -> list[str]:
    return [
        f"{results_dir}/qc/atac/{sample}.fragment_lengths.txt"
        for sample in sample_ids(samples)
    ]


def tss_enrichment_targets(
    samples: list[dict[str, str]], results_dir: str
) -> list[str]:
    return [
        f"{results_dir}/qc/atac/{sample}.tss_enrichment.txt"
        for sample in sample_ids(samples)
    ]


def transcriptome_bam_targets(
    samples: list[dict[str, str]], results_dir: str
) -> list[str]:
    return [
        f"{results_dir}/bam/transcriptome/{sample}.bam"
        for sample in sample_ids(samples)
    ]


def alignment_fastq_1(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    sample: str,
    results_dir: str,
    use_trimmed: bool,
) -> list[str]:
    rows = units_by_sample(samples)[sample]
    if use_trimmed:
        return [
            f"{results_dir}/fastq/trimmed/{unit_key(row)}_R1.fastq.gz"
            for row in rows
            if processed_unit_layout(config, samples, unit_key(row)) != "single_r2"
        ]
    return [
        pre_trimming_fastq_for_read(config, samples, unit_key(row), "R1", results_dir)
        for row in rows
        if processed_unit_layout(config, samples, unit_key(row)) != "single_r2"
    ]


def alignment_fastq_2(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    sample: str,
    results_dir: str,
    use_trimmed: bool,
) -> list[str]:
    rows = units_by_sample(samples)[sample]
    if use_trimmed:
        return [
            f"{results_dir}/fastq/trimmed/{unit_key(row)}_R2.fastq.gz"
            for row in rows
            if processed_unit_layout(config, samples, unit_key(row))
            in {"paired", "single_r2"}
        ]
    return [
        pre_trimming_fastq_for_read(config, samples, unit_key(row), "R2", results_dir)
        for row in rows
        if processed_unit_layout(config, samples, unit_key(row))
        in {"paired", "single_r2"}
    ]


def pre_dedup_bam_targets(samples: list[dict[str, str]], results_dir: str) -> list[str]:
    return [
        item
        for sample in sample_ids(samples)
        for item in [
            f"{results_dir}/bam/pre_dedup/{sample}.bam",
            f"{results_dir}/bam/pre_dedup/{sample}.bam.bai",
        ]
    ]


def umi_dedup_bam_targets(samples: list[dict[str, str]], results_dir: str) -> list[str]:
    return [
        item
        for sample in sample_ids(samples)
        for item in [
            f"{results_dir}/bam/umi_dedup/{sample}.bam",
            f"{results_dir}/bam/umi_dedup/{sample}.bam.bai",
        ]
    ]


def pre_dedup_qc_targets(samples: list[dict[str, str]], results_dir: str) -> list[str]:
    return [
        item
        for sample in sample_ids(samples)
        for item in [
            f"{results_dir}/qc/bam/pre_dedup/{sample}.flagstat.txt",
            f"{results_dir}/qc/bam/pre_dedup/{sample}.idxstats.txt",
        ]
    ]


def clip_coverage_targets(samples: list[dict[str, str]], results_dir: str) -> list[str]:
    return [
        f"{results_dir}/tracks/read_coverage/{sample}.{strand}.bw"
        for sample in sample_ids(samples)
        for strand in ("plus", "minus")
    ]


def crosslink_site_targets(
    samples: list[dict[str, str]], results_dir: str
) -> list[str]:
    return [
        f"{results_dir}/tracks/crosslink_sites/{sample}.{strand}.bw"
        for sample in sample_ids(samples)
        for strand in ("plus", "minus")
    ]


def sample_metadata(samples: list[dict[str, str]], sample: str, key: str) -> str:
    values = {row.get(key, "") for row in units_by_sample(samples)[sample]}
    if len(values) != 1:
        raise ValueError(f"Sample {sample} has inconsistent {key}: {sorted(values)}")
    return values.pop()


def enrichment_pairs(samples: list[dict[str, str]]) -> list[tuple[str, str]]:
    pairs: list[tuple[str, str]] = []
    known = set(sample_ids(samples))
    for sample in sample_ids(samples):
        if sample_metadata(samples, sample, "library_type") != "ip":
            continue
        control = sample_metadata(samples, sample, "input_sample_id")
        if (
            control
            and control in known
            and sample_metadata(samples, control, "library_type") == "sm_input"
        ):
            pairs.append((sample, control))
    return pairs


def enrichment_targets(samples: list[dict[str, str]], results_dir: str) -> list[str]:
    return [
        f"{results_dir}/tracks/enrichment/{sample}.vs.{control}.{strand}.bw"
        for sample, control in enrichment_pairs(samples)
        for strand in ("plus", "minus")
    ]


def sample_strandedness(samples: list[dict[str, str]], sample: str) -> str:
    values = {
        row.get("strandedness", "unstranded")
        for row in units_by_sample(samples)[sample]
    }
    if len(values) != 1:
        raise ValueError(
            f"Sample {sample} has mixed strandedness values: {sorted(values)}"
        )
    return values.pop() or "unstranded"


def rsem_strandedness_arg(samples: list[dict[str, str]], sample: str) -> str:
    """Translate SnakeVerse sample-sheet values to RSEM's strandedness values."""
    value = sample_strandedness(samples, sample)
    return f"--strandedness {'none' if value == 'unstranded' else value}"


def as_csv(values: Any) -> str:
    if isinstance(values, str):
        return values
    return ",".join(str(value) for value in values)


def as_space(values: Any) -> str:
    if isinstance(values, str):
        return values
    return " ".join(str(value) for value in values)


def bowtie2_reads_arg(r1: Any, r2: Any) -> str:
    if r1 and r2:
        return f"-1 {as_csv(r1)} -2 {as_csv(r2)}"
    if r2:
        return f"-U {as_csv(r2)}"
    return f"-U {as_csv(r1)}"


def star_reads_arg(r1: Any, r2: Any) -> str:
    if r1 and r2:
        return f"{as_csv(r1)} {as_csv(r2)}"
    if r2:
        return as_csv(r2)
    return as_csv(r1)


def bwa_mem2_reads_arg(r1: Any, r2: Any) -> str:
    if r1 and r2:
        return f"<(gzip -cdf {as_space(r1)}) <(gzip -cdf {as_space(r2)})"
    if r2:
        return f"<(gzip -cdf {as_space(r2)})"
    return f"<(gzip -cdf {as_space(r1)})"


def featurecounts_paired_end(
    samples: list[dict[str, str]], config: dict[str, Any]
) -> bool:
    params = config.get("modules", {}).get("gene_counts", {}) or {}
    value = params.get("paired_end", "auto")
    layout = run_layout(samples)
    if layout == "mixed":
        raise ValueError(
            "featureCounts requires all samples in a run to share PE/SE layout"
        )
    if value == "auto":
        return layout == "paired"
    if bool(value) and layout == "single":
        raise ValueError(
            "featureCounts paired_end is true, but the sample sheet is single-end"
        )
    return bool(value)


def featurecounts_count_read_pairs(
    samples: list[dict[str, str]], config: dict[str, Any]
) -> bool:
    params = config.get("modules", {}).get("gene_counts", {}) or {}
    value = params.get("count_read_pairs", "auto")
    if value == "auto":
        return featurecounts_paired_end(samples, config)
    return bool(value)


def featurecounts_strand(samples: list[dict[str, str]], config: dict[str, Any]) -> int:
    """Translate run-level strandedness semantics to featureCounts -s."""
    module = config.get("modules", {}).get("gene_counts", {}) or {}
    value = module.get("strandedness", "sample")
    if value == "sample":
        values = {
            row.get("strandedness", "unstranded") or "unstranded" for row in samples
        }
        if len(values) != 1:
            raise ValueError(
                "featureCounts runs all samples together and requires one strandedness; "
                f"sample sheet contains {sorted(values)}"
            )
        value = values.pop()
    mapping = {"unstranded": 0, "forward": 1, "reverse": 2, 0: 0, 1: 1, 2: 2}
    if value not in mapping:
        raise ValueError(
            "modules.gene_counts.strandedness must be sample, unstranded, forward, or reverse"
        )
    return mapping[value]
