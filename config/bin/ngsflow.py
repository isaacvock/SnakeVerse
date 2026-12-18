#!/usr/bin/env python3
"""Self-contained local configuration helper for SnakeVerse.

This script materializes, explains, and validates editable files from
config/_catalog. It has zero dependency on workflow/lib being present locally,
so it works identically in full git checkouts and Snakedeploy deployments.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import io
from pathlib import Path
import re
import sys
from typing import Any

try:
    import yaml
except ImportError:  # pragma: no cover
    yaml = None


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

INDEX_KEYS = {
    "bowtie2": "bowtie2",
    "star": "star",
    "bwa_mem2": "bwa_mem2",
    "hisat3n": "hisat3n",
}

STAR_INDEX_FILES = (
    "Genome",
    "SA",
    "SAindex",
    "chrLength.txt",
    "chrName.txt",
    "chrNameLength.txt",
    "chrStart.txt",
    "genomeParameters.txt",
)

MULTI_STAGE_TOOL_SECTIONS: dict[str, set[str]] = {
    "bowtie2": {"index", "align"},
    "bwa_mem2": {"index", "align"},
    "cutadapt": {"demultiplex", "trim"},
    "hisat3n": {"index", "align"},
    "rsem": {"prepare_reference", "quant"},
    "samtools": {"sort", "filter"},
    "sra_tools": {"fasterq_dump"},
    "star": {"index", "align"},
    "umi_tools": {"extract", "dedup"},
}

TRIMMING_TOOLS = {"cutadapt", "fastp"}
ALIGNMENT_TOOLS = set(INDEX_KEYS)
FEATURECOUNTS_RUN_KEYS = {
    "feature_type",
    "attribute_type",
    "strand",
    "strandedness",
    "paired_end",
    "count_read_pairs",
    "require_both_ends_mapped",
    "count_multimapping_reads",
    "count_overlapping_features",
}
RSEM_RUN_KEYS = {"alignments", "paired_end", "strandedness", "num_threads"}
ADAPTER_TOOL_KEYS = {
    "fastp": {"detect_adapter_for_pe", "adapter_sequence", "adapter_sequence_r2"},
    "cutadapt": {"adapter_r1", "adapter_r2", "front_r1", "front_r2"},
}

VALID_ACGT = frozenset(("A", "C", "G", "T"))
VALID_MUT_TYPES = frozenset(
    f"{r}{a}" for r in "ACGT" for a in "ACGT" if r != a
)
ANOMALY_MODES = frozenset(
    ("auto", "controls", "controls_only", "treated", "all_samples")
)
VALID_LIBRARY_TYPES = frozenset(("treated", "negative_control"))
VALID_NRSEQ_FEATURES = frozenset(
    (
        "genes",
        "exons",
        "tec",
        "exonic_bins",
        "junctions",
        "three_prime_utr",
        "transcripts",
    )
)
VALID_TEC_MODES = frozenset(("auto", "transcriptome", "genome"))
VALID_3UTR_MODES = frozenset(("annotated", "denovo"))
VALID_OVERLAP_MODES = frozenset(("quality_first", "prefer_mutant"))
VALID_TRACK_FORMATS = frozenset(("bigwig", "tdf", "both"))


def require_yaml() -> None:
    if yaml is None:
        raise SystemExit(
            "PyYAML is required. Install it in the active environment or use "
            "the snakeverse-dev conda environment."
        )


def script_paths() -> tuple[Path, Path, Path]:
    config_root = Path(__file__).resolve().parents[1]
    return config_root.parent, config_root, config_root / "_catalog"


def load_yaml(path: str | Path) -> dict[str, Any]:
    require_yaml()
    yaml_path = Path(path)
    if not yaml_path.exists():
        raise FileNotFoundError(f"YAML file does not exist: {yaml_path}")
    with yaml_path.open("r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle) or {}
    if not isinstance(data, dict):
        raise ValueError(f"YAML file must contain a mapping at top level: {yaml_path}")
    return data


def project_path(value: str | Path, project_root: Path) -> Path:
    path = Path(value)
    return path if path.is_absolute() else (project_root / path).resolve()


def display_path(path: Path, project_root: Path) -> str:
    try:
        return path.resolve().relative_to(project_root.resolve()).as_posix()
    except ValueError:
        return path.resolve().as_posix()


def catalog_manifest() -> dict[str, Any]:
    return load_yaml(script_paths()[2] / "manifest.yaml")


def assay_entry(assay: str) -> dict[str, Any]:
    assays = catalog_manifest().get("assays", {})
    if assay not in assays:
        raise ValueError(
            f"Unknown assay '{assay}'. Run: python config/bin/ngsflow.py list assays"
        )
    return assays[assay]


def recipe_entry(assay: str, recipe: str) -> dict[str, Any]:
    recipes = assay_entry(assay).get("recipes", {})
    if recipe not in recipes:
        raise ValueError(
            f"Unknown recipe '{recipe}' for assay '{assay}'. Run: "
            f"python config/bin/ngsflow.py list recipes --assay {assay}"
        )
    return recipes[recipe]


def render_template(text: str, replacements: dict[str, str]) -> str:
    for key, value in replacements.items():
        text = text.replace("{{" + key + "}}", value)
    return text


def materialize(
    source: Path,
    destination: Path,
    replacements: dict[str, str],
    overwrite: bool,
    skip_existing: bool,
) -> str:
    existed = destination.exists()
    if existed and not overwrite:
        if skip_existing:
            return f"skip  {destination}"
        raise FileExistsError(
            f"Refusing to overwrite existing file: {destination}. "
            "Use --skip-existing to keep it or --overwrite to replace it."
        )
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(
        render_template(source.read_text(encoding="utf-8"), replacements),
        encoding="utf-8",
    )
    return f"{'update' if existed else 'create'} {destination}"


def write_active_pointer(config_root: Path, run_name: str) -> Path:
    pointer = config_root / "config.yaml"
    pointer.write_text(
        "# Active SnakeVerse run pointer.\n"
        "# Switch runs with: python config/bin/ngsflow.py activate-run <run-name>\n"
        f"run_config: config/runs/{run_name}.yaml\n",
        encoding="utf-8",
    )
    return pointer


def resolve_config(configfile: str | Path) -> dict[str, Any]:
    project_root, _, _ = script_paths()
    pointer_path = project_path(configfile, project_root)
    pointer = load_yaml(pointer_path)
    run_value = pointer.get("run_config")
    if not run_value:
        raise ValueError(
            f"{display_path(pointer_path, project_root)} must define run_config"
        )
    run_path = project_path(str(run_value), project_root)
    run = load_yaml(run_path)
    if run.get("schema_version") != 2:
        raise ValueError(
            f"Run config must use schema_version: 2: {display_path(run_path, project_root)}"
        )

    reference_value = run.get("reference")
    if not reference_value:
        raise ValueError(
            f"Run config must define reference: {display_path(run_path, project_root)}"
        )
    reference_path = project_path(str(reference_value), project_root)
    reference_document = load_yaml(reference_path)
    reference = reference_document.get("reference")
    if not isinstance(reference, dict):
        raise ValueError(
            f"Reference file must contain a top-level reference mapping: {reference_path}"
        )

    config_root = pointer_path.parent
    tools: dict[str, dict[str, Any]] = {}
    tool_files: dict[str, str] = {}
    for tool_path in sorted((config_root / "tools").glob("*.yaml")):
        tool_config = load_yaml(tool_path)
        name = str(tool_config.get("tool") or tool_path.stem)
        if name in tools:
            raise ValueError(f"Duplicate tool configuration for '{name}'")
        tools[name] = tool_config
        tool_files[name] = display_path(tool_path, project_root)

    resolved = dict(run)
    resolved["reference"] = reference
    resolved["tools"] = tools
    resolved["_ngsflow"] = {
        "project_root": project_root.as_posix(),
        "configfile": display_path(pointer_path, project_root),
        "run_config": display_path(run_path, project_root),
        "reference_file": display_path(reference_path, project_root),
        "tool_files": tool_files,
    }
    return resolved


def module(config: dict[str, Any], name: str) -> dict[str, Any]:
    value = (config.get("modules") or {}).get(name, {})
    return value if isinstance(value, dict) else {}


def module_enabled(config: dict[str, Any], name: str) -> bool:
    return bool(module(config, name).get("enabled", False))


def _input_stage(config: dict[str, Any]) -> str:
    return str((config.get("preprocessing", {}) or {}).get("input_stage", "raw"))


def _required_columns_for_assay(assay: str, stage: str = "raw") -> list[str]:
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
        return [col for col in base if col != "fastq_1"] + ["bam", "layout"]
    return base


def _unit_key(row: dict[str, str]) -> str:
    return f"{row['sample_id']}__{row['unit_id']}"


def _sample_ids(samples: list[dict[str, str]]) -> list[str]:
    return sorted({row["sample_id"] for row in samples})


def _units_by_sample(samples: list[dict[str, str]]) -> dict[str, list[dict[str, str]]]:
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in samples:
        grouped[row["sample_id"]].append(row)
    return dict(grouped)


def _sample_by_unit(samples: list[dict[str, str]], unit: str) -> dict[str, str]:
    for row in samples:
        if _unit_key(row) == unit:
            return row
    raise KeyError(f"Unknown sample unit: {unit}")


def _has_sra_samples(samples: list[dict[str, str]]) -> bool:
    return any(
        row.get("sra_id") and not row.get("fastq_1") and not row.get("bam")
        for row in samples
    )


def _row_is_paired(row: dict[str, str]) -> bool:
    if row.get("bam") and not row.get("fastq_1"):
        return row.get("layout", "").strip().lower() == "paired"
    return bool(row.get("fastq_2")) or row.get("sra_layout") == "paired"


def _unit_layout(samples: list[dict[str, str]], unit: str) -> str:
    return "paired" if _row_is_paired(_sample_by_unit(samples, unit)) else "single"


def _sample_layout(samples: list[dict[str, str]], sample: str) -> str:
    layouts = {
        "paired" if _row_is_paired(row) else "single"
        for row in _units_by_sample(samples)[sample]
    }
    if len(layouts) != 1:
        raise ValueError(f"Sample {sample} mixes paired-end and single-end units")
    return layouts.pop()


def _run_layout(samples: list[dict[str, str]]) -> str:
    layouts = {_sample_layout(samples, sample) for sample in _sample_ids(samples)}
    if len(layouts) != 1:
        return "mixed"
    return layouts.pop()


def _umi_read_settings(config: dict[str, Any], read: str) -> dict[str, Any]:
    value = module(config, "umi_extraction")
    settings = value.get(read.lower(), {}) or {}
    return settings if isinstance(settings, dict) else {}


def _processed_unit_layout(
    config: dict[str, Any], samples: list[dict[str, str]], unit: str
) -> str:
    raw_layout = _unit_layout(samples, unit)
    if raw_layout == "single" or _input_stage(config) == "umi_extracted":
        return raw_layout
    if not module_enabled(config, "umi_extraction"):
        return raw_layout
    r1_role = str(_umi_read_settings(config, "read1").get("role", "biological"))
    r2_role = str(_umi_read_settings(config, "read2").get("role", "biological"))
    if r1_role == "umi_only" and r2_role != "umi_only":
        return "single_r2"
    if r2_role == "umi_only" and r1_role != "umi_only":
        return "single"
    return raw_layout


def _processed_sample_layout(
    config: dict[str, Any], samples: list[dict[str, str]], sample: str
) -> str:
    layouts = {
        _processed_unit_layout(config, samples, _unit_key(row))
        for row in _units_by_sample(samples)[sample]
    }
    if len(layouts) != 1:
        raise ValueError(
            f"Sample {sample} mixes processed read layouts: {sorted(layouts)}"
        )
    layout = layouts.pop()
    return "single" if layout in {"single", "single_r2"} else layout


def _sample_metadata(samples: list[dict[str, str]], sample: str, key: str) -> str:
    values = {row.get(key, "") for row in _units_by_sample(samples)[sample]}
    if len(values) != 1:
        raise ValueError(f"Sample {sample} has inconsistent {key}: {sorted(values)}")
    return values.pop()


def _sample_strandedness(samples: list[dict[str, str]], sample: str) -> str:
    values = {
        row.get("strandedness", "unstranded")
        for row in _units_by_sample(samples)[sample]
    }
    if len(values) != 1:
        raise ValueError(
            f"Sample {sample} has mixed strandedness values: {sorted(values)}"
        )
    return values.pop() or "unstranded"


def _featurecounts_paired_end(
    samples: list[dict[str, str]], config: dict[str, Any]
) -> bool:
    params = module(config, "gene_counts")
    value = params.get("paired_end", "auto")
    layout = _run_layout(samples)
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


def _featurecounts_strand(samples: list[dict[str, str]], config: dict[str, Any]) -> int:
    mod_cfg = module(config, "gene_counts")
    value = mod_cfg.get("strandedness", "sample")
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


def _parse_inline_barcodes(value: str) -> list[tuple[str, str]]:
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


def _validate_qname_regex(value: str) -> None:
    compiled = re.compile(value)
    if "umi" not in compiled.groupindex:
        raise ValueError("UMI QNAME regex must contain a named group '(?P<umi>...)'")


def _coverage_normalization_mode(config: dict[str, Any]) -> str:
    deeptools_params = (
        (config.get("tools", {}) or {}).get("deeptools", {}).get("params", {}) or {}
    )
    module_params = module(config, "coverage").get("params", {}) or {}
    value = module_params.get(
        "normalize_using", deeptools_params.get("normalize_using", "CPM")
    )
    return str(value or "None")


def _normalize_base_change_token(raw: str) -> str:
    cleaned = raw.strip().upper().replace(" ", "")
    if "," in cleaned:
        parts = [p for p in cleaned.split(",") if p]
        if (
            len(parts) == 2
            and parts[0] in VALID_ACGT
            and parts[1] in VALID_ACGT
            and parts[0] != parts[1]
        ):
            return f"{parts[0]},{parts[1]}"
    elif (
        len(cleaned) == 2
        and cleaned[0] in VALID_ACGT
        and cleaned[1] in VALID_ACGT
        and cleaned[0] != cleaned[1]
    ):
        return f"{cleaned[0]},{cleaned[1]}"
    raise ValueError(
        f"Invalid HISAT-3N base_change '{raw}'; expected 'REF,ALT' such as 'T,C' or 'G,A'"
    )


def _hisat3n_base_change(config: dict[str, Any]) -> str:
    aln_mod = module(config, "alignment")
    explicit = str(aln_mod.get("base_change") or "").strip()
    if explicit and explicit.lower() != "auto":
        return _normalize_base_change_token(explicit)

    for mod_name in ("read_mutation_counts", "mutation_counts"):
        mod = module(config, mod_name)
        raw_mt = mod.get("mut_types")
        tokens: list[str] = []
        if isinstance(raw_mt, str):
            tokens = [t.strip() for t in raw_mt.split(",") if t.strip()]
        elif isinstance(raw_mt, (list, tuple)):
            for item in raw_mt:
                tokens.extend(t.strip() for t in str(item).split(",") if t.strip())
        if tokens:
            return _normalize_base_change_token(tokens[0])
    return "T,C"


def _configured_index(config: dict[str, Any], aligner: str) -> str:
    key = INDEX_KEYS.get(aligner)
    if not key:
        return ""
    indexes = (config.get("reference") or {}).get("indexes", {}) or {}
    return str(indexes.get(key) or "").rstrip("/")


def _cfg_project_path(config: dict[str, Any], value: str) -> Path:
    root = Path((config.get("_ngsflow") or {}).get("project_root", "."))
    path = Path(value)
    return path if path.is_absolute() else root / path


def _configured_index_is_ready(config: dict[str, Any], aligner: str) -> bool:
    configured = _configured_index(config, aligner)
    if not configured:
        return False
    index_path = _cfg_project_path(config, configured)
    if aligner == "star":
        return all((index_path / name).exists() for name in STAR_INDEX_FILES)
    if aligner == "bowtie2":
        small_index = (".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2")
        large_index = tuple(suffix + "l" for suffix in small_index)
        return all(Path(str(index_path) + suffix).exists() for suffix in small_index) or all(
            Path(str(index_path) + suffix).exists() for suffix in large_index
        )
    if aligner == "bwa_mem2":
        suffixes = (".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac")
        return all(Path(str(index_path) + suffix).exists() for suffix in suffixes)
    if aligner == "hisat3n":
        parent = index_path.parent
        if not parent.exists():
            return False
        matches = list(parent.glob(f"{index_path.name}.3n.*.ht2*"))
        return len(matches) >= 6
    return index_path.exists()


def _index_requires_build(config: dict[str, Any], aligner: str) -> bool:
    return not _configured_index_is_ready(config, aligner)


def _genome_fasta(config: dict[str, Any]) -> str:
    return str((config.get("reference") or {}).get("fasta") or "")


def _normalize_mutprof_library_type(raw: str) -> str:
    value = (raw or "").strip().lower()
    if value in {"negative control", "unlabeled", "unlabeled_control", "control"}:
        return "negative_control"
    if value == "labeled":
        return "treated"
    return value


def _parse_configured_mut_types(
    config: dict[str, Any], module_name: str | None = None
) -> list[str]:
    if module_name is not None:
        chosen_mod = module_name
    elif "read_mutation_counts" in (config.get("modules") or {}):
        chosen_mod = "read_mutation_counts"
    else:
        chosen_mod = "mutation_counts"

    raw = module(config, chosen_mod).get("mut_types")
    tokens: list[str] = []
    if isinstance(raw, str):
        tokens = [item.strip().upper() for item in raw.split(",") if item.strip()]
    elif isinstance(raw, (list, tuple)):
        for item in raw:
            for piece in str(item).split(","):
                cleaned = piece.strip().upper()
                if cleaned:
                    tokens.append(cleaned)
    elif raw is not None:
        raise ValueError(
            f"modules.{chosen_mod}.mut_types must be a list or comma-separated string"
        )

    deduped: list[str] = []
    for mt in tokens:
        if mt not in VALID_MUT_TYPES:
            raise ValueError(
                f"Invalid mutation type '{mt}' in modules.{chosen_mod}.mut_types; "
                "expected two distinct ACGT bases such as AG, CT, or TC"
            )
        if mt not in deduped:
            deduped.append(mt)
    if not deduped:
        raise ValueError(
            f"modules.{chosen_mod}.mut_types must specify at least one mutation type"
        )
    return deduped


def _samples_by_library_type(
    samples: list[dict[str, str]], library_type: str
) -> list[str]:
    target = _normalize_mutprof_library_type(library_type)
    matched: list[str] = []
    for sid in _sample_ids(samples):
        val = _normalize_mutprof_library_type(
            _sample_metadata(samples, sid, "library_type")
        )
        if val == target:
            matched.append(sid)
    return matched


def _resolve_no_control_candidates(
    settings: dict[str, Any], default_candidates: list[str], all_sids: list[str]
) -> list[str]:
    no_ctl = settings.get("no_control")
    if not isinstance(no_ctl, dict):
        return default_candidates
    raw = no_ctl.get("samples")
    if not raw:
        return default_candidates
    if isinstance(raw, str):
        parsed = [s.strip() for s in raw.split(",") if s.strip()]
    elif isinstance(raw, (list, tuple)):
        parsed = [str(s).strip() for s in raw if str(s).strip()]
    else:
        return default_candidates
    if not parsed:
        return default_candidates
    known = set(all_sids)
    deduped: list[str] = []
    for sid in parsed:
        if sid in known and sid not in deduped:
            deduped.append(sid)
    return deduped


def _anomaly_calling_selection(
    config: dict[str, Any], samples: list[dict[str, str]]
) -> tuple[list[str], bool]:
    settings = module(config, "anomaly_calling")
    mode = str(settings.get("mode", "auto")).strip().lower()
    controls = _samples_by_library_type(samples, "negative_control")
    treated = _samples_by_library_type(samples, "treated")
    all_sids = _sample_ids(samples)

    if mode == "auto":
        if controls:
            return controls, False
        return _resolve_no_control_candidates(settings, treated, all_sids), True
    if mode in {"controls", "controls_only"}:
        return controls, False
    if mode == "treated":
        return _resolve_no_control_candidates(settings, treated, all_sids), True
    if mode == "all_samples":
        return _resolve_no_control_candidates(settings, all_sids, all_sids), True
    raise ValueError(
        f"Unsupported modules.anomaly_calling.mode '{mode}'; "
        f"expected one of {', '.join(sorted(ANOMALY_MODES))}"
    )


def _nrseq_features_dict(config: dict[str, Any]) -> dict[str, Any]:
    feats = module(config, "feature_assignment").get("features", {})
    return feats if isinstance(feats, dict) else {}


def _nrseq_feature_enabled(config: dict[str, Any], feature_name: str) -> bool:
    if not module_enabled(config, "feature_assignment"):
        return False
    return bool(_nrseq_features_dict(config).get(feature_name, False))


def _resolve_nrseq_tec_mode(config: dict[str, Any]) -> str:
    tec_cfg = module(config, "feature_assignment").get("tec", {}) or {}
    raw = str(tec_cfg.get("mode", "auto")).strip().lower()
    if raw not in VALID_TEC_MODES:
        raise ValueError(
            f"Unsupported modules.feature_assignment.tec.mode '{raw}'; "
            "expected auto, transcriptome, or genome"
        )
    aligner = str(module(config, "alignment").get("tool") or "")
    is_bam_stage = _input_stage(config) == "aligned_bam"
    if raw == "auto":
        return "transcriptome" if (not is_bam_stage and aligner == "star") else "genome"
    return raw


def _nrseq_needs_star_transcriptome_bam(config: dict[str, Any]) -> bool:
    return (
        config.get("assay") == "nrseq"
        and _nrseq_feature_enabled(config, "tec")
        and _resolve_nrseq_tec_mode(config) == "transcriptome"
    )


def _nrseq_needs_rsem_transcript_bam(config: dict[str, Any]) -> bool:
    return _nrseq_needs_star_transcriptome_bam(config) and module_enabled(
        config, "rsem_quantification"
    )


def _three_prime_utr_settings(config: dict[str, Any]) -> dict[str, Any]:
    val = module(config, "feature_assignment").get("three_prime_utr", {})
    return val if isinstance(val, dict) else {}


def _three_prime_utr_mode(config: dict[str, Any]) -> str:
    return str(_three_prime_utr_settings(config).get("mode", "annotated")).strip().lower()


def _ezbakr_formats(config: dict[str, Any]) -> dict[str, bool]:
    ez = module(config, "ezbakr_tables")
    fmts = ez.get("formats", {}) if isinstance(ez.get("formats"), dict) else {}
    return {
        "arrow": bool(fmts.get("arrow", True)),
        "cB": bool(fmts.get("cB", True)),
        "cUP": bool(fmts.get("cUP", False)),
    }


def _track_format_setting(config: dict[str, Any]) -> str:
    return str(module(config, "mutation_tracks").get("format", "bigwig")).strip().lower()


def _normalization_mode_source(config: dict[str, Any]) -> str:
    mt_cfg = module(config, "mutation_tracks")
    if not module_enabled(config, "mutation_tracks") or not bool(
        mt_cfg.get("normalize", True)
    ):
        return "none"
    use_exons = bool(mt_cfg.get("use_exons_only", True))
    if use_exons and _nrseq_feature_enabled(config, "exons"):
        return "exons"
    if _nrseq_feature_enabled(config, "genes"):
        return "genes"
    if _nrseq_feature_enabled(config, "exons"):
        return "exons"
    return "none"


def _nrseq_needs_fc_genes(config: dict[str, Any]) -> bool:
    return _nrseq_feature_enabled(config, "genes") or (
        _normalization_mode_source(config) == "genes"
    )


def _nrseq_needs_fc_exons(config: dict[str, Any]) -> bool:
    return _nrseq_feature_enabled(config, "exons") or (
        _normalization_mode_source(config) == "exons"
    )


def required_tools(config: dict[str, Any], rows: list[dict[str, str]]) -> list[str]:
    tools: list[str] = []
    stage = _input_stage(config)

    if stage == "aligned_bam":
        tools.append("samtools")
    else:
        if module_enabled(config, "fastq_qc"):
            tools.append("fastqc")
        if _has_sra_samples(rows):
            tools.append("sra_tools")
        if module_enabled(config, "trimming"):
            tools.append(str(module(config, "trimming").get("tool") or ""))
        if (
            module_enabled(config, "inline_barcode_demultiplexing") and stage == "raw"
        ) or any(row.get("inline_barcodes") for row in rows):
            tools.append("cutadapt")
        if module_enabled(config, "umi_extraction") and stage != "umi_extracted":
            tools.append("umi_tools")
        if module_enabled(config, "alignment"):
            tools.extend(
                [str(module(config, "alignment").get("tool") or ""), "samtools"]
            )

    if module_enabled(config, "umi_deduplication"):
        tools.extend(["umi_tools", "samtools"])
    if any(
        module_enabled(config, name)
        for name in (
            "mark_duplicates",
            "bam_filter",
            "bam_qc",
            "anomaly_calling",
            "mutation_counts",
            "editing_tracks",
            "read_mutation_counts",
            "feature_assignment",
            "mutation_tracks",
            "oligo_counts",
        )
    ):
        tools.append("samtools")
    if any(
        module_enabled(config, name)
        for name in ("coverage", "crosslink_sites", "enrichment")
    ):
        tools.append("deeptools")
    if module_enabled(config, "multiqc"):
        tools.append("multiqc")
    if module_enabled(config, "gene_counts"):
        tools.append(str(module(config, "gene_counts").get("tool") or "featurecounts"))
    if config.get("assay") == "nrseq" and (
        _nrseq_needs_fc_genes(config)
        or _nrseq_needs_fc_exons(config)
        or _nrseq_feature_enabled(config, "transcripts")
        or _nrseq_feature_enabled(config, "exonic_bins")
        or _nrseq_feature_enabled(config, "three_prime_utr")
    ):
        tools.append("featurecounts")
    if (
        config.get("assay") == "nrseq"
        and _nrseq_feature_enabled(config, "three_prime_utr")
        and _three_prime_utr_mode(config) == "denovo"
    ):
        tools.append("bedtools")
    if module_enabled(config, "salmon_quantification"):
        tools.append("salmon")
    if module_enabled(config, "rsem_quantification"):
        tools.append("rsem")
    if module_enabled(config, "peak_calling"):
        tools.append(str(module(config, "peak_calling").get("tool") or "macs3"))
    if module_enabled(config, "frip") or module_enabled(config, "tss_enrichment"):
        tools.append("bedtools")
    return sorted({name for name in tools if name})


def load_samples(config: dict[str, Any]) -> tuple[list[dict[str, str]], list[str]]:
    project_root = Path(config["_ngsflow"]["project_root"])
    sample_path = project_path(str(config.get("samples") or ""), project_root)
    if not sample_path.exists():
        raise FileNotFoundError(f"Samples file does not exist: {sample_path}")
    with sample_path.open("r", encoding="utf-8", newline="") as handle:
        text = "".join(line for line in handle if not line.lstrip().startswith("#"))
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    fields = list(reader.fieldnames or [])
    rows = [
        {key: (value or "").strip() for key, value in row.items()}
        for row in reader
        if any((value or "").strip() for value in row.values())
    ]
    return rows, fields


def _load_validated_samples(config: dict[str, Any]) -> list[dict[str, str]]:
    project_root = Path(config["_ngsflow"]["project_root"])
    sample_path = project_path(str(config.get("samples") or ""), project_root)
    if not sample_path.exists():
        raise FileNotFoundError(f"Samples file does not exist: {sample_path}")
    assay = str(config.get("assay") or "")
    stage = _input_stage(config)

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
        for col in _required_columns_for_assay(assay, effective_stage)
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
        for col in (
            "fastq_1",
            "fastq_2",
            "bam",
            "layout",
            "sra_id",
            "sra_layout",
            "pool_id",
            "inline_barcodes",
            "input_sample_id",
            "library_type",
            "target",
        ):
            row.setdefault(col, "")
        if (
            assay in {"mutational_profiling", "nrseq"}
            and row["library_type"].lower() == "negative control"
        ):
            row["library_type"] = "negative_control"

    seen_units: set[str] = set()
    for row in rows:
        unit = _unit_key(row)
        if unit in seen_units:
            raise ValueError(
                f"Duplicate sample/unit combination in samples file: {unit}"
            )
        seen_units.add(unit)
    return rows


def _validate_tool_extras(config: dict[str, Any], errors: list[str]) -> None:
    active_tools = config.get("tools", {}) or {}
    for tool_name, profile in sorted(active_tools.items()):
        if tool_name not in MULTI_STAGE_TOOL_SECTIONS or not isinstance(profile, dict):
            continue
        allowed = MULTI_STAGE_TOOL_SECTIONS[tool_name]
        extra = profile.get("extra")
        if extra in (None, ""):
            continue
        if not isinstance(extra, dict):
            if str(extra).strip():
                errors.append(
                    f"tools/{tool_name}.yaml extra must be a stage mapping "
                    f"({', '.join(sorted(allowed))}), not a nonempty scalar"
                )
            continue
        unknown = sorted(set(extra).difference(allowed))
        if unknown:
            errors.append(
                f"tools/{tool_name}.yaml extra has unknown stage(s): "
                + ", ".join(unknown)
                + f" (allowed: {', '.join(sorted(allowed))})"
            )


def _validate_adapters(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    errors: list[str],
    warnings: list[str],
) -> None:
    if _input_stage(config) == "aligned_bam" or not module_enabled(config, "trimming"):
        return
    trimming = module(config, "trimming")
    tool = str(trimming.get("tool") or "")
    if tool not in TRIMMING_TOOLS:
        errors.append(f"Unsupported modules.trimming.tool: {tool}")
        return

    tool_params = (config.get("tools", {}) or {}).get(tool, {}).get("params", {}) or {}
    module_params = trimming.get("params", {}) or {}
    effective_params = {**tool_params, **module_params}
    poly_a = bool(effective_params.get("poly_a", False))
    if poly_a and tool != "cutadapt":
        errors.append(
            "modules.trimming.params.poly_a is supported only when modules.trimming.tool is cutadapt"
        )

    adapters = trimming.get("adapters", {}) or {}
    if bool(adapters.get("barcode_aware", False)) and tool != "cutadapt":
        errors.append(
            "modules.trimming.adapters.barcode_aware requires modules.trimming.tool: cutadapt"
        )

    mode = adapters.get("mode")
    if mode not in {"auto", "sequences", "none"}:
        errors.append("modules.trimming.adapters.mode must be auto, sequences, or none")
    elif mode == "auto" and tool != "fastp":
        errors.append(
            "Adapter auto-detection is supported only when modules.trimming.tool is fastp"
        )
    elif mode == "sequences":
        unit_layouts: set[str] = set()
        for row in samples:
            try:
                unit_layouts.add(_processed_unit_layout(config, samples, _unit_key(row)))
            except ValueError:
                continue
        needs_r1 = bool(unit_layouts.intersection({"paired", "single"})) or not unit_layouts
        needs_r2 = bool(unit_layouts.intersection({"paired", "single_r2"}))
        if needs_r1 and not adapters.get("read1"):
            errors.append(
                "Adapter mode sequences requires modules.trimming.adapters.read1"
            )
        if needs_r2 and not adapters.get("read2"):
            errors.append(
                "Paired-end or single_r2 adapter mode sequences requires modules.trimming.adapters.read2"
            )
    elif mode == "none" and not poly_a:
        warnings.append(
            "Trimming is enabled without adapter removal (adapters.mode: none)"
        )

    conflicts = sorted(ADAPTER_TOOL_KEYS.get(tool, set()).intersection(tool_params))
    if conflicts:
        errors.append(
            f"Adapter settings belong in modules.trimming.adapters; remove from tools/{tool}.yaml: "
            + ", ".join(conflicts)
        )


def _validate_umi_settings(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    raw_layouts: set[str],
    errors: list[str],
    warnings: list[str],
) -> None:
    stage = _input_stage(config)
    allowed_stages = (
        {"raw", "demultiplexed", "umi_extracted", "aligned_bam"}
        if config.get("assay") == "nrseq"
        else {"raw", "demultiplexed", "umi_extracted"}
    )
    if stage not in allowed_stages:
        errors.append(
            "preprocessing.input_stage must be "
            + ", ".join(sorted(allowed_stages))
        )
    if stage in {"umi_extracted", "aligned_bam"} and module_enabled(config, "umi_extraction"):
        warnings.append(
            f"UMI extraction is bypassed for preprocessing.input_stage: {stage}"
        )
    if module_enabled(config, "mark_duplicates") and module_enabled(config, "umi_deduplication"):
        errors.append(
            "modules.mark_duplicates and modules.umi_deduplication are mutually exclusive"
        )
    if (
        module_enabled(config, "umi_deduplication")
        and stage not in {"umi_extracted", "aligned_bam"}
        and not module_enabled(config, "umi_extraction")
    ):
        errors.append(
            "UMI deduplication requires UMI extraction unless preprocessing.input_stage is umi_extracted or aligned_bam"
        )

    umi = module(config, "umi_extraction")
    if stage != "aligned_bam" and module_enabled(config, "umi_extraction"):
        method = str(umi.get("method", "string"))
        if method not in {"string", "regex"}:
            errors.append("modules.umi_extraction.method must be string or regex")
        configured = 0
        locations: set[str] = set()
        for read in ("read1", "read2"):
            settings = umi.get(read, {}) or {}
            if not isinstance(settings, dict):
                errors.append(f"modules.umi_extraction.{read} must be a mapping")
                continue
            pattern = str(settings.get("pattern") or "")
            if pattern:
                configured += 1
                if method == "string" and not re.fullmatch(r"[NCX]+", pattern):
                    errors.append(
                        f"modules.umi_extraction.{read}.pattern must contain only N, C, or X for string extraction"
                    )
                if method == "regex":
                    try:
                        compiled = re.compile(pattern)
                        if not any(
                            name.startswith("umi_") for name in compiled.groupindex
                        ):
                            errors.append(
                                f"modules.umi_extraction.{read}.pattern requires a named "
                                "UMI group such as (?P<umi_1>...)"
                            )
                    except re.error as exc:
                        errors.append(f"Invalid UMI regex for {read}: {exc}")
                location = str(settings.get("location", "5prime"))
                locations.add(location)
                if location not in {"5prime", "3prime"}:
                    errors.append(
                        f"modules.umi_extraction.{read}.location must be 5prime or 3prime"
                    )
            role = str(settings.get("role", "biological"))
            if role not in {"biological", "umi_only"}:
                errors.append(
                    f"modules.umi_extraction.{read}.role must be biological or umi_only"
                )
        if configured == 0:
            errors.append(
                "modules.umi_extraction requires a read1 and/or read2 pattern"
            )
        if method == "string" and len(locations) > 1:
            errors.append(
                "String UMI extraction requires all configured UMIs at the same read end"
            )
        r1_settings = umi.get("read1", {}) or {}
        r2_settings = umi.get("read2", {}) or {}
        r1_role = (
            str(r1_settings.get("role", "biological"))
            if isinstance(r1_settings, dict)
            else "biological"
        )
        r2_role = (
            str(r2_settings.get("role", "biological"))
            if isinstance(r2_settings, dict)
            else "biological"
        )
        if r1_role == "umi_only" and r2_role == "umi_only":
            errors.append("read1 and read2 cannot both have role: umi_only")
        if r1_role == "umi_only" and not (
            isinstance(r1_settings, dict) and r1_settings.get("pattern")
        ):
            errors.append(
                "An UMI-only R1 requires modules.umi_extraction.read1.pattern"
            )
        if r2_role == "umi_only" and not (
            isinstance(r2_settings, dict) and r2_settings.get("pattern")
        ):
            errors.append(
                "An UMI-only R2 requires modules.umi_extraction.read2.pattern"
            )
        if stage != "umi_extracted":
            r2_has_pattern = bool(
                isinstance(r2_settings, dict) and r2_settings.get("pattern")
            )
            if (
                r2_has_pattern or r1_role == "umi_only" or r2_role == "umi_only"
            ) and raw_layouts == {"single"}:
                errors.append(
                    "UMI extraction from R2 or with a umi_only mate requires paired-end raw inputs"
                )

    if module_enabled(config, "umi_deduplication"):
        dedup = module(config, "umi_deduplication")
        if str(dedup.get("method", "directional")) not in {
            "unique",
            "percentile",
            "cluster",
            "adjacency",
            "directional",
        }:
            errors.append("Unsupported modules.umi_deduplication.method")
        if dedup.get("strand_aware", True) is not True:
            errors.append(
                "modules.umi_deduplication.strand_aware must be true; "
                "UMI-tools deduplication is strand-aware and does not provide an unstranded mode"
            )
        try:
            if int(dedup.get("edit_distance", 1)) < 0:
                raise ValueError
        except (TypeError, ValueError):
            errors.append("modules.umi_deduplication.edit_distance must be >= 0")
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9]", str(dedup.get("umi_tag", "RX"))):
            errors.append(
                "modules.umi_deduplication.umi_tag must be a two-character SAM tag"
            )
        try:
            _validate_qname_regex(
                str(dedup.get("qname_regex") or r"_(?P<umi>[ACGTN]+)$")
            )
        except (ValueError, re.error) as exc:
            errors.append(str(exc))


def _validate_anomaly_calling(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    valid_library_types_seen: bool,
    errors: list[str],
) -> None:
    if not module_enabled(config, "anomaly_calling"):
        return

    ac = module(config, "anomaly_calling")
    reference = config.get("reference", {}) or {}
    mode = str(ac.get("mode", "auto")).strip().lower()
    if mode not in ANOMALY_MODES:
        errors.append(
            "modules.anomaly_calling.mode must be auto, controls, controls_only, treated, or all_samples"
        )
        selected: list[str] = []
    elif valid_library_types_seen:
        try:
            selected, _ = _anomaly_calling_selection(config, samples)
        except ValueError as exc:
            errors.append(str(exc))
            selected = []
        else:
            if not selected and mode != "controls_only":
                if mode == "controls":
                    errors.append(
                        "modules.anomaly_calling.mode is 'controls', but no negative_control samples are present"
                    )
                else:
                    errors.append(
                        f"modules.anomaly_calling (mode={mode}) selected zero BAMs"
                    )
    else:
        selected = []

    if (mode != "controls_only" or bool(selected)) and not reference.get("fasta"):
        errors.append("reference.fasta is required by modules.anomaly_calling")

    for key, min_val in (
        ("min_base_quality", 0),
        ("min_depth", 1),
        ("min_alt", 1),
    ):
        try:
            if int(ac.get(key, min_val)) < min_val:
                raise ValueError
        except (TypeError, ValueError):
            errors.append(
                f"modules.anomaly_calling.{key} must be an integer >= {min_val}"
            )
    for key, default_f in (("min_freq", 0.25), ("target_min_freq", 0.90)):
        try:
            val = float(ac.get(key, default_f))
            if not (0.0 < val <= 1.0):
                raise ValueError
        except (TypeError, ValueError):
            errors.append(f"modules.anomaly_calling.{key} must be in (0, 1]")
    try:
        err_r = float(ac.get("err_rate", 0.002))
        if not (0.0 < err_r < 1.0):
            raise ValueError
    except (TypeError, ValueError):
        errors.append("modules.anomaly_calling.err_rate must be in (0, 1)")
    try:
        p_cut = float(ac.get("p_cutoff", 1e-4))
        if not (0.0 < p_cut <= 1.0):
            raise ValueError
    except (TypeError, ValueError):
        errors.append("modules.anomaly_calling.p_cutoff must be in (0, 1]")

    no_ctl = ac.get("no_control")
    if isinstance(no_ctl, dict) and no_ctl:
        try:
            if int(no_ctl.get("min_depth", 20)) < 1:
                raise ValueError
        except (TypeError, ValueError):
            errors.append("modules.anomaly_calling.no_control.min_depth must be >= 1")
        try:
            nc_freq = float(no_ctl.get("min_freq", 0.35))
            if not (0.0 < nc_freq <= 1.0):
                raise ValueError
        except (TypeError, ValueError):
            errors.append("modules.anomaly_calling.no_control.min_freq must be in (0, 1]")
        try:
            nc_err = float(no_ctl.get("err_rate", 0.10))
            if not (0.0 < nc_err < 1.0):
                raise ValueError
        except (TypeError, ValueError):
            errors.append("modules.anomaly_calling.no_control.err_rate must be in (0, 1)")
        strat = str(no_ctl.get("sample_strategy", "depth")).strip().lower()
        if strat not in {"depth", "random"}:
            errors.append(
                "modules.anomaly_calling.no_control.sample_strategy must be depth or random"
            )
        try:
            max_s = int(no_ctl.get("max_samples", -1))
            if max_s == 0 or max_s < -1:
                raise ValueError
        except (TypeError, ValueError):
            errors.append(
                "modules.anomaly_calling.no_control.max_samples must be -1 or >= 1"
            )
        explicit_s = no_ctl.get("samples") or []
        if explicit_s:
            known = set(_sample_ids(samples))
            unknown = [str(s) for s in explicit_s if str(s) not in known]
            if unknown:
                errors.append(
                    "modules.anomaly_calling.no_control.samples references unknown sample(s): "
                    + ", ".join(unknown)
                )


def _check_star_md_tag(
    config: dict[str, Any], module_label: str, errors: list[str]
) -> None:
    if _input_stage(config) == "aligned_bam":
        return
    aligner = str(module(config, "alignment").get("tool") or "")
    if aligner != "star":
        return
    active_tools = config.get("tools", {}) or {}
    star_profile = active_tools.get("star", {}).get("params", {}) or {}
    base_align = dict(star_profile.get("align", star_profile) or {})
    mod_align = module(config, "alignment").get("params", {}) or {}
    if isinstance(mod_align.get("align"), dict):
        mod_align = mod_align.get("align", {}) or {}
    base_align.update(mod_align)
    sam_attrs = str(base_align.get("outSAMattributes", "NH HI AS NM MD")).split()
    if "MD" not in sam_attrs:
        errors.append(
            f"STAR outSAMattributes must include 'MD' when {module_label} is enabled"
        )


def _validate_inline_barcodes_common(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    errors: list[str],
    warnings: list[str],
    require_ip_barcode_when_preprocessed: bool = False,
) -> None:
    stage = _input_stage(config)
    if stage == "aligned_bam":
        return

    if stage != "raw" and module_enabled(config, "inline_barcode_demultiplexing"):
        warnings.append(
            f"Inline-barcode demultiplexing is bypassed for preprocessing.input_stage: {stage}"
        )

    demux = module(config, "inline_barcode_demultiplexing")
    if module_enabled(config, "inline_barcode_demultiplexing"):
        if str(demux.get("read", "R1")) not in {"R1", "R2"}:
            errors.append("modules.inline_barcode_demultiplexing.read must be R1 or R2")
        if str(demux.get("end", "5prime")) not in {"5prime", "3prime"}:
            errors.append(
                "modules.inline_barcode_demultiplexing.end must be 5prime or 3prime"
            )
        try:
            if int(demux.get("max_mismatches", 0)) < 0:
                raise ValueError
        except (TypeError, ValueError):
            errors.append(
                "modules.inline_barcode_demultiplexing.max_mismatches must be >= 0"
            )

    demux_enabled = module_enabled(config, "inline_barcode_demultiplexing")
    barcode_aware_trim = bool(
        (module(config, "trimming").get("adapters") or {}).get("barcode_aware", False)
    )
    demux_runs = stage == "raw" and demux_enabled
    pools: dict[str, list[dict[str, str]]] = {}
    barcode_name_owners: dict[tuple[str, str], str] = {}
    barcode_sequence_owners: dict[tuple[str, str], tuple[str, str]] = {}
    parsed_by_unit: dict[str, list[tuple[str, str]]] = {}

    for row in samples:
        unit = _unit_key(row)
        pool = row.get("pool_id", "")
        try:
            barcodes = _parse_inline_barcodes(row.get("inline_barcodes", ""))
        except ValueError as exc:
            errors.append(f"Sample unit {unit}: {exc}")
            barcodes = []
        parsed_by_unit[unit] = barcodes

        if demux_runs and barcodes and not pool:
            errors.append(f"Sample unit {unit} has inline barcodes but no pool_id")
        if not demux_runs:
            if len(barcodes) > 1:
                errors.append(
                    f"Preprocessed unit {unit} must specify at most one Name=SEQUENCE in inline_barcodes"
                )
            elif (
                require_ip_barcode_when_preprocessed
                and (demux_enabled or barcode_aware_trim)
                and row.get("library_type") == "ip"
                and len(barcodes) != 1
            ):
                errors.append(
                    f"Preprocessed IP unit {unit} requires one known Name=SEQUENCE in inline_barcodes"
                )

        if pool:
            pools.setdefault(pool, []).append(row)
            for name, sequence in barcodes:
                owner_key = (pool, name)
                if (
                    owner_key in barcode_name_owners
                    and barcode_name_owners[owner_key] != unit
                ):
                    errors.append(
                        f"Inline barcode {name} is assigned to multiple units in pool {pool}"
                    )
                barcode_name_owners[owner_key] = unit
                sequence_key = (pool, sequence)
                previous = barcode_sequence_owners.get(sequence_key)
                assignment = (name, unit)
                if previous is not None and previous != assignment:
                    errors.append(
                        f"Inline barcode sequence {sequence} has multiple assignments in pool {pool}: "
                        f"{previous[0]} ({previous[1]}) and {name} ({unit})"
                    )
                barcode_sequence_owners[sequence_key] = assignment

    for sample, sample_rows in _units_by_sample(samples).items():
        has_bc = [bool(parsed_by_unit.get(_unit_key(r))) for r in sample_rows]
        if len(set(has_bc)) > 1:
            errors.append(
                f"Sample {sample} mixes barcoded and unbarcoded units; "
                "every unit of a barcoded sample must specify inline_barcodes"
            )

    for pool, rows in pools.items():
        signatures = {
            (
                row.get("fastq_1", ""),
                row.get("fastq_2", ""),
                row.get("sra_id", ""),
                row.get("sra_layout", ""),
            )
            for row in rows
        }
        if len(signatures) != 1:
            errors.append(f"Rows in pool {pool} must repeat identical FASTQ/SRA inputs")
        if len(rows) > 1 and demux_runs:
            if any(not row.get("inline_barcodes") for row in rows):
                errors.append(
                    f"Every row in shared pool {pool} requires inline_barcodes"
                )


def _validate_mutational_profiling(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    errors: list[str],
    warnings: list[str],
) -> None:
    if config.get("assay") != "mutational_profiling":
        return

    raw_layouts: set[str] = set()
    for sample in _sample_ids(samples):
        try:
            raw_layouts.add(_sample_layout(samples, sample))
        except ValueError:
            continue

    _validate_umi_settings(config, samples, raw_layouts, errors, warnings)

    for row in samples:
        if row.get("sra_id") and not row.get("fastq_1"):
            if row.get("sra_layout") not in {"single", "paired"}:
                errors.append(
                    f"Mutational profiling SRA sample unit {_unit_key(row)} requires explicit sra_layout (single or paired)"
                )

    valid_library_types_seen = True
    for sample in _sample_ids(samples):
        try:
            _processed_sample_layout(config, samples, sample)
        except ValueError as exc:
            errors.append(str(exc))
        for key in ("condition", "replicate", "strandedness", "library_type", "target"):
            try:
                _sample_metadata(samples, sample, key)
            except ValueError as exc:
                errors.append(str(exc))
                if key == "library_type":
                    valid_library_types_seen = False
        try:
            lib_type = _normalize_mutprof_library_type(
                _sample_metadata(samples, sample, "library_type")
            )
            if lib_type not in VALID_LIBRARY_TYPES:
                errors.append(
                    f"Sample {sample} has invalid library_type '{lib_type}' "
                    "(expected treated or negative_control)"
                )
                valid_library_types_seen = False
        except ValueError:
            valid_library_types_seen = False

    reference = config.get("reference", {}) or {}

    if module_enabled(config, "editing_tracks") and not module_enabled(config, "mutation_counts"):
        errors.append("modules.editing_tracks requires modules.mutation_counts to be enabled")

    if module_enabled(config, "mutation_counts"):
        mc = module(config, "mutation_counts")
        try:
            _parse_configured_mut_types(config)
        except ValueError as exc:
            errors.append(str(exc))
        for key, min_val in (
            ("min_base_quality", 0),
            ("min_end_distance", 0),
            ("min_depth", 1),
        ):
            try:
                if int(mc.get(key, min_val)) < min_val:
                    raise ValueError
            except (TypeError, ValueError):
                errors.append(
                    f"modules.mutation_counts.{key} must be an integer >= {min_val}"
                )
        try:
            int(mc.get("indel_flank", 3))
        except (TypeError, ValueError):
            errors.append("modules.mutation_counts.indel_flank must be an integer")

        _check_star_md_tag(config, "modules.mutation_counts", errors)

    _validate_anomaly_calling(config, samples, valid_library_types_seen, errors)

    if module_enabled(config, "editing_tracks"):
        et = module(config, "editing_tracks")
        if not reference.get("fasta"):
            errors.append("reference.fasta is required by modules.editing_tracks")
        for key, min_val in (("min_depth", 1), ("min_edit_count", 0)):
            try:
                if int(et.get(key, min_val)) < min_val:
                    raise ValueError
            except (TypeError, ValueError):
                errors.append(
                    f"modules.editing_tracks.{key} must be an integer >= {min_val}"
                )


def _validate_nrseq(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    errors: list[str],
    warnings: list[str],
) -> None:
    if config.get("assay") != "nrseq":
        return

    stage = _input_stage(config)
    raw_layouts: set[str] = set()
    for sample in _sample_ids(samples):
        try:
            raw_layouts.add(_sample_layout(samples, sample))
        except ValueError:
            continue

    _validate_umi_settings(config, samples, raw_layouts, errors, warnings)
    if (
        module_enabled(config, "inline_barcode_demultiplexing")
        or any(row.get("inline_barcodes") for row in samples)
    ):
        _validate_inline_barcodes_common(
            config,
            samples,
            errors,
            warnings,
            require_ip_barcode_when_preprocessed=False,
        )

    if stage == "aligned_bam":
        if module_enabled(config, "alignment"):
            errors.append(
                "modules.alignment.enabled must be false when preprocessing.input_stage is aligned_bam"
            )
        bypassed = [
            name
            for name in (
                "fastq_qc",
                "trimming",
                "inline_barcode_demultiplexing",
                "umi_extraction",
            )
            if module_enabled(config, name)
        ]
        if bypassed:
            warnings.append(
                "FASTQ preprocessing modules are bypassed when preprocessing.input_stage is aligned_bam: "
                + ", ".join(bypassed)
            )
        if module_enabled(config, "salmon_quantification") or module_enabled(
            config, "rsem_quantification"
        ):
            errors.append(
                "Transcriptome quantification (Salmon/RSEM) requires FASTQ alignment and cannot be used with preprocessing.input_stage: aligned_bam"
            )
        for row in samples:
            sample = row.get("sample_id", "<unknown>")
            bam_val = row.get("bam", "")
            if bam_val and not _cfg_project_path(config, bam_val).exists():
                warnings.append(f"BAM path does not exist yet: {bam_val}")
            layout_val = row.get("layout", "")
            if layout_val and layout_val not in {"single", "paired"}:
                errors.append(
                    f"Sample {sample} has invalid layout '{layout_val}' (expected single or paired)"
                )
    else:
        for row in samples:
            if row.get("sra_id") and not row.get("fastq_1"):
                if row.get("sra_layout") not in {"single", "paired"}:
                    errors.append(
                        f"NR-seq SRA sample unit {_unit_key(row)} requires explicit sra_layout (single or paired)"
                    )
        aligner = str(module(config, "alignment").get("tool") or "")
        if aligner == "hisat3n":
            try:
                _hisat3n_base_change(config)
            except ValueError as exc:
                errors.append(str(exc))

    valid_library_types_seen = True
    for sample in _sample_ids(samples):
        try:
            _processed_sample_layout(config, samples, sample)
        except ValueError as exc:
            errors.append(str(exc))
        for key in ("condition", "replicate", "strandedness", "library_type"):
            try:
                _sample_metadata(samples, sample, key)
            except ValueError as exc:
                errors.append(str(exc))
                if key == "library_type":
                    valid_library_types_seen = False
        try:
            lib_type = _normalize_mutprof_library_type(
                _sample_metadata(samples, sample, "library_type")
            )
            if lib_type not in VALID_LIBRARY_TYPES:
                errors.append(
                    f"Sample {sample} has invalid library_type '{lib_type}' "
                    "(expected treated or negative_control)"
                )
                valid_library_types_seen = False
        except ValueError:
            valid_library_types_seen = False

    _validate_anomaly_calling(config, samples, valid_library_types_seen, errors)

    reference = config.get("reference", {}) or {}
    active_tools = config.get("tools", {}) or {}

    if module_enabled(config, "feature_assignment"):
        unknown_feats = sorted(
            set(_nrseq_features_dict(config)).difference(VALID_NRSEQ_FEATURES)
        )
        if unknown_feats:
            errors.append(
                "Unsupported modules.feature_assignment.features key(s): "
                + ", ".join(unknown_feats)
                + f" (allowed: {', '.join(sorted(VALID_NRSEQ_FEATURES))})"
            )

        tec_mode = "genome"
        if _nrseq_feature_enabled(config, "tec"):
            try:
                tec_mode = _resolve_nrseq_tec_mode(config)
            except ValueError as exc:
                errors.append(str(exc))
            else:
                aligner = str(module(config, "alignment").get("tool") or "")
                if tec_mode == "transcriptome" and (
                    stage == "aligned_bam" or aligner != "star"
                ):
                    errors.append(
                        "modules.feature_assignment.tec.mode: transcriptome requires STAR FASTQ alignment; "
                        "use auto or genome for HISAT-3N or aligned_bam runs"
                    )
                if _nrseq_needs_rsem_transcript_bam(config):
                    rsem_q = (
                        (active_tools.get("rsem", {}).get("params", {}) or {}).get(
                            "quant", {}
                        )
                        or {}
                    )
                    if bool(rsem_q.get("no_bam_output", False)):
                        errors.append(
                            "tools/rsem.yaml params.quant.no_bam_output must be false when RSEM supplies transcriptome BAMs for NR-seq TEC assignment"
                        )
            try:
                if int(
                    (module(config, "feature_assignment").get("tec") or {}).get(
                        "end_overhang", 2
                    )
                ) < 0:
                    raise ValueError
            except (TypeError, ValueError):
                errors.append(
                    "modules.feature_assignment.tec.end_overhang must be an integer >= 0"
                )

        junc_annot_only = _nrseq_feature_enabled(config, "junctions") and bool(
            (module(config, "feature_assignment").get("junctions") or {}).get(
                "annotated_only", False
            )
        )
        needs_gtf = (
            _nrseq_needs_fc_genes(config)
            or _nrseq_needs_fc_exons(config)
            or _nrseq_feature_enabled(config, "transcripts")
            or _nrseq_feature_enabled(config, "exonic_bins")
            or _nrseq_feature_enabled(config, "three_prime_utr")
            or (_nrseq_feature_enabled(config, "tec") and tec_mode == "genome")
            or junc_annot_only
        )
        if needs_gtf and not reference.get("gtf"):
            errors.append(
                "reference.gtf is required by enabled NR-seq feature_assignment / normalization modules"
            )

        if _nrseq_feature_enabled(config, "three_prime_utr"):
            utr_mode = _three_prime_utr_mode(config)
            if utr_mode not in VALID_3UTR_MODES:
                errors.append(
                    "modules.feature_assignment.three_prime_utr.mode must be annotated or denovo"
                )
            for sample in _sample_ids(samples):
                try:
                    if _sample_strandedness(samples, sample) == "unstranded":
                        errors.append(
                            f"Sample {sample} is unstranded, but modules.feature_assignment.features.three_prime_utr "
                            "requires forward or reverse strandedness"
                        )
                except ValueError:
                    continue
            if utr_mode == "denovo":
                if not reference.get("fasta"):
                    errors.append(
                        "reference.fasta is required when modules.feature_assignment.three_prime_utr.mode is denovo"
                    )
                utr_cfg = _three_prime_utr_settings(config)
                for key, min_v in (
                    ("coverage_cutoff", 1),
                    ("cluster_distance_bp", 0),
                    ("gene_extension_bp", 0),
                ):
                    try:
                        if int(utr_cfg.get(key, min_v)) < min_v:
                            raise ValueError
                    except (TypeError, ValueError):
                        errors.append(
                            f"modules.feature_assignment.three_prime_utr.{key} must be an integer >= {min_v}"
                        )

    if module_enabled(config, "read_mutation_counts"):
        mc = module(config, "read_mutation_counts")
        try:
            _parse_configured_mut_types(config, "read_mutation_counts")
        except ValueError as exc:
            errors.append(str(exc))
        for key, min_val in (("min_base_quality", 0), ("min_end_distance", 0)):
            try:
                if int(mc.get(key, min_val)) < min_val:
                    raise ValueError
            except (TypeError, ValueError):
                errors.append(
                    f"modules.read_mutation_counts.{key} must be an integer >= {min_val}"
                )
        try:
            int(mc.get("indel_flank", 3))
        except (TypeError, ValueError):
            errors.append("modules.read_mutation_counts.indel_flank must be an integer")
        overlap = str(mc.get("overlap_resolution", "quality_first")).strip().lower()
        if overlap not in VALID_OVERLAP_MODES:
            errors.append(
                "modules.read_mutation_counts.overlap_resolution must be quality_first or prefer_mutant"
            )
        _check_star_md_tag(config, "modules.read_mutation_counts", errors)

    if module_enabled(config, "ezbakr_tables"):
        if not module_enabled(config, "read_mutation_counts"):
            errors.append(
                "modules.ezbakr_tables requires modules.read_mutation_counts to be enabled"
            )
        if not any(_ezbakr_formats(config).values()):
            errors.append(
                "modules.ezbakr_tables is enabled, but none of formats.{arrow, cB, cUP} are true"
            )

    if module_enabled(config, "site_mutation_counts"):
        if not module_enabled(config, "read_mutation_counts"):
            errors.append(
                "modules.site_mutation_counts requires modules.read_mutation_counts to be enabled"
            )
        sc = module(config, "site_mutation_counts")
        try:
            min_c = int(sc.get("min_coverage", 10))
            max_c = int(sc.get("max_coverage", 1000000))
            if min_c < 1 or max_c < min_c:
                raise ValueError
        except (TypeError, ValueError):
            errors.append(
                "modules.site_mutation_counts requires integer 1 <= min_coverage <= max_coverage"
            )

    if module_enabled(config, "mutation_tracks"):
        if not module_enabled(config, "read_mutation_counts"):
            errors.append(
                "modules.mutation_tracks requires modules.read_mutation_counts to be enabled"
            )
        fmt = _track_format_setting(config)
        if fmt not in VALID_TRACK_FORMATS:
            errors.append(
                "modules.mutation_tracks.format must be bigwig, tdf, or both"
            )
        if bool(module(config, "mutation_tracks").get("normalize", True)) and (
            _normalization_mode_source(config) == "none"
        ):
            warnings.append(
                "modules.mutation_tracks.normalize is true, but neither exons nor genes feature assignment is enabled; "
                "tracks will use unscaled (1.0) factors"
            )

    if not (
        module_enabled(config, "ezbakr_tables")
        or module_enabled(config, "site_mutation_counts")
        or module_enabled(config, "mutation_tracks")
    ):
        errors.append(
            "NR-seq runs must enable at least one output module: ezbakr_tables, site_mutation_counts, or mutation_tracks"
        )


def _validate_eclip(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    errors: list[str],
    warnings: list[str],
) -> None:
    if config.get("assay") != "eclip":
        return

    _validate_inline_barcodes_common(
        config,
        samples,
        errors,
        warnings,
        require_ip_barcode_when_preprocessed=True,
    )

    for row in samples:
        if row.get("sra_id") and not row.get("fastq_1"):
            if row.get("sra_layout") not in {"single", "paired"}:
                errors.append(
                    f"eCLIP SRA sample unit {_unit_key(row)} requires explicit sra_layout (single or paired)"
                )

    raw_layouts: set[str] = set()
    for sample in _sample_ids(samples):
        try:
            raw_layouts.add(_sample_layout(samples, sample))
        except ValueError:
            continue
    if len(raw_layouts) > 1:
        errors.append("eCLIP runs must use one raw FASTQ layout")

    _validate_umi_settings(config, samples, raw_layouts, errors, warnings)

    for sample in _sample_ids(samples):
        try:
            _processed_sample_layout(config, samples, sample)
        except ValueError as exc:
            errors.append(str(exc))
        for key in (
            "condition",
            "replicate",
            "library_type",
            "target",
            "input_sample_id",
        ):
            try:
                _sample_metadata(samples, sample, key)
            except ValueError as exc:
                errors.append(str(exc))

    known = set(_sample_ids(samples))
    for sample in _sample_ids(samples):
        try:
            library_type = _sample_metadata(samples, sample, "library_type")
            control = _sample_metadata(samples, sample, "input_sample_id")
        except ValueError:
            continue
        if library_type not in {"ip", "sm_input", "tag_control"}:
            errors.append(f"Sample {sample} has invalid library_type '{library_type}'")
            continue
        if library_type != "ip" and control:
            errors.append(f"Only IP samples may set input_sample_id: {sample}")
        if library_type == "ip" and not control and module_enabled(config, "enrichment"):
            warnings.append(
                f"IP sample {sample} has no SMInput link; enrichment will be skipped"
            )
        if not control:
            continue
        if control == sample:
            errors.append(f"IP sample {sample} cannot use itself as input")
        elif control not in known:
            errors.append(
                f"IP sample {sample} references unknown input sample {control}"
            )
        else:
            try:
                if _sample_metadata(samples, control, "library_type") != "sm_input":
                    errors.append(
                        f"IP sample {sample} input_sample_id must reference an sm_input"
                    )
                for key in ("condition", "replicate"):
                    if _sample_metadata(samples, sample, key) != _sample_metadata(
                        samples, control, key
                    ):
                        warnings.append(
                            f"IP sample {sample} and SMInput {control} have different {key}; honoring explicit link"
                        )
            except ValueError as exc:
                errors.append(str(exc))

    for module_name in ("coverage", "crosslink_sites", "enrichment"):
        if not module_enabled(config, module_name):
            continue
        settings = module(config, module_name)
        if str(settings.get("read", "any")) not in {"R1", "R2", "any"}:
            errors.append(f"modules.{module_name}.read must be R1, R2, or any")
        if str(settings.get("strand", "alignment")) not in {"alignment", "reverse"}:
            errors.append(f"modules.{module_name}.strand must be alignment or reverse")
    if module_enabled(config, "coverage"):
        if module(config, "coverage").get("strand_mode") != "separate":
            errors.append("eCLIP modules.coverage requires strand_mode: separate")
        if _coverage_normalization_mode(config) not in {"CPM", "None"}:
            errors.append(
                "eCLIP modules.coverage supports normalize_using: CPM or None"
            )
    if module_enabled(config, "crosslink_sites") and str(
        module(config, "crosslink_sites").get("end", "5prime")
    ) not in {"5prime", "3prime"}:
        errors.append("modules.crosslink_sites.end must be 5prime or 3prime")


def _validate_oligo_counts(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    errors: list[str],
    warnings: list[str],
) -> None:
    if not module_enabled(config, "oligo_counts"):
        return

    if config.get("assay") != "generic":
        errors.append(
            "modules.oligo_counts is currently supported only for assay: generic"
        )

    if module_enabled(config, "bam_filter"):
        warnings.append(
            "modules.oligo_counts reads bam/raw/{sample}.bam directly to evaluate paired mates jointly; "
            "modules.bam_filter settings do not filter oligo_counts"
        )

    oc = module(config, "oligo_counts")
    mode = str(oc.get("mode") or "contig").strip().lower()
    if mode not in {"contig", "fragment_span"}:
        errors.append("modules.oligo_counts.mode must be contig or fragment_span")
    elif mode == "fragment_span":
        for sample in _sample_ids(samples):
            try:
                if _processed_sample_layout(config, samples, sample) != "paired":
                    errors.append(
                        f"Sample {sample} is single-end after preprocessing, but "
                        "modules.oligo_counts.mode: fragment_span requires paired-end alignments"
                    )
            except ValueError:
                continue

    strand_mode = str(oc.get("strand_mode") or "unstranded").strip().lower()
    if strand_mode not in {"unstranded", "forward", "reverse"}:
        errors.append(
            "modules.oligo_counts.strand_mode must be unstranded, forward, or reverse"
        )

    min_mapq = oc.get("min_mapq")
    if min_mapq not in (None, ""):
        try:
            iv = int(min_mapq)
            if iv < 0:
                raise ValueError
            aligner = str(module(config, "alignment").get("tool") or "")
            if (
                _input_stage(config) != "aligned_bam"
                and iv > 60
                and aligner in ALIGNMENT_TOOLS
                and aligner != "star"
            ):
                errors.append(
                    f"modules.oligo_counts.min_mapq={min_mapq} exceeds the MAPQ range of "
                    f"aligner '{aligner}' (MAPQ 255 is STAR-specific)"
                )
        except (TypeError, ValueError):
            errors.append("modules.oligo_counts.min_mapq must be an integer >= 0")

    min_aligned = oc.get("min_aligned_length")
    if min_aligned not in (None, ""):
        try:
            if int(min_aligned) < 1:
                raise ValueError
        except (TypeError, ValueError):
            errors.append(
                "modules.oligo_counts.min_aligned_length must be an integer >= 1"
            )

    max_nm = oc.get("max_edit_distance")
    if max_nm not in (None, ""):
        try:
            if int(max_nm) < 0:
                raise ValueError
        except (TypeError, ValueError):
            errors.append(
                "modules.oligo_counts.max_edit_distance must be an integer >= 0"
            )

    min_flen_val: int | None = None
    max_flen_val: int | None = None
    min_flen = oc.get("min_fragment_length")
    if min_flen not in (None, ""):
        try:
            min_flen_val = int(min_flen)
            if min_flen_val < 1:
                min_flen_val = None
                raise ValueError
        except (TypeError, ValueError):
            errors.append(
                "modules.oligo_counts.min_fragment_length must be an integer >= 1"
            )

    max_flen = oc.get("max_fragment_length")
    if max_flen not in (None, ""):
        try:
            max_flen_val = int(max_flen)
            if max_flen_val < 1:
                max_flen_val = None
                raise ValueError
        except (TypeError, ValueError):
            errors.append(
                "modules.oligo_counts.max_fragment_length must be an integer >= 1"
            )

    if (
        min_flen_val is not None
        and max_flen_val is not None
        and min_flen_val > max_flen_val
    ):
        errors.append(
            "modules.oligo_counts.min_fragment_length must be <= max_fragment_length"
        )

    umi_raw = oc.get("umi", {})
    if umi_raw not in (None, "") and not isinstance(umi_raw, dict):
        errors.append("modules.oligo_counts.umi must be a mapping")
    else:
        umi = umi_raw if isinstance(umi_raw, dict) else {}
        if bool(umi.get("enabled", False)):
            if module_enabled(config, "umi_deduplication"):
                errors.append(
                    "modules.umi_deduplication and modules.oligo_counts.umi are mutually exclusive"
                )
            if module_enabled(config, "mark_duplicates"):
                errors.append(
                    "modules.mark_duplicates and modules.oligo_counts.umi are mutually exclusive"
                )
            if (
                _input_stage(config) not in {"umi_extracted", "aligned_bam"}
                and not module_enabled(config, "umi_extraction")
            ):
                errors.append(
                    "modules.oligo_counts.umi requires UMI extraction unless preprocessing.input_stage is umi_extracted"
                )
            method = str(umi.get("method") or "directional").strip().lower()
            if method not in {"directional", "unique"}:
                errors.append(
                    "modules.oligo_counts.umi.method must be directional or unique"
                )
            try:
                if int(umi.get("edit_distance", 1)) < 0:
                    raise ValueError
            except (TypeError, ValueError):
                errors.append(
                    "modules.oligo_counts.umi.edit_distance must be an integer >= 0"
                )
            try:
                _validate_qname_regex(
                    str(umi.get("qname_regex") or r"_(?P<umi>[ACGTN]+)$")
                )
            except (ValueError, re.error) as exc:
                errors.append(str(exc))


def validate_resolved_config(
    config: dict[str, Any], samples: list[dict[str, str]]
) -> tuple[list[str], list[str]]:
    """Self-contained contextual validation for a v2 SnakeVerse run."""
    errors: list[str] = []
    warnings: list[str] = []
    assay = config.get("assay")
    stage = _input_stage(config)

    if config.get("schema_version") != 2:
        errors.append("Run config must set schema_version: 2")
    if assay not in {
        "generic",
        "rnaseq",
        "atacseq",
        "eclip",
        "mutational_profiling",
        "nrseq",
    }:
        errors.append(f"Unsupported assay: {assay}")
    for key in ("project", "samples", "reference", "results_dir", "modules"):
        if key not in config:
            errors.append(f"Resolved config is missing required key: {key}")

    if stage == "aligned_bam" and assay != "nrseq":
        errors.append(
            f"preprocessing.input_stage: aligned_bam is supported only for assay: nrseq (got {assay})"
        )

    aligner = str(module(config, "alignment").get("tool") or "")
    if stage != "aligned_bam":
        if not module_enabled(config, "alignment"):
            errors.append("modules.alignment must be enabled")
        if aligner not in ALIGNMENT_TOOLS:
            errors.append(f"Unsupported modules.alignment.tool: {aligner}")

    _validate_tool_extras(config, errors)
    _validate_adapters(config, samples, errors, warnings)
    _validate_eclip(config, samples, errors, warnings)
    _validate_mutational_profiling(config, samples, errors, warnings)
    _validate_nrseq(config, samples, errors, warnings)

    if assay not in {"eclip", "mutational_profiling", "nrseq"}:
        raw_layouts: set[str] = set()
        for sample in _sample_ids(samples):
            try:
                raw_layouts.add(_sample_layout(samples, sample))
            except ValueError:
                continue
        if (
            module_enabled(config, "umi_extraction")
            or module_enabled(config, "umi_deduplication")
            or stage != "raw"
        ):
            _validate_umi_settings(config, samples, raw_layouts, errors, warnings)
            for sample in _sample_ids(samples):
                try:
                    _processed_sample_layout(config, samples, sample)
                except ValueError as exc:
                    errors.append(str(exc))
        if module_enabled(config, "inline_barcode_demultiplexing") or any(
            row.get("inline_barcodes") for row in samples
        ):
            _validate_inline_barcodes_common(
                config,
                samples,
                errors,
                warnings,
                require_ip_barcode_when_preprocessed=False,
            )
        for row in samples:
            if row.get("sra_id") and not row.get("fastq_1") and not row.get("bam"):
                if not row.get("sra_layout"):
                    warnings.append(
                        f"SRA sample unit {_unit_key(row)} has no sra_layout; "
                        "defaulting to single-end (set sra_layout to single or paired)"
                    )

    if stage != "aligned_bam" and aligner == "hisat3n":
        if assay != "nrseq":
            try:
                _hisat3n_base_change(config)
            except ValueError as exc:
                errors.append(str(exc))
        if (
            not module_enabled(config, "read_mutation_counts")
            and not module_enabled(config, "mutation_counts")
            and not str(module(config, "alignment").get("base_change") or "").strip()
        ):
            warnings.append(
                "HISAT-3N alignment has no explicit modules.alignment.base_change; "
                "defaulting to 'T,C' (set base_change: 'C,T' for bisulfite/C-to-U assays)"
            )

    _validate_oligo_counts(config, samples, errors, warnings)

    if assay != "eclip" and module_enabled(config, "coverage"):
        if module(config, "coverage").get("strand_mode") == "separate":
            errors.append(
                f"Assay {assay} does not emit separate strand coverage files; "
                "set modules.coverage.strand_mode to none, sample, forward, or reverse"
            )

    if module_enabled(config, "bam_filter"):
        min_mapq = module(config, "bam_filter").get("min_mapq")
        if min_mapq not in (None, ""):
            try:
                if (
                    stage != "aligned_bam"
                    and int(min_mapq) > 60
                    and aligner in ALIGNMENT_TOOLS
                    and aligner != "star"
                ):
                    errors.append(
                        f"modules.bam_filter.min_mapq={min_mapq} exceeds the MAPQ range of "
                        f"aligner '{aligner}' (MAPQ 255 is STAR-specific)"
                    )
                else:
                    int(min_mapq)
            except (TypeError, ValueError):
                errors.append("modules.bam_filter.min_mapq must be an integer")

    active_tools = config.get("tools", {}) or {}
    missing_tools = [
        tool for tool in required_tools(config, samples) if tool not in active_tools
    ]
    if missing_tools:
        errors.append(
            "Missing tool configurations: "
            + ", ".join(missing_tools)
            + ". Add each with: python config/bin/ngsflow.py add-tool <tool>"
        )

    reference = config.get("reference", {}) or {}
    if (
        stage != "aligned_bam"
        and aligner in INDEX_KEYS
        and _index_requires_build(config, aligner)
        and not _genome_fasta(config)
    ):
        errors.append(
            f"reference.fasta is required because the {aligner} index must be built"
        )

    if assay in {"rnaseq", "mutational_profiling", "nrseq"} and module_enabled(
        config, "gene_counts"
    ):
        modes = module(config, "gene_counts").get("modes", {}) or {}
        if not any(bool(value) for value in modes.values()):
            errors.append(
                "modules.gene_counts is enabled but no counting mode is enabled"
            )
        if not reference.get("gtf"):
            errors.append("reference.gtf is required by modules.gene_counts")
        if (
            module(config, "gene_counts").get("tool", "featurecounts")
            != "featurecounts"
        ):
            errors.append("modules.gene_counts currently supports only featurecounts")
        try:
            _featurecounts_paired_end(samples, config)
            _featurecounts_strand(samples, config)
        except ValueError as exc:
            errors.append(str(exc))
        fc_params = active_tools.get("featurecounts", {}).get("params", {}) or {}
        conflicts = sorted(FEATURECOUNTS_RUN_KEYS.intersection(fc_params))
        if conflicts:
            errors.append(
                "Counting semantics belong in modules.gene_counts; remove from "
                "tools/featurecounts.yaml: " + ", ".join(conflicts)
            )

    transcript_quant = module_enabled(config, "salmon_quantification") or module_enabled(
        config, "rsem_quantification"
    )
    for name in ("salmon_quantification", "rsem_quantification"):
        settings = module(config, name)
        if module_enabled(config, name) and not (
            settings.get("gene_results", True) or settings.get("isoform_results", True)
        ):
            errors.append(f"modules.{name} is enabled but requests no result type")
    if module_enabled(config, "rsem_quantification"):
        rsem_quant = (active_tools.get("rsem", {}).get("params", {}) or {}).get(
            "quant", {}
        ) or {}
        conflicts = sorted(RSEM_RUN_KEYS.intersection(rsem_quant))
        if conflicts:
            errors.append(
                "RSEM layout, strandedness, and execution inputs are inferred by the workflow; "
                "remove from tools/rsem.yaml params.quant: " + ", ".join(conflicts)
            )
    if assay in {"rnaseq", "mutational_profiling", "nrseq"} and transcript_quant:
        if not reference.get("gtf"):
            errors.append("reference.gtf is required by transcript quantification")
        if not reference.get("fasta"):
            errors.append("reference.fasta is required by transcript quantification")

    needs_transcriptome = (
        (stage != "aligned_bam" and bool(module(config, "alignment").get("transcriptome_bam")))
        or transcript_quant
        or _nrseq_needs_star_transcriptome_bam(config)
    )
    if needs_transcriptome and stage != "aligned_bam":
        if aligner != "star":
            errors.append("STAR is required for transcriptome BAM output")
        star_params = active_tools.get("star", {}).get("params", {}) or {}
        align_params = star_params.get("align", star_params)
        if "TranscriptomeSAM" not in str(align_params.get("quantMode", "")):
            errors.append(
                "STAR transcriptome BAM output requires quantMode to include TranscriptomeSAM"
            )

    if assay == "atacseq":
        replicate_values = {
            row.get("replicate") for row in samples if row.get("replicate")
        }
        if len(replicate_values) < 2:
            warnings.append(
                "ENCODE ATAC-seq standards recommend two or more biological replicates"
            )
        if module_enabled(config, "bam_filter") and not reference.get("blacklist"):
            warnings.append(
                "ATAC-seq blacklist filtering is recommended; reference.blacklist is blank"
            )
        if module_enabled(config, "tss_enrichment"):
            if not reference.get("tss_bed"):
                errors.append("reference.tss_bed is required by modules.tss_enrichment")
            if not reference.get("chrom_sizes"):
                errors.append(
                    "reference.chrom_sizes is required by modules.tss_enrichment"
                )
        if module_enabled(config, "frip") and not module_enabled(config, "peak_calling"):
            errors.append("modules.frip requires modules.peak_calling")

    for ref_key in ("fasta", "gtf", "chrom_sizes", "blacklist", "tss_bed"):
        value = reference.get(ref_key)
        if value and not _cfg_project_path(config, str(value)).exists():
            warnings.append(
                f"Reference path does not exist yet: reference.{ref_key} = {value}"
            )

    required_cols = _required_columns_for_assay(str(assay), stage)
    for sample in _sample_ids(samples):
        try:
            _sample_layout(samples, sample)
        except ValueError as exc:
            errors.append(str(exc))
    for row in samples:
        sample = row.get("sample_id", "<unknown>")
        for column in required_cols:
            if column == "fastq_1" and row.get("sra_id"):
                continue
            if not row.get(column):
                errors.append(f"Sample {sample} is missing {column}")
        if assay in {"rnaseq", "mutational_profiling", "nrseq"} and row.get(
            "strandedness"
        ) not in {
            "unstranded",
            "forward",
            "reverse",
        }:
            errors.append(
                f"Sample {sample} has invalid strandedness '{row.get('strandedness')}'"
            )
        if row.get("sra_layout") and row.get("sra_layout") not in {"single", "paired"}:
            errors.append(
                f"Sample {sample} has invalid sra_layout '{row.get('sra_layout')}'"
            )
        if stage != "aligned_bam":
            for fastq_col in ("fastq_1", "fastq_2"):
                fastq = row.get(fastq_col)
                if fastq and not _cfg_project_path(config, fastq).exists():
                    warnings.append(f"FASTQ path does not exist yet: {fastq}")

    return errors, warnings


def command_list(args: argparse.Namespace) -> None:
    if args.kind == "assays":
        for name, data in catalog_manifest().get("assays", {}).items():
            print(f"{name}\t{data.get('description', '')}")
        return
    if not args.assay:
        raise ValueError("--assay is required when listing recipes")
    for name, data in assay_entry(args.assay).get("recipes", {}).items():
        print(f"{name}\t{data.get('description', '')}")


def command_init_run(args: argparse.Namespace) -> None:
    project_root, config_root, catalog_root = script_paths()
    assay = assay_entry(args.assay)
    recipe = recipe_entry(args.assay, args.recipe)
    replacements = {
        "RUN_NAME": args.run_name,
        "GENOME": args.genome,
        "ASSAY": args.assay,
        "RECIPE": args.recipe,
    }
    ref_template = catalog_root / "references" / f"{args.genome}.yaml"
    if not ref_template.exists():
        ref_template = catalog_root / "references" / "custom.yaml"
    jobs: list[tuple[Path, Path, bool]] = [
        (
            catalog_root / recipe["run_template"],
            config_root / "runs" / f"{args.run_name}.yaml",
            False,
        ),
        (
            catalog_root / recipe["sample_template"],
            config_root / "samples" / f"{args.run_name}.tsv",
            False,
        ),
        (
            ref_template,
            config_root / "references" / f"{args.genome}.yaml",
            True,
        ),
    ]
    jobs.extend(
        (
            catalog_root / "tools" / f"{tool}.yaml",
            config_root / "tools" / f"{tool}.yaml",
            True,
        )
        for tool in assay.get("toolbox", [])
    )
    missing_sources = [source for source, _, _ in jobs if not source.exists()]
    if missing_sources:
        raise FileNotFoundError(
            "Catalog files are missing: " + ", ".join(map(str, missing_sources))
        )
    conflicts = [
        destination
        for _, destination, shared in jobs
        if destination.exists() and not shared
    ]
    if conflicts and not (args.overwrite or args.skip_existing):
        raise FileExistsError(
            "Initialization would overwrite existing files:\n  "
            + "\n  ".join(display_path(path, project_root) for path in conflicts)
            + "\nUse --skip-existing to preserve them or --overwrite to replace them."
        )
    for source, destination, shared in jobs:
        print(
            materialize(
                source,
                destination,
                replacements,
                args.overwrite,
                args.skip_existing or shared,
            )
        )
    pointer = write_active_pointer(config_root, args.run_name)
    print(f"activate {display_path(pointer, project_root)}")
    run_doc = load_yaml(config_root / "runs" / f"{args.run_name}.yaml")
    stage = str((run_doc.get("preprocessing") or {}).get("input_stage") or "raw")
    alignment_cfg = (run_doc.get("modules") or {}).get("alignment") or {}
    alignment_tool = alignment_cfg.get("tool")

    print("\nEdit these files in order:")
    input_noun = "BAM" if stage == "aligned_bam" else "FASTQ"
    print(
        f"  1. config/samples/{args.run_name}.tsv - replace example samples and {input_noun} paths"
    )
    print(
        f"  2. config/references/{args.genome}.yaml - set FASTA, annotation, and any ready index"
    )
    print(
        f"  3. config/runs/{args.run_name}.yaml - review modules, features, and resources"
    )
    if alignment_cfg.get("enabled", False) and alignment_tool:
        print(f"  4. config/tools/{alignment_tool}.yaml - review alignment policy")
        print(
            "  5. Other files in config/tools/ - adjust advanced tool behavior only when needed"
        )
    else:
        print(
            "  4. Files in config/tools/ - adjust advanced tool behavior only when needed"
        )
    print("\nThen run:")
    print("  python config/bin/ngsflow.py explain")
    print("  python config/bin/ngsflow.py validate")
    print("  snakemake --configfile config/config.yaml --use-conda --cores 16")


def command_add_tool(args: argparse.Namespace) -> None:
    project_root, config_root, catalog_root = script_paths()
    source = catalog_root / "tools" / f"{args.tool}.yaml"
    if not source.exists():
        available = ", ".join(
            path.stem for path in sorted((catalog_root / "tools").glob("*.yaml"))
        )
        raise ValueError(f"Unknown catalog tool '{args.tool}'. Available: {available}")
    destination = config_root / "tools" / source.name
    print(materialize(source, destination, {}, args.overwrite, args.skip_existing))
    print(
        f"Review {display_path(destination, project_root)} before running the workflow."
    )


def command_activate_run(args: argparse.Namespace) -> None:
    project_root, config_root, _ = script_paths()
    run_path = config_root / "runs" / f"{args.run_name}.yaml"
    if not run_path.exists():
        raise FileNotFoundError(
            f"Run config does not exist: {display_path(run_path, project_root)}"
        )
    pointer = write_active_pointer(config_root, args.run_name)
    print(
        f"Activated {display_path(run_path, project_root)} via {display_path(pointer, project_root)}"
    )


def print_default_explanation(config: dict[str, Any]) -> None:
    meta = config["_ngsflow"]
    project = config.get("project", {}) or {}
    print(
        f"Run: {project.get('run_name', '<unnamed>')} ({config.get('assay', '<unset>')})"
    )
    recipe = (config.get("created_from") or {}).get("recipe")
    if recipe:
        print(
            f"Created from recipe: {recipe} (provenance only; it does not affect runtime)"
        )
    print("\nFiles that control this run:")
    print(f"  run        {meta['run_config']}")
    print(f"  samples    {config.get('samples')}")
    print(f"  reference  {meta['reference_file']}")
    print("\nPipeline:")
    for name, settings in (config.get("modules") or {}).items():
        state = (
            "ON " if isinstance(settings, dict) and settings.get("enabled") else "off"
        )
        tool = (
            f" [{settings.get('tool')}]"
            if isinstance(settings, dict) and settings.get("tool")
            else ""
        )
        print(f"  {state:3} {name}{tool}")
    rows, _ = load_samples(config)
    used_tools = required_tools(config, rows)
    tool_files = meta.get("tool_files", {})
    print("\nTools used by this run:")
    for name in used_tools:
        path = tool_files.get(name, "<missing configuration>")
        print(f"  {name:18} {path}")
    inactive_tools = sorted(set(tool_files).difference(used_tools))
    if inactive_tools:
        print("\nTools available but inactive:")
        print("  " + ", ".join(inactive_tools))
    trimming = module(config, "trimming")
    alignment = module(config, "alignment")
    stage = str((config.get("preprocessing") or {}).get("input_stage") or "raw")
    print("\nReview first:")
    if stage == "aligned_bam":
        print("  input      preprocessing.input_stage=aligned_bam (sample sheet BAM paths)")
    else:
        print(
            f"  adapters   mode={(trimming.get('adapters') or {}).get('mode', '<unset>')} (run file)"
        )
        print(
            f"  alignment  {alignment.get('tool', '<unset>')} (run file + matching tool file)"
        )
    print("  reference  required fields depend on the enabled modules")
    print(
        "\nMore detail: ngsflow.py explain preprocessing | trimming | alignment | oligos | mutations | features | ezbakr | reference | tool <name>"
    )


def command_explain(args: argparse.Namespace) -> None:
    config = resolve_config(args.configfile)
    topic = args.topic or []
    if not topic:
        print_default_explanation(config)
        return
    if topic[0] == "trimming":
        settings = module(config, "trimming")
        print("Trimming is configured in the run file under modules.trimming.")
        print(f"  enabled: {settings.get('enabled', False)}")
        print(f"  tool: {settings.get('tool', '<unset>')}")
        print(f"  adapters: {settings.get('adapters', {})}")
        print(
            "Use mode auto with fastp, sequences for explicit adapters, or none for quality-only trimming."
        )
    elif topic[0] == "alignment":
        settings = module(config, "alignment")
        tool = str(settings.get("tool") or "")
        print(
            "The run file selects the aligner; its available tool file controls advanced CLI behavior."
        )
        print(f"  selection: {settings}")
        if tool:
            print(
                f"  tool file: {config['_ngsflow'].get('tool_files', {}).get(tool, '<missing>')}"
            )
            print(
                f"  index: {(config.get('reference', {}).get('indexes', {}) or {}).get(tool) or '<build from FASTA>'}"
            )
    elif topic[0] == "preprocessing":
        print(
            "Input stage and FASTQ preprocessing are configured by preprocessing.input_stage and reusable modules."
        )
        print(
            f"  input_stage: {(config.get('preprocessing', {}) or {}).get('input_stage', 'raw')}"
        )
        for name in ("inline_barcode_demultiplexing", "umi_extraction", "trimming"):
            print(f"  {name}: {module(config, name)}")
    elif topic[0] == "mutations":
        if config.get("assay") == "nrseq":
            print(
                "NR-seq mutation calling, anomaly masking, and browser tracks are configured in the run file:"
            )
            for name in (
                "anomaly_calling",
                "read_mutation_counts",
                "site_mutation_counts",
                "mutation_tracks",
            ):
                print(f"  {name}: {module(config, name)}")
        else:
            print(
                "Mutational profiling is configured in the run file under anomaly_calling, mutation_counts, and editing_tracks."
            )
            for name in ("anomaly_calling", "mutation_counts", "editing_tracks"):
                print(f"  {name}: {module(config, name)}")
    elif topic[0] == "features":
        print(
            "NR-seq per-read feature assignment is configured under modules.feature_assignment:"
        )
        print(f"  feature_assignment: {module(config, 'feature_assignment')}")
    elif topic[0] == "ezbakr":
        print(
            "EZbakR table outputs and site-level mutation tables are configured in the run file:"
        )
        print(f"  ezbakr_tables: {module(config, 'ezbakr_tables')}")
        print(f"  site_mutation_counts: {module(config, 'site_mutation_counts')}")
    elif topic[0] in {"oligos", "oligo_counts"}:
        print(
            "Fragment-aware oligo/amplicon counting and target-level UMI deduplication are configured under modules.oligo_counts:"
        )
        print(f"  oligo_counts: {module(config, 'oligo_counts')}")
    elif topic[0] == "reference":
        print(f"Reference file: {config['_ngsflow']['reference_file']}")
        print(
            "Blank optional fields are valid; requirements are derived from enabled modules."
        )
        for key, value in config.get("reference", {}).items():
            print(f"  {key}: {value if value not in (None, '') else '<blank>'}")
    elif topic[0] == "tool" and len(topic) == 2:
        name = topic[1]
        if name not in config.get("tools", {}):
            raise ValueError(
                f"Tool '{name}' is not available. Add it with: ngsflow.py add-tool {name}"
            )
        tool_label = config["_ngsflow"]["tool_files"][name]
        tool_path = project_path(tool_label, Path(config["_ngsflow"]["project_root"]))
        print(f"Tool file: {tool_label}")
        print(
            "Values under params are rendered as CLI options; false, null, and blank values are omitted."
        )
        print(
            "Values under extra are appended verbatim. Read the file comments for ownership and syntax."
        )
        print()
        print(tool_path.read_text(encoding="utf-8").rstrip())
    else:
        raise ValueError(
            "Explain topics: preprocessing, trimming, alignment, oligos, mutations, features, ezbakr, reference, or tool <name>"
        )


def command_validate(args: argparse.Namespace) -> None:
    config = resolve_config(args.configfile)
    samples = _load_validated_samples(config)
    errors, warnings = validate_resolved_config(config, samples)
    for warning in warnings:
        print(f"WARNING: {warning}")
    if errors:
        for error in errors:
            print(f"ERROR: {error}", file=sys.stderr)
        raise SystemExit(1)
    print(f"Valid SnakeVerse configuration: {config['_ngsflow']['run_config']}")
    if warnings:
        print(f"Validation passed with {len(warnings)} warning(s).")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Materialize, explain, and validate SnakeVerse configuration."
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    list_parser = subparsers.add_parser("list", help="List catalog assays or recipes.")
    list_parser.add_argument("kind", choices=["assays", "recipes"])
    list_parser.add_argument("--assay", help="Assay name when listing recipes.")
    list_parser.set_defaults(func=command_list)

    init_parser = subparsers.add_parser(
        "init-run", help="Create one complete editable run."
    )
    init_parser.add_argument("--assay", required=True)
    init_parser.add_argument("--recipe", required=True)
    init_parser.add_argument("--genome", required=True)
    init_parser.add_argument("--run-name", required=True)
    init_mode = init_parser.add_mutually_exclusive_group()
    init_mode.add_argument("--overwrite", action="store_true")
    init_mode.add_argument("--skip-existing", action="store_true")
    init_parser.set_defaults(func=command_init_run)

    tool_parser = subparsers.add_parser(
        "add-tool", help="Copy one advanced tool config from the catalog."
    )
    tool_parser.add_argument("tool")
    tool_mode = tool_parser.add_mutually_exclusive_group()
    tool_mode.add_argument("--overwrite", action="store_true")
    tool_mode.add_argument("--skip-existing", action="store_true")
    tool_parser.set_defaults(func=command_add_tool)

    activate_parser = subparsers.add_parser(
        "activate-run", help="Point config/config.yaml at a run."
    )
    activate_parser.add_argument("run_name")
    activate_parser.set_defaults(func=command_activate_run)

    explain_parser = subparsers.add_parser(
        "explain", help="Explain the active run or one topic."
    )
    explain_parser.add_argument("topic", nargs="*")
    explain_parser.add_argument("--configfile", default="config/config.yaml")
    explain_parser.set_defaults(func=command_explain)

    validate_parser = subparsers.add_parser("validate", help="Validate the active run.")
    validate_parser.add_argument("--configfile", default="config/config.yaml")
    validate_parser.set_defaults(func=command_validate)
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    try:
        args.func(args)
    except (FileNotFoundError, FileExistsError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
