from __future__ import annotations

from pathlib import Path
import re
from typing import Any

from clip import coverage_normalization_mode, validate_qname_regex
from mutprof import (
    ANOMALY_MODES,
    VALID_LIBRARY_TYPES,
    anomaly_calling_selection,
    normalize_mutprof_library_type,
    parse_configured_mut_types,
)
from nrseq import (
    VALID_3UTR_MODES,
    VALID_NRSEQ_FEATURES,
    VALID_OVERLAP_MODES,
    VALID_TRACK_FORMATS,
    ezbakr_formats,
    normalization_mode_source,
    nrseq_feature_enabled,
    nrseq_features_dict,
    nrseq_needs_fc_exons,
    nrseq_needs_fc_genes,
    nrseq_needs_rsem_transcript_bam,
    nrseq_needs_star_transcriptome_bam,
    resolve_nrseq_tec_mode,
    three_prime_utr_mode,
    three_prime_utr_settings,
    track_format_setting,
)
from params import MULTI_STAGE_TOOL_SECTIONS
from refs import (
    INDEX_KEYS,
    genome_fasta,
    hisat3n_base_change,
    index_requires_build,
    path_exists,
)
from samples import (
    featurecounts_paired_end,
    featurecounts_strand,
    has_sra_samples,
    input_stage,
    parse_inline_barcodes,
    processed_sample_layout,
    processed_unit_layout,
    required_columns_for_assay,
    sample_ids,
    sample_layout,
    sample_metadata,
    sample_strandedness,
    unit_key,
    units_by_sample,
)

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


def _module(config: dict[str, Any], name: str) -> dict[str, Any]:
    value = (config.get("modules") or {}).get(name, {})
    return value if isinstance(value, dict) else {}


def _enabled(config: dict[str, Any], name: str) -> bool:
    return bool(_module(config, name).get("enabled", False))


def _project_path(config: dict[str, Any], value: str) -> Path:
    root = Path(config.get("_ngsflow", {}).get("project_root", "."))
    path = Path(value)
    return path if path.is_absolute() else root / path


def _required_tools(config: dict[str, Any], samples: list[dict[str, str]]) -> list[str]:
    tools: list[str] = []
    stage = input_stage(config)

    if stage == "aligned_bam":
        tools.append("samtools")
    else:
        if _enabled(config, "fastq_qc"):
            tools.append("fastqc")
        if has_sra_samples(samples):
            tools.append("sra_tools")
        if _enabled(config, "trimming"):
            tools.append(str(_module(config, "trimming").get("tool") or ""))
        if (
            _enabled(config, "inline_barcode_demultiplexing") and stage == "raw"
        ) or any(row.get("inline_barcodes") for row in samples):
            tools.append("cutadapt")
        if _enabled(config, "umi_extraction") and stage != "umi_extracted":
            tools.append("umi_tools")
        if _enabled(config, "alignment"):
            tools.extend(
                [str(_module(config, "alignment").get("tool") or ""), "samtools"]
            )

    if _enabled(config, "umi_deduplication"):
        tools.extend(["umi_tools", "samtools"])
    if any(
        _enabled(config, name)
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
        _enabled(config, name) for name in ("coverage", "crosslink_sites", "enrichment")
    ):
        tools.append("deeptools")
    if _enabled(config, "multiqc"):
        tools.append("multiqc")
    if _enabled(config, "gene_counts"):
        tools.append(str(_module(config, "gene_counts").get("tool") or "featurecounts"))
    if config.get("assay") == "nrseq" and (
        nrseq_needs_fc_genes(config)
        or nrseq_needs_fc_exons(config)
        or nrseq_feature_enabled(config, "transcripts")
        or nrseq_feature_enabled(config, "exonic_bins")
        or nrseq_feature_enabled(config, "three_prime_utr")
    ):
        tools.append("featurecounts")
    if (
        config.get("assay") == "nrseq"
        and nrseq_feature_enabled(config, "three_prime_utr")
        and three_prime_utr_mode(config) == "denovo"
    ):
        tools.append("bedtools")
    if _enabled(config, "salmon_quantification"):
        tools.append("salmon")
    if _enabled(config, "rsem_quantification"):
        tools.append("rsem")
    if _enabled(config, "peak_calling"):
        tools.append(str(_module(config, "peak_calling").get("tool") or "macs3"))
    if _enabled(config, "frip") or _enabled(config, "tss_enrichment"):
        tools.append("bedtools")
    return sorted({tool for tool in tools if tool})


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
    if input_stage(config) == "aligned_bam" or not _enabled(config, "trimming"):
        return
    trimming = _module(config, "trimming")
    tool = str(trimming.get("tool") or "")
    if tool not in TRIMMING_TOOLS:
        errors.append(f"Unsupported modules.trimming.tool: {tool}")
        return

    tool_params = config.get("tools", {}).get(tool, {}).get("params", {}) or {}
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
                unit_layouts.add(processed_unit_layout(config, samples, unit_key(row)))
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
    stage = input_stage(config)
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
    if stage in {"umi_extracted", "aligned_bam"} and _enabled(config, "umi_extraction"):
        warnings.append(
            f"UMI extraction is bypassed for preprocessing.input_stage: {stage}"
        )
    if _enabled(config, "mark_duplicates") and _enabled(config, "umi_deduplication"):
        errors.append(
            "modules.mark_duplicates and modules.umi_deduplication are mutually exclusive"
        )
    if (
        _enabled(config, "umi_deduplication")
        and stage not in {"umi_extracted", "aligned_bam"}
        and not _enabled(config, "umi_extraction")
    ):
        errors.append(
            "UMI deduplication requires UMI extraction unless preprocessing.input_stage is umi_extracted or aligned_bam"
        )

    umi = _module(config, "umi_extraction")
    if stage != "aligned_bam" and _enabled(config, "umi_extraction"):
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

    if _enabled(config, "umi_deduplication"):
        dedup = _module(config, "umi_deduplication")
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
            validate_qname_regex(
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
    if not _enabled(config, "anomaly_calling"):
        return

    ac = _module(config, "anomaly_calling")
    reference = config.get("reference", {}) or {}
    mode = str(ac.get("mode", "auto")).strip().lower()
    if mode not in ANOMALY_MODES:
        errors.append(
            "modules.anomaly_calling.mode must be auto, controls, controls_only, treated, or all_samples"
        )
        selected: list[str] = []
    elif valid_library_types_seen:
        try:
            selected, _ = anomaly_calling_selection(config, samples)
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

    # FASTA is required whenever anomaly calling will inspect at least one BAM
    # (controls_only with zero negative_control samples safely emits an empty snps.txt).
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
            known = set(sample_ids(samples))
            unknown = [str(s) for s in explicit_s if str(s) not in known]
            if unknown:
                errors.append(
                    "modules.anomaly_calling.no_control.samples references unknown sample(s): "
                    + ", ".join(unknown)
                )


def _check_star_md_tag(
    config: dict[str, Any], module_label: str, errors: list[str]
) -> None:
    if input_stage(config) == "aligned_bam":
        return
    aligner = str(_module(config, "alignment").get("tool") or "")
    if aligner != "star":
        return
    active_tools = config.get("tools", {}) or {}
    star_profile = active_tools.get("star", {}).get("params", {}) or {}
    base_align = dict(star_profile.get("align", star_profile) or {})
    mod_align = _module(config, "alignment").get("params", {}) or {}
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
    stage = input_stage(config)
    if stage == "aligned_bam":
        return

    if stage != "raw" and _enabled(config, "inline_barcode_demultiplexing"):
        warnings.append(
            f"Inline-barcode demultiplexing is bypassed for preprocessing.input_stage: {stage}"
        )

    demux = _module(config, "inline_barcode_demultiplexing")
    if _enabled(config, "inline_barcode_demultiplexing"):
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

    demux_enabled = _enabled(config, "inline_barcode_demultiplexing")
    barcode_aware_trim = bool(
        (_module(config, "trimming").get("adapters") or {}).get("barcode_aware", False)
    )
    demux_runs = stage == "raw" and demux_enabled
    pools: dict[str, list[dict[str, str]]] = {}
    barcode_name_owners: dict[tuple[str, str], str] = {}
    barcode_sequence_owners: dict[tuple[str, str], tuple[str, str]] = {}
    parsed_by_unit: dict[str, list[tuple[str, str]]] = {}

    for row in samples:
        unit = unit_key(row)
        pool = row.get("pool_id", "")
        try:
            barcodes = parse_inline_barcodes(row.get("inline_barcodes", ""))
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

    for sample, sample_rows in units_by_sample(samples).items():
        has_bc = [bool(parsed_by_unit.get(unit_key(r))) for r in sample_rows]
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
    for sample in sample_ids(samples):
        try:
            raw_layouts.add(sample_layout(samples, sample))
        except ValueError:
            continue

    _validate_umi_settings(config, samples, raw_layouts, errors, warnings)

    for row in samples:
        if row.get("sra_id") and not row.get("fastq_1"):
            if row.get("sra_layout") not in {"single", "paired"}:
                errors.append(
                    f"Mutational profiling SRA sample unit {unit_key(row)} requires explicit sra_layout (single or paired)"
                )

    valid_library_types_seen = True
    for sample in sample_ids(samples):
        try:
            processed_sample_layout(config, samples, sample)
        except ValueError as exc:
            errors.append(str(exc))
        for key in ("condition", "replicate", "strandedness", "library_type", "target"):
            try:
                sample_metadata(samples, sample, key)
            except ValueError as exc:
                errors.append(str(exc))
                if key == "library_type":
                    valid_library_types_seen = False
        try:
            lib_type = normalize_mutprof_library_type(
                sample_metadata(samples, sample, "library_type")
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

    if _enabled(config, "editing_tracks") and not _enabled(config, "mutation_counts"):
        errors.append("modules.editing_tracks requires modules.mutation_counts to be enabled")

    if _enabled(config, "mutation_counts"):
        mc = _module(config, "mutation_counts")
        try:
            parse_configured_mut_types(config)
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

    if _enabled(config, "editing_tracks"):
        et = _module(config, "editing_tracks")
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

    stage = input_stage(config)
    raw_layouts: set[str] = set()
    for sample in sample_ids(samples):
        try:
            raw_layouts.add(sample_layout(samples, sample))
        except ValueError:
            continue

    _validate_umi_settings(config, samples, raw_layouts, errors, warnings)
    if (
        _enabled(config, "inline_barcode_demultiplexing")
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
        if _enabled(config, "alignment"):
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
            if _enabled(config, name)
        ]
        if bypassed:
            warnings.append(
                "FASTQ preprocessing modules are bypassed when preprocessing.input_stage is aligned_bam: "
                + ", ".join(bypassed)
            )
        if _enabled(config, "salmon_quantification") or _enabled(
            config, "rsem_quantification"
        ):
            errors.append(
                "Transcriptome quantification (Salmon/RSEM) requires FASTQ alignment and cannot be used with preprocessing.input_stage: aligned_bam"
            )
        for row in samples:
            sample = row.get("sample_id", "<unknown>")
            bam_val = row.get("bam", "")
            if bam_val and not _project_path(config, bam_val).exists():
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
                        f"NR-seq SRA sample unit {unit_key(row)} requires explicit sra_layout (single or paired)"
                    )
        aligner = str(_module(config, "alignment").get("tool") or "")
        if aligner == "hisat3n":
            try:
                hisat3n_base_change(config)
            except ValueError as exc:
                errors.append(str(exc))

    valid_library_types_seen = True
    for sample in sample_ids(samples):
        try:
            processed_sample_layout(config, samples, sample)
        except ValueError as exc:
            errors.append(str(exc))
        for key in ("condition", "replicate", "strandedness", "library_type"):
            try:
                sample_metadata(samples, sample, key)
            except ValueError as exc:
                errors.append(str(exc))
                if key == "library_type":
                    valid_library_types_seen = False
        try:
            lib_type = normalize_mutprof_library_type(
                sample_metadata(samples, sample, "library_type")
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

    if _enabled(config, "feature_assignment"):
        unknown_feats = sorted(
            set(nrseq_features_dict(config)).difference(VALID_NRSEQ_FEATURES)
        )
        if unknown_feats:
            errors.append(
                "Unsupported modules.feature_assignment.features key(s): "
                + ", ".join(unknown_feats)
                + f" (allowed: {', '.join(sorted(VALID_NRSEQ_FEATURES))})"
            )

        tec_mode = "genome"
        if nrseq_feature_enabled(config, "tec"):
            try:
                tec_mode = resolve_nrseq_tec_mode(config)
            except ValueError as exc:
                errors.append(str(exc))
            else:
                aligner = str(_module(config, "alignment").get("tool") or "")
                if tec_mode == "transcriptome" and (
                    stage == "aligned_bam" or aligner != "star"
                ):
                    errors.append(
                        "modules.feature_assignment.tec.mode: transcriptome requires STAR FASTQ alignment; "
                        "use auto or genome for HISAT-3N or aligned_bam runs"
                    )
                if nrseq_needs_rsem_transcript_bam(config):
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
                    (_module(config, "feature_assignment").get("tec") or {}).get(
                        "end_overhang", 2
                    )
                ) < 0:
                    raise ValueError
            except (TypeError, ValueError):
                errors.append(
                    "modules.feature_assignment.tec.end_overhang must be an integer >= 0"
                )

        junc_annot_only = nrseq_feature_enabled(config, "junctions") and bool(
            (_module(config, "feature_assignment").get("junctions") or {}).get(
                "annotated_only", False
            )
        )
        needs_gtf = (
            nrseq_needs_fc_genes(config)
            or nrseq_needs_fc_exons(config)
            or nrseq_feature_enabled(config, "transcripts")
            or nrseq_feature_enabled(config, "exonic_bins")
            or nrseq_feature_enabled(config, "three_prime_utr")
            or (nrseq_feature_enabled(config, "tec") and tec_mode == "genome")
            or junc_annot_only
        )
        if needs_gtf and not reference.get("gtf"):
            errors.append(
                "reference.gtf is required by enabled NR-seq feature_assignment / normalization modules"
            )

        if nrseq_feature_enabled(config, "three_prime_utr"):
            utr_mode = three_prime_utr_mode(config)
            if utr_mode not in VALID_3UTR_MODES:
                errors.append(
                    "modules.feature_assignment.three_prime_utr.mode must be annotated or denovo"
                )
            for sample in sample_ids(samples):
                try:
                    if sample_strandedness(samples, sample) == "unstranded":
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
                utr_cfg = three_prime_utr_settings(config)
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

    if _enabled(config, "read_mutation_counts"):
        mc = _module(config, "read_mutation_counts")
        try:
            parse_configured_mut_types(config, "read_mutation_counts")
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

    if _enabled(config, "ezbakr_tables"):
        if not _enabled(config, "read_mutation_counts"):
            errors.append(
                "modules.ezbakr_tables requires modules.read_mutation_counts to be enabled"
            )
        if not any(ezbakr_formats(config).values()):
            errors.append(
                "modules.ezbakr_tables is enabled, but none of formats.{arrow, cB, cUP} are true"
            )

    if _enabled(config, "site_mutation_counts"):
        if not _enabled(config, "read_mutation_counts"):
            errors.append(
                "modules.site_mutation_counts requires modules.read_mutation_counts to be enabled"
            )
        sc = _module(config, "site_mutation_counts")
        try:
            min_c = int(sc.get("min_coverage", 10))
            max_c = int(sc.get("max_coverage", 1000000))
            if min_c < 1 or max_c < min_c:
                raise ValueError
        except (TypeError, ValueError):
            errors.append(
                "modules.site_mutation_counts requires integer 1 <= min_coverage <= max_coverage"
            )

    if _enabled(config, "mutation_tracks"):
        if not _enabled(config, "read_mutation_counts"):
            errors.append(
                "modules.mutation_tracks requires modules.read_mutation_counts to be enabled"
            )
        fmt = track_format_setting(config)
        if fmt not in VALID_TRACK_FORMATS:
            errors.append(
                "modules.mutation_tracks.format must be bigwig, tdf, or both"
            )
        if bool(_module(config, "mutation_tracks").get("normalize", True)) and (
            normalization_mode_source(config) == "none"
        ):
            warnings.append(
                "modules.mutation_tracks.normalize is true, but neither exons nor genes feature assignment is enabled; "
                "tracks will use unscaled (1.0) factors"
            )

    if not (
        _enabled(config, "ezbakr_tables")
        or _enabled(config, "site_mutation_counts")
        or _enabled(config, "mutation_tracks")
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
                    f"eCLIP SRA sample unit {unit_key(row)} requires explicit sra_layout (single or paired)"
                )

    raw_layouts: set[str] = set()
    for sample in sample_ids(samples):
        try:
            raw_layouts.add(sample_layout(samples, sample))
        except ValueError:
            continue
    if len(raw_layouts) > 1:
        errors.append("eCLIP runs must use one raw FASTQ layout")

    _validate_umi_settings(config, samples, raw_layouts, errors, warnings)

    for sample in sample_ids(samples):
        try:
            processed_sample_layout(config, samples, sample)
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
                sample_metadata(samples, sample, key)
            except ValueError as exc:
                errors.append(str(exc))

    known = set(sample_ids(samples))
    for sample in sample_ids(samples):
        try:
            library_type = sample_metadata(samples, sample, "library_type")
            control = sample_metadata(samples, sample, "input_sample_id")
        except ValueError:
            continue
        if library_type not in {"ip", "sm_input", "tag_control"}:
            errors.append(f"Sample {sample} has invalid library_type '{library_type}'")
            continue
        if library_type != "ip" and control:
            errors.append(f"Only IP samples may set input_sample_id: {sample}")
        if library_type == "ip" and not control and _enabled(config, "enrichment"):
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
                if sample_metadata(samples, control, "library_type") != "sm_input":
                    errors.append(
                        f"IP sample {sample} input_sample_id must reference an sm_input"
                    )
                for key in ("condition", "replicate"):
                    if sample_metadata(samples, sample, key) != sample_metadata(
                        samples, control, key
                    ):
                        warnings.append(
                            f"IP sample {sample} and SMInput {control} have different {key}; honoring explicit link"
                        )
            except ValueError as exc:
                errors.append(str(exc))

    for module_name in ("coverage", "crosslink_sites", "enrichment"):
        if not _enabled(config, module_name):
            continue
        settings = _module(config, module_name)
        if str(settings.get("read", "any")) not in {"R1", "R2", "any"}:
            errors.append(f"modules.{module_name}.read must be R1, R2, or any")
        if str(settings.get("strand", "alignment")) not in {"alignment", "reverse"}:
            errors.append(f"modules.{module_name}.strand must be alignment or reverse")
    if _enabled(config, "coverage"):
        if _module(config, "coverage").get("strand_mode") != "separate":
            errors.append("eCLIP modules.coverage requires strand_mode: separate")
        if coverage_normalization_mode(config) not in {"CPM", "None"}:
            errors.append(
                "eCLIP modules.coverage supports normalize_using: CPM or None"
            )
    if _enabled(config, "crosslink_sites") and str(
        _module(config, "crosslink_sites").get("end", "5prime")
    ) not in {"5prime", "3prime"}:
        errors.append("modules.crosslink_sites.end must be 5prime or 3prime")


def _validate_oligo_counts(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    errors: list[str],
    warnings: list[str],
) -> None:
    if not _enabled(config, "oligo_counts"):
        return

    if config.get("assay") != "generic":
        errors.append(
            "modules.oligo_counts is currently supported only for assay: generic"
        )

    if _enabled(config, "bam_filter"):
        warnings.append(
            "modules.oligo_counts reads bam/raw/{sample}.bam directly to evaluate paired mates jointly; "
            "modules.bam_filter settings do not filter oligo_counts"
        )

    oc = _module(config, "oligo_counts")
    mode = str(oc.get("mode") or "contig").strip().lower()
    if mode not in {"contig", "fragment_span"}:
        errors.append("modules.oligo_counts.mode must be contig or fragment_span")
    elif mode == "fragment_span":
        for sample in sample_ids(samples):
            try:
                if processed_sample_layout(config, samples, sample) != "paired":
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
            aligner = str(_module(config, "alignment").get("tool") or "")
            if (
                input_stage(config) != "aligned_bam"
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
            if _enabled(config, "umi_deduplication"):
                errors.append(
                    "modules.umi_deduplication and modules.oligo_counts.umi are mutually exclusive"
                )
            if _enabled(config, "mark_duplicates"):
                errors.append(
                    "modules.mark_duplicates and modules.oligo_counts.umi are mutually exclusive"
                )
            if (
                input_stage(config) not in {"umi_extracted", "aligned_bam"}
                and not _enabled(config, "umi_extraction")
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
                validate_qname_regex(
                    str(umi.get("qname_regex") or r"_(?P<umi>[ACGTN]+)$")
                )
            except (ValueError, re.error) as exc:
                errors.append(str(exc))


def validate_resolved_config(
    config: dict[str, Any], samples: list[dict[str, str]]
) -> tuple[list[str], list[str]]:
    """Return contextual validation errors and warnings for a v2 run."""
    errors: list[str] = []
    warnings: list[str] = []
    assay = config.get("assay")
    stage = input_stage(config)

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

    aligner = str(_module(config, "alignment").get("tool") or "")
    if stage != "aligned_bam":
        if not _enabled(config, "alignment"):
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
        for sample in sample_ids(samples):
            try:
                raw_layouts.add(sample_layout(samples, sample))
            except ValueError:
                continue
        if (
            _enabled(config, "umi_extraction")
            or _enabled(config, "umi_deduplication")
            or stage != "raw"
        ):
            _validate_umi_settings(config, samples, raw_layouts, errors, warnings)
            for sample in sample_ids(samples):
                try:
                    processed_sample_layout(config, samples, sample)
                except ValueError as exc:
                    errors.append(str(exc))
        if _enabled(config, "inline_barcode_demultiplexing") or any(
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
                        f"SRA sample unit {unit_key(row)} has no sra_layout; "
                        "defaulting to single-end (set sra_layout to single or paired)"
                    )

    if stage != "aligned_bam" and aligner == "hisat3n":
        if assay != "nrseq":
            try:
                hisat3n_base_change(config)
            except ValueError as exc:
                errors.append(str(exc))
        if (
            not _enabled(config, "read_mutation_counts")
            and not _enabled(config, "mutation_counts")
            and not str(_module(config, "alignment").get("base_change") or "").strip()
        ):
            warnings.append(
                "HISAT-3N alignment has no explicit modules.alignment.base_change; "
                "defaulting to 'T,C' (set base_change: 'C,T' for bisulfite/C-to-U assays)"
            )

    _validate_oligo_counts(config, samples, errors, warnings)

    if assay != "eclip" and _enabled(config, "coverage"):
        if _module(config, "coverage").get("strand_mode") == "separate":
            errors.append(
                f"Assay {assay} does not emit separate strand coverage files; "
                "set modules.coverage.strand_mode to none, sample, forward, or reverse"
            )

    if _enabled(config, "bam_filter"):
        min_mapq = _module(config, "bam_filter").get("min_mapq")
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
        tool for tool in _required_tools(config, samples) if tool not in active_tools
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
        and index_requires_build(config, aligner)
        and not genome_fasta(config)
    ):
        errors.append(
            f"reference.fasta is required because the {aligner} index must be built"
        )

    if assay in {"rnaseq", "mutational_profiling", "nrseq"} and _enabled(
        config, "gene_counts"
    ):
        modes = _module(config, "gene_counts").get("modes", {}) or {}
        if not any(bool(value) for value in modes.values()):
            errors.append(
                "modules.gene_counts is enabled but no counting mode is enabled"
            )
        if not reference.get("gtf"):
            errors.append("reference.gtf is required by modules.gene_counts")
        if (
            _module(config, "gene_counts").get("tool", "featurecounts")
            != "featurecounts"
        ):
            errors.append("modules.gene_counts currently supports only featurecounts")
        try:
            featurecounts_paired_end(samples, config)
            featurecounts_strand(samples, config)
        except ValueError as exc:
            errors.append(str(exc))
        fc_params = active_tools.get("featurecounts", {}).get("params", {}) or {}
        conflicts = sorted(FEATURECOUNTS_RUN_KEYS.intersection(fc_params))
        if conflicts:
            errors.append(
                "Counting semantics belong in modules.gene_counts; remove from "
                "tools/featurecounts.yaml: " + ", ".join(conflicts)
            )

    transcript_quant = _enabled(config, "salmon_quantification") or _enabled(
        config, "rsem_quantification"
    )
    for name in ("salmon_quantification", "rsem_quantification"):
        settings = _module(config, name)
        if _enabled(config, name) and not (
            settings.get("gene_results", True) or settings.get("isoform_results", True)
        ):
            errors.append(f"modules.{name} is enabled but requests no result type")
    if _enabled(config, "rsem_quantification"):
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
        (stage != "aligned_bam" and bool(_module(config, "alignment").get("transcriptome_bam")))
        or transcript_quant
        or nrseq_needs_star_transcriptome_bam(config)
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
        if _enabled(config, "bam_filter") and not reference.get("blacklist"):
            warnings.append(
                "ATAC-seq blacklist filtering is recommended; reference.blacklist is blank"
            )
        if _enabled(config, "tss_enrichment"):
            if not reference.get("tss_bed"):
                errors.append("reference.tss_bed is required by modules.tss_enrichment")
            if not reference.get("chrom_sizes"):
                errors.append(
                    "reference.chrom_sizes is required by modules.tss_enrichment"
                )
        if _enabled(config, "frip") and not _enabled(config, "peak_calling"):
            errors.append("modules.frip requires modules.peak_calling")

    for ref_key in ("fasta", "gtf", "chrom_sizes", "blacklist", "tss_bed"):
        value = reference.get(ref_key)
        if value and not path_exists(
            config.get("_ngsflow", {}).get("project_root", "."), str(value)
        ):
            warnings.append(
                f"Reference path does not exist yet: reference.{ref_key} = {value}"
            )

    required_cols = required_columns_for_assay(str(assay), stage)
    for sample in sample_ids(samples):
        try:
            sample_layout(samples, sample)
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
                if fastq and not _project_path(config, fastq).exists():
                    warnings.append(f"FASTQ path does not exist yet: {fastq}")

    return errors, warnings
