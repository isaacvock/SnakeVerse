from __future__ import annotations

import shlex
from collections.abc import Mapping
from typing import Any

from clip import eclip_barcode_adapter_overrides
from samples import (
    featurecounts_count_read_pairs,
    featurecounts_paired_end,
    featurecounts_strand,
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


def _dash(name: str) -> str:
    return name.replace("_", "-")


def _camel_deeptools(name: str) -> str:
    special = {
        "bin_size": "binSize",
        "normalize_using": "normalizeUsing",
        "effective_genome_size": "effectiveGenomeSize",
        "min_mapping_quality": "minMappingQuality",
        "ignore_duplicates": "ignoreDuplicates",
        "extend_reads": "extendReads",
        "filter_rna_strand": "filterRNAstrand",
    }
    return special.get(name, _dash(name))


def _append_flag(parts: list[str], flag: str, value: Any) -> None:
    if value is None or value == "":
        return
    if isinstance(value, bool):
        if value:
            parts.append(flag)
        return
    if isinstance(value, (list, tuple)):
        parts.append(flag)
        parts.extend(shlex.quote(str(item)) for item in value)
        return
    parts.extend([flag, shlex.quote(str(value))])


def render_generic_params(params: Mapping[str, Any]) -> str:
    parts: list[str] = []
    for key, value in params.items():
        _append_flag(parts, f"--{_dash(key)}", value)
    return " ".join(parts)


def render_fastqc(params: Mapping[str, Any]) -> str:
    return render_generic_params(params)


def render_cutadapt(params: Mapping[str, Any]) -> str:
    flag_map = {
        "adapter_r1": "-a",
        "adapter_r2": "-A",
        "front_r1": "-g",
        "front_r2": "-G",
        "cut_r1": "-u",
        "cut_r2": "-U",
        "quality_cutoff": "-q",
        "minimum_length": "-m",
        "minimum_overlap": "-O",
        "error_rate": "-e",
        "times": "-n",
        "nextseq_trim": "--nextseq-trim",
        "poly_a": "--poly-a",
        "match_read_wildcards": "--match-read-wildcards",
    }
    parts: list[str] = []
    for key, value in params.items():
        flag = flag_map.get(key, f"--{_dash(key)}")
        if key in {"adapter_r1", "adapter_r2", "front_r1", "front_r2"} and isinstance(
            value, (list, tuple)
        ):
            for item in value:
                _append_flag(parts, flag, item)
        else:
            _append_flag(parts, flag, value)
    return " ".join(parts)


def render_fastp(params: Mapping[str, Any]) -> str:
    flag_map = {
        "qualified_quality_phred": "--qualified_quality_phred",
        "unqualified_percent_limit": "--unqualified_percent_limit",
        "length_required": "--length_required",
        "cut_front": "--cut_front",
        "cut_tail": "--cut_tail",
        "cut_right": "--cut_right",
        "detect_adapter_for_pe": "--detect_adapter_for_pe",
        "adapter_sequence": "--adapter_sequence",
        "adapter_sequence_r2": "--adapter_sequence_r2",
    }
    parts: list[str] = []
    for key, value in params.items():
        flag = flag_map.get(key, f"--{_dash(key)}")
        _append_flag(parts, flag, value)
    return " ".join(parts)


def render_bowtie2(params: Mapping[str, Any]) -> str:
    parts: list[str] = []
    for key, value in params.items():
        if key == "sensitivity":
            if value:
                parts.append(str(value))
        elif key == "max_insert_size":
            _append_flag(parts, "-X", value)
        elif key == "no_mixed":
            _append_flag(parts, "--no-mixed", value)
        elif key == "no_discordant":
            _append_flag(parts, "--no-discordant", value)
        else:
            _append_flag(parts, f"--{_dash(key)}", value)
    return " ".join(parts)


def render_bwa_mem2(params: Mapping[str, Any]) -> str:
    parts: list[str] = []
    flag_map = {
        "min_seed_length": "-k",
        "band_width": "-w",
        "score_match": "-A",
        "mismatch_penalty": "-B",
        "gap_open_penalty": "-O",
        "gap_extension_penalty": "-E",
        "clipping_penalty": "-L",
        "mark_shorter_splits": "-M",
    }
    for key, value in params.items():
        flag = flag_map.get(key, f"--{_dash(key)}")
        _append_flag(parts, flag, value)
    return " ".join(parts)


def render_star(params: Mapping[str, Any]) -> str:
    parts: list[str] = []
    for key, value in params.items():
        if value is None or value == "":
            continue
        flag = f"--{key}"
        if isinstance(value, bool):
            if value:
                parts.append(flag)
            continue
        if isinstance(value, (list, tuple)):
            parts.append(flag)
            parts.extend(shlex.quote(str(item)) for item in value)
            continue
        if isinstance(value, str) and " " in value:
            parts.append(flag)
            parts.extend(shlex.quote(piece) for piece in value.split())
            continue
        parts.extend([flag, shlex.quote(str(value))])
    return " ".join(parts)


def render_star_alignment(
    config: Mapping[str, Any],
    transcriptome_bam: bool,
    compressed_inputs: bool = True,
) -> str:
    """Render STAR align settings while honoring the run-owned BAM output switch."""
    profile_params = config.get("tools", {}).get("star", {}).get("params", {}) or {}
    if isinstance(profile_params.get("align"), Mapping):
        params = dict(profile_params.get("align", {}) or {})
    else:
        params = {
            key: value
            for key, value in profile_params.items()
            if key not in {"align", "index"}
        }
    module_params = (config.get("modules", {}) or {}).get("alignment", {}).get(
        "params", {}
    ) or {}
    if isinstance(module_params.get("align"), Mapping):
        module_params = module_params.get("align", {}) or {}
    params.update(module_params)
    if not compressed_inputs:
        params.pop("readFilesCommand", None)
    if (
        config.get("assay") == "nrseq"
        and bool(((config.get("modules") or {}).get("feature_assignment") or {}).get("enabled", False))
        and bool(
            (
                ((config.get("modules") or {}).get("feature_assignment") or {}).get(
                    "features"
                )
                or {}
            ).get("junctions", False)
        )
    ):
        existing_attrs = str(params.get("outSAMattributes", "NH HI AS NM MD")).split()
        for req_tag in ("jI", "jM"):
            if req_tag not in existing_attrs:
                existing_attrs.append(req_tag)
        params["outSAMattributes"] = " ".join(existing_attrs)
    if not transcriptome_bam and "quantMode" in params:
        modes = str(params["quantMode"]).split()
        params["quantMode"] = " ".join(
            mode for mode in modes if mode != "TranscriptomeSAM"
        )
    return render_star(params)


def render_hisat3n(params: Mapping[str, Any]) -> str:
    parts: list[str] = []
    for key, value in params.items():
        if key == "directional_mapping":
            continue
        _append_flag(parts, f"--{_dash(key)}", value)
    return " ".join(parts)


def render_hisat3n_alignment(
    config: Mapping[str, Any], strandedness: str, paired: bool
) -> str:
    profile_params = config.get("tools", {}).get("hisat3n", {}).get("params", {}) or {}
    params = (
        dict(profile_params.get("align", {}) or {})
        if isinstance(profile_params.get("align"), Mapping)
        else {}
    )
    mod_params = (config.get("modules", {}) or {}).get("alignment", {}).get(
        "params", {}
    ) or {}
    if isinstance(mod_params.get("align"), Mapping):
        mod_params = mod_params.get("align", {}) or {}
    params.update(mod_params)

    directional = bool(params.pop("directional_mapping", True))
    parts: list[str] = []
    if strandedness == "reverse":
        parts.extend(["--rna-strandness", "RF" if paired else "R"])
        if directional:
            parts.append("--directional-mapping-reverse")
    elif strandedness == "forward":
        parts.extend(["--rna-strandness", "FR" if paired else "F"])
        if directional:
            parts.append("--directional-mapping")

    rendered = render_hisat3n(params)
    if rendered:
        parts.append(rendered)
    return " ".join(parts)


def render_samtools_view(params: Mapping[str, Any]) -> str:
    parts: list[str] = []
    if "min_mapq" in params:
        _append_flag(parts, "-q", params["min_mapq"])
    if "required_flags" in params:
        _append_flag(parts, "-f", params["required_flags"])
    excluded_flags = params.get("excluded_flags")
    if excluded_flags not in (None, ""):
        excluded_flags = int(excluded_flags)
    if params.get("keep_duplicates") is True and excluded_flags is not None:
        excluded_flags &= ~1024
    elif params.get("keep_duplicates") is False:
        excluded_flags = int(excluded_flags or 0) | 1024
    if excluded_flags:
        _append_flag(parts, "-F", excluded_flags)
    return " ".join(parts)


def render_samtools_sort(params: Mapping[str, Any]) -> str:
    parts: list[str] = []
    if "memory_per_thread" in params:
        _append_flag(parts, "-m", params["memory_per_thread"])
    return " ".join(parts)


def render_featurecounts(params: Mapping[str, Any]) -> str:
    parts: list[str] = []
    flag_map = {
        "annotation_format": "-F",
        "feature_type": "-t",
        "attribute_type": "-g",
        "strand": "-s",
        "count_multimapping_reads": "-M",
        "count_overlapping_features": "-O",
        "paired_end": "-p",
        "count_read_pairs": "--countReadPairs",
        "require_both_ends_mapped": "-B",
        "count_chimeric_fragments": "-C",
        "minimum_overlap": "--minOverlap",
        "non_overlap": "--nonOverlap",
    }
    for key, value in params.items():
        flag = flag_map.get(key, f"--{_dash(key)}")
        _append_flag(parts, flag, value)
    return " ".join(parts)


def render_featurecounts_for_config(
    config: Mapping[str, Any],
    samples: list[dict[str, str]],
    overrides: Mapping[str, Any] | None = None,
    drop_keys: tuple[str, ...] = (),
) -> str:
    params = dict(
        config.get("tools", {}).get("featurecounts", {}).get("params", {}) or {}
    )
    module = config.get("modules", {}).get("gene_counts", {}) or {}
    for key in (
        "feature_type",
        "attribute_type",
        "require_both_ends_mapped",
        "count_multimapping_reads",
        "count_overlapping_features",
    ):
        if key in module:
            params[key] = module[key]
    for key in drop_keys:
        params.pop(key, None)
    params.update(
        {
            "strand": featurecounts_strand(samples, config),
            "paired_end": featurecounts_paired_end(samples, config),
            "count_read_pairs": featurecounts_count_read_pairs(samples, config),
        }
    )
    if overrides:
        params.update(overrides)
    return render_featurecounts(params)


def trimming_adapter_params(
    config: Mapping[str, Any],
    tool: str,
    layout_or_paired: str | bool,
    samples: list[dict[str, str]] | None = None,
    unit: str | None = None,
) -> dict[str, Any]:
    """Render the run-owned adapter policy into tool-specific parameters."""
    layout = (
        ("paired" if layout_or_paired else "single")
        if isinstance(layout_or_paired, bool)
        else str(layout_or_paired)
    )
    paired = layout == "paired"
    trimming = (config.get("modules", {}) or {}).get("trimming", {}) or {}
    adapters = trimming.get("adapters", {}) or {}
    mode = adapters.get("mode", "none")
    trimming_params = trimming.get("params", {}) or {}
    r2_single_remap: dict[str, Any] = {}
    if layout == "single_r2" and tool == "cutadapt":
        if trimming_params.get("cut_r2") not in (None, ""):
            r2_single_remap["cut_r1"] = trimming_params["cut_r2"]
        if trimming_params.get("front_r2") not in (None, ""):
            r2_single_remap["front_r1"] = trimming_params["front_r2"]

    if mode == "none":
        return r2_single_remap
    if mode == "auto":
        return {"detect_adapter_for_pe": True} if tool == "fastp" and paired else r2_single_remap
    if mode != "sequences":
        return r2_single_remap

    if (
        tool == "cutadapt"
        and bool(adapters.get("barcode_aware", False))
        and samples is not None
        and unit is not None
    ):
        if layout == "single_r2":
            derived = eclip_barcode_adapter_overrides(config, samples, unit, True)
            return {
                **r2_single_remap,
                "adapter_r1": derived.get("adapter_r2") or adapters.get("read2"),
                "match_read_wildcards": derived.get("match_read_wildcards"),
            }
        return eclip_barcode_adapter_overrides(config, samples, unit, paired)

    read1 = adapters.get("read1")
    read2 = adapters.get("read2")
    if layout == "single_r2":
        single_adapter = read2 if read2 not in (None, "") else read1
        if tool == "fastp":
            return {"adapter_sequence": single_adapter}
        if tool == "cutadapt":
            return {**r2_single_remap, "adapter_r1": single_adapter}
        return {}
    if tool == "fastp":
        return {
            "adapter_sequence": read1,
            "adapter_sequence_r2": read2 if paired else None,
        }
    if tool == "cutadapt":
        return {
            "adapter_r1": read1,
            "adapter_r2": read2 if paired else None,
        }
    return {}


def render_salmon(params: Mapping[str, Any]) -> str:
    flag_map = {
        "library_type": "-l",
        "seq_bias": "--seqBias",
        "gc_bias": "--gcBias",
        "validate_mappings": "--validateMappings",
        "num_bootstraps": "--numBootstraps",
        "num_gibbs_samples": "--numGibbsSamples",
        "gene_map": "--geneMap",
    }
    parts: list[str] = []
    for key, value in params.items():
        flag = flag_map.get(key, f"--{_dash(key)}")
        _append_flag(parts, flag, value)
    return " ".join(parts)


def render_rsem(params: Mapping[str, Any]) -> str:
    return render_generic_params(params)


def render_deeptools(params: Mapping[str, Any]) -> str:
    parts: list[str] = []
    for key, value in params.items():
        _append_flag(parts, f"--{_camel_deeptools(key)}", value)
    return " ".join(parts)


def render_multiqc(params: Mapping[str, Any]) -> str:
    return render_generic_params(params)


def render_macs3(params: Mapping[str, Any]) -> str:
    parts: list[str] = []
    flag_map = {
        "genome_size": "-g",
        "qvalue": "-q",
        "pvalue": "-p",
        "keep_dup": "--keep-dup",
        "nomodel": "--nomodel",
        "shift": "--shift",
        "extsize": "--extsize",
        "bdg": "-B",
        "trackline": "--trackline",
        "broad": "--broad",
        "broad_cutoff": "--broad-cutoff",
        "cutoff_analysis": "--cutoff-analysis",
        "scale_to": "--scale-to",
        "call_summits": "--call-summits",
        "nolambda": "--nolambda",
    }
    for key, value in params.items():
        flag = flag_map.get(key, f"--{_dash(key)}")
        _append_flag(parts, flag, value)
    return " ".join(parts)


RENDERERS = {
    "fastqc": render_fastqc,
    "cutadapt": render_cutadapt,
    "fastp": render_fastp,
    "bowtie2": render_bowtie2,
    "bwa_mem2": render_bwa_mem2,
    "hisat3n": render_hisat3n,
    "star": render_star,
    "featurecounts": render_featurecounts,
    "salmon": render_salmon,
    "rsem": render_rsem,
    "deeptools": render_deeptools,
    "macs3": render_macs3,
    "multiqc": render_multiqc,
}


def tool_profile(config: Mapping[str, Any], tool: str) -> Mapping[str, Any]:
    return config.get("tools", {}).get(tool, {})


def tool_extra(
    config: Mapping[str, Any], tool: str, section: str | None = None
) -> str:
    """Return verbatim CLI arguments, optionally scoped to one tool command."""
    extra = tool_profile(config, tool).get("extra", "")
    if isinstance(extra, Mapping):
        if section is None:
            return str(extra.get("default") or "")
        return str(extra.get(section) or "")
    text = str(extra or "")
    if tool in MULTI_STAGE_TOOL_SECTIONS and text.strip():
        raise ValueError(
            f"Tool '{tool}' has multiple stages and requires a stage mapping for "
            f"tools/{tool}.yaml extra ({sorted(MULTI_STAGE_TOOL_SECTIONS[tool])})"
        )
    return text


def module_tool_extra(
    config: Mapping[str, Any], module: str, tool: str, section: str | None = None
) -> str:
    """Combine base tool extras with optional module-local extras."""
    base = tool_extra(config, tool, section)
    module_extra: Any = ((config.get("modules", {}) or {}).get(module, {}) or {}).get(
        "extra", ""
    )
    if isinstance(module_extra, Mapping):
        module_extra = module_extra.get(section or "default", "")
    return " ".join(part for part in (base, str(module_extra or "")) if part)


def render_tool_params(
    config: Mapping[str, Any],
    tool: str,
    section: str | None = None,
    overrides: Mapping[str, Any] | None = None,
    module: str | None = None,
    drop_keys: tuple[str, ...] = (),
) -> str:
    profile = tool_profile(config, tool)
    params: Mapping[str, Any] = profile.get("params", {}) or {}
    if section:
        if isinstance(params.get(section), Mapping):
            params = params.get(section, {}) or {}
        elif section == "align":
            params = {
                key: value
                for key, value in params.items()
                if key not in {"align", "index", "sort", "filter"}
            }
        else:
            params = {}
    merged = dict(params)
    if module:
        module_params: Mapping[str, Any] = (
            (config.get("modules", {}) or {}).get(module, {}) or {}
        ).get("params", {}) or {}
        if section and isinstance(module_params.get(section), Mapping):
            module_params = module_params.get(section, {}) or {}
        merged.update(module_params)
    if overrides:
        merged.update(
            {key: value for key, value in overrides.items() if value is not None}
        )
    for key in drop_keys:
        merged.pop(key, None)
    if tool == "samtools" and section == "filter":
        return render_samtools_view(merged)
    if tool == "samtools" and section == "sort":
        return render_samtools_sort(merged)
    renderer = RENDERERS.get(tool, render_generic_params)
    return renderer(merged)


def resource_value(
    config: Mapping[str, Any], rule_name: str, key: str, default: Any
) -> Any:
    return config.get("resources", {}).get(rule_name, {}).get(key, default)
