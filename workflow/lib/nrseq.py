from __future__ import annotations

import shlex
from typing import Any

from mutprof import parse_configured_mut_types, samples_by_library_type
from samples import input_stage, processed_sample_layout, sample_ids, sample_strandedness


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


def _module(config: dict[str, Any], name: str) -> dict[str, Any]:
    value = (config.get("modules") or {}).get(name, {})
    return value if isinstance(value, dict) else {}


def _enabled(config: dict[str, Any], name: str) -> bool:
    return bool(_module(config, name).get("enabled", False))


def nrseq_features_dict(config: dict[str, Any]) -> dict[str, Any]:
    feats = _module(config, "feature_assignment").get("features", {})
    return feats if isinstance(feats, dict) else {}


def nrseq_feature_enabled(config: dict[str, Any], feature_name: str) -> bool:
    if not _enabled(config, "feature_assignment"):
        return False
    return bool(nrseq_features_dict(config).get(feature_name, False))


def resolve_nrseq_tec_mode(config: dict[str, Any]) -> str:
    tec_cfg = _module(config, "feature_assignment").get("tec", {}) or {}
    raw = str(tec_cfg.get("mode", "auto")).strip().lower()
    if raw not in VALID_TEC_MODES:
        raise ValueError(
            f"Unsupported modules.feature_assignment.tec.mode '{raw}'; "
            "expected auto, transcriptome, or genome"
        )
    aligner = str(_module(config, "alignment").get("tool") or "")
    is_bam_stage = input_stage(config) == "aligned_bam"
    if raw == "auto":
        return "transcriptome" if (not is_bam_stage and aligner == "star") else "genome"
    return raw


def nrseq_tec_end_overhang(config: dict[str, Any]) -> int:
    tec_cfg = _module(config, "feature_assignment").get("tec", {}) or {}
    return int(tec_cfg.get("end_overhang", 2))


def nrseq_needs_star_transcriptome_bam(config: dict[str, Any]) -> bool:
    return (
        config.get("assay") == "nrseq"
        and nrseq_feature_enabled(config, "tec")
        and resolve_nrseq_tec_mode(config) == "transcriptome"
    )


def nrseq_needs_rsem_transcript_bam(config: dict[str, Any]) -> bool:
    return nrseq_needs_star_transcriptome_bam(config) and _enabled(
        config, "rsem_quantification"
    )


def three_prime_utr_settings(config: dict[str, Any]) -> dict[str, Any]:
    val = _module(config, "feature_assignment").get("three_prime_utr", {})
    return val if isinstance(val, dict) else {}


def three_prime_utr_mode(config: dict[str, Any]) -> str:
    return str(three_prime_utr_settings(config).get("mode", "annotated")).strip().lower()


def three_prime_utr_gtf_path(
    config: dict[str, Any], results_dir: str, genome_slug: str
) -> str:
    mode = three_prime_utr_mode(config)
    suffix = "denovo_3utr.gtf" if mode == "denovo" else "annotated_3utr.gtf"
    return f"{results_dir}/reference/three_prime_utr/{genome_slug}.{suffix}"


def minqual_from_phred(min_base_quality: int) -> int:
    """Convert standard inclusive Phred threshold `qual >= Q` to mut_call.py `--minQual`."""
    return max(0, int(min_base_quality)) + 32


def sample_mut_call_strand(samples: list[dict[str, str]], sample: str) -> str:
    return "R" if sample_strandedness(samples, sample) == "reverse" else "F"


def sample_mut_call_reads(
    config: dict[str, Any], samples: list[dict[str, str]], sample: str
) -> str:
    return "PE" if sample_is_paired_for_nrseq(config, samples, sample) else "SE"


def sample_fc_strand(samples: list[dict[str, str]], sample: str) -> int:
    mapping = {"unstranded": 0, "forward": 1, "reverse": 2}
    return mapping[sample_strandedness(samples, sample)]


def sample_is_paired_for_nrseq(
    config: dict[str, Any], samples: list[dict[str, str]], sample: str
) -> bool:
    return processed_sample_layout(config, samples, sample) == "paired"


def sample_3utr_informative_flag(samples: list[dict[str, str]], sample: str) -> str:
    return "64" if sample_strandedness(samples, sample) == "reverse" else "128"


def sample_3utr_bedgraph_flags(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    sample: str,
    gene_strand: str,
) -> str:
    is_paired = sample_is_paired_for_nrseq(config, samples, sample)
    strandedness = sample_strandedness(samples, sample)
    # Single-end forward (e.g. QuantSeq FWD) is sense (+ for +, - for -) and 3'-end proximal (-3).
    # Single-end reverse and extracted informative mates from paired-end libraries
    # (R1 in reverse, R2 in forward) are antisense (- for +, + for -) and 5'-end proximal (-5).
    is_sense_3prime = (not is_paired) and (strandedness == "forward")
    if is_sense_3prime:
        bam_strand = "+" if gene_strand == "plus" else "-"
        end_flag = "-3"
    else:
        bam_strand = "-" if gene_strand == "plus" else "+"
        end_flag = "-5"
    return f"-strand {bam_strand} {end_flag}"


def render_nrseq_fc_args(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    sample: str,
    mode: str,
) -> str:
    fa_cfg = _module(config, "feature_assignment")
    extra_map = fa_cfg.get("extra", {}) if isinstance(fa_cfg.get("extra"), dict) else {}
    extra = str(extra_map.get(mode, "") or "").strip()
    is_paired = sample_is_paired_for_nrseq(config, samples, sample)
    pe_flags = "-p --countReadPairs" if is_paired else ""

    if mode == "three_prime_utr":
        strandedness = sample_strandedness(samples, sample)
        is_sense_3prime = (not is_paired) and (strandedness == "forward")
        fc_strand = 1 if is_sense_3prime else 2
        pos_end = 3 if is_sense_3prime else 5
        parts = [
            f"-s {fc_strand}",
            "-R CORE -t 3UTR -O",
            f"--read2pos {pos_end}",
            "-g utr_id",
            extra,
        ]
        return " ".join(p for p in parts if p)

    fc_strand = sample_fc_strand(samples, sample)
    mode_flags = {
        "genes": "-R CORE -g gene_id -t transcript",
        "exons": "-R CORE -g gene_id -J",
        "transcripts": "-R CORE -g transcript_id -t exon -O",
        "exonic_bins": "-R CORE -f -g exon_id -t exonic_part -O",
    }[mode]
    parts = [f"-s {fc_strand}", mode_flags, pe_flags, extra]
    return " ".join(p for p in parts if p)


def render_nrseq_junction_args(config: dict[str, Any]) -> str:
    j_cfg = _module(config, "feature_assignment").get("junctions", {}) or {}
    parts: list[str] = []
    if not bool(j_cfg.get("filter_by_sj_out", True)):
        parts.append("--noFilterBySJout")
    if bool(j_cfg.get("filter_non_canonical", False)):
        parts.append("--filterNonCanon")
    if bool(j_cfg.get("annotated_only", False)):
        gtf = str((config.get("reference") or {}).get("gtf") or "")
        parts.append(f"--annotatedOnly -g {shlex.quote(gtf)}")
    return " ".join(parts)


def render_nrseq_3utr_make_args(config: dict[str, Any], num_samples: int) -> str:
    u_cfg = three_prime_utr_settings(config)
    min_cov_cfg = u_cfg.get("cluster_min_coverage")
    min_cov = int(min_cov_cfg) if min_cov_cfg is not None else (20 * max(1, num_samples))
    min_fxn = float(u_cfg.get("cluster_min_fraction", 0.0))
    extension = int(u_cfg.get("gene_extension_bp", 0))
    poly_a = int(u_cfg.get("false_polya_len", 7))
    req_cpa = "TRUE" if bool(u_cfg.get("require_cpa_motif", False)) else "FALSE"
    only_ann = "TRUE" if bool(u_cfg.get("only_annotated", False)) else "FALSE"
    return (
        f"--extension {extension} "
        f"--min_coverage {min_cov} "
        f"--min_fxn {min_fxn} "
        f"--false_polyA_len {poly_a} "
        f"--require_CPA {req_cpa} "
        f"--only_annotated {only_ann}"
    )


def render_read_mutation_counts_args(config: dict[str, Any]) -> str:
    mc = _module(config, "read_mutation_counts")
    mut_types = parse_configured_mut_types(config, "read_mutation_counts")
    min_bq = int(mc.get("min_base_quality", 30))
    min_qual = minqual_from_phred(min_bq)
    min_dist = int(mc.get("min_end_distance", 0))
    indel_flank = int(mc.get("indel_flank", 3))
    overlap = str(mc.get("overlap_resolution", "quality_first")).strip().lower()
    return (
        f"--mutType {shlex.quote(','.join(mut_types))} "
        f"--minQual {min_qual} "
        f"--minDist {min_dist} "
        f"--overlapMode {shlex.quote(overlap)} "
        f"--indelFlank {indel_flank}"
    )


def ezbakr_formats(config: dict[str, Any]) -> dict[str, bool]:
    ez = _module(config, "ezbakr_tables")
    fmts = ez.get("formats", {}) if isinstance(ez.get("formats"), dict) else {}
    return {
        "arrow": bool(fmts.get("arrow", True)),
        "cB": bool(fmts.get("cB", True)),
        "cUP": bool(fmts.get("cUP", False)),
    }


def ezbakr_table_targets(
    config: dict[str, Any], samples: list[dict[str, str]], results_dir: str
) -> list[str]:
    if not _enabled(config, "ezbakr_tables"):
        return []
    fmts = ezbakr_formats(config)
    targets: list[str] = []
    if fmts["arrow"]:
        targets.extend(
            f"{results_dir}/ezbakr/arrow_dataset/sample={sample}/part-0.parquet"
            for sample in sample_ids(samples)
        )
    if fmts["cB"]:
        targets.append(f"{results_dir}/ezbakr/cB.csv.gz")
    if fmts["cUP"]:
        targets.append(f"{results_dir}/ezbakr/cUP.csv.gz")
    return targets


def site_mutation_targets(config: dict[str, Any], results_dir: str) -> list[str]:
    if not _enabled(config, "site_mutation_counts"):
        return []
    return [
        f"{results_dir}/ezbakr/mutpos.csv.gz",
        f"{results_dir}/ezbakr/mutpos_filtered.csv.gz",
    ]


def nrseq_merge_inputs(
    config: dict[str, Any], sample: str, results_dir: str
) -> list[str]:
    inputs = [f"{results_dir}/mutations/read_counts/{sample}_counts.csv.gz"]
    if nrseq_feature_enabled(config, "genes"):
        inputs.append(f"{results_dir}/features/genes/{sample}.core.tsv")
    if nrseq_feature_enabled(config, "exons"):
        inputs.append(f"{results_dir}/features/exons/{sample}.core.tsv")
    if nrseq_feature_enabled(config, "transcripts"):
        inputs.append(f"{results_dir}/features/transcripts/{sample}.core.tsv")
    if nrseq_feature_enabled(config, "exonic_bins"):
        inputs.append(f"{results_dir}/features/exonic_bins/{sample}.core.tsv")
    if nrseq_feature_enabled(config, "tec"):
        inputs.append(f"{results_dir}/features/tec/{sample}.csv")
    if nrseq_feature_enabled(config, "junctions"):
        inputs.append(f"{results_dir}/features/junctions/{sample}.csv.gz")
    if nrseq_feature_enabled(config, "three_prime_utr"):
        inputs.append(f"{results_dir}/features/three_prime_utr/{sample}.core.tsv")
    return inputs


def render_nrseq_merge_args(
    config: dict[str, Any], sample: str, results_dir: str
) -> str:
    mut_types = ",".join(parse_configured_mut_types(config, "read_mutation_counts"))
    fmts = ezbakr_formats(config)
    ez = _module(config, "ezbakr_tables")
    max_mem = str(ez.get("max_duckdb_memory", "8GB") or "8GB")
    gtf = str((config.get("reference") or {}).get("gtf") or "")

    def _rbool(val: bool) -> str:
        return "TRUE" if val else "FALSE"

    g_on = nrseq_feature_enabled(config, "genes")
    e_on = nrseq_feature_enabled(config, "exons")
    b_on = nrseq_feature_enabled(config, "exonic_bins")
    t_on = nrseq_feature_enabled(config, "transcripts")
    tec_on = nrseq_feature_enabled(config, "tec")
    j_on = nrseq_feature_enabled(config, "junctions")
    u_on = nrseq_feature_enabled(config, "three_prime_utr")

    parts = [
        f"-g {_rbool(g_on)}",
        f"-e {_rbool(e_on)}",
        f"-b {_rbool(b_on)}",
        f"-t {_rbool(t_on)}",
        f"--frombam {_rbool(tec_on)}",
        f"--starjunc {_rbool(j_on)}",
        f"--threeputr {_rbool(u_on)}",
        "-j FALSE --eij FALSE",
        f"-s {shlex.quote(sample)}",
        f"-m {shlex.quote(mut_types)}",
        f"--makecB {_rbool(fmts['cB'])}",
        f"--makecUP {_rbool(fmts['cUP'])}",
        f"--MaxMem {shlex.quote(max_mem)}",
        f"--counts_input {shlex.quote(f'{results_dir}/mutations/read_counts/{sample}_counts.csv.gz')}",
    ]
    if gtf:
        parts.append(f"--annotation {shlex.quote(gtf)}")
    if g_on:
        parts.append(
            f"--genes_input {shlex.quote(f'{results_dir}/features/genes/{sample}.core.tsv')}"
        )
    if e_on:
        parts.append(
            f"--exons_input {shlex.quote(f'{results_dir}/features/exons/{sample}.core.tsv')}"
        )
    if t_on:
        parts.append(
            f"--transcripts_input {shlex.quote(f'{results_dir}/features/transcripts/{sample}.core.tsv')}"
        )
    if b_on:
        parts.append(
            f"--exonbins_input {shlex.quote(f'{results_dir}/features/exonic_bins/{sample}.core.tsv')}"
        )
    if tec_on:
        parts.append(
            f"--tec_input {shlex.quote(f'{results_dir}/features/tec/{sample}.csv')}"
        )
    if j_on:
        parts.append(
            f"--junc_input {shlex.quote(f'{results_dir}/features/junctions/{sample}.csv.gz')}"
        )
    if u_on:
        parts.append(
            f"--threeputr_input {shlex.quote(f'{results_dir}/features/three_prime_utr/{sample}.core.tsv')}"
        )
    return " ".join(parts)


def track_format_setting(config: dict[str, Any]) -> str:
    return str(_module(config, "mutation_tracks").get("format", "bigwig")).strip().lower()


def mutation_track_patterns(config: dict[str, Any], results_dir: str) -> list[str]:
    mut_types = parse_configured_mut_types(config, "read_mutation_counts")
    fmt = track_format_setting(config)
    outputs: list[str] = []
    if fmt in {"tdf", "both"}:
        for mt in mut_types:
            for k in range(6):
                for strand in ("pos", "min"):
                    outputs.append(
                        f"{results_dir}/tracks/mutation_stratified/{{sample}}.{mt}.{k}.{strand}.tdf"
                    )
    if fmt in {"bigwig", "both"}:
        for mt in mut_types:
            for k in range(6):
                for strand in ("pos", "min"):
                    outputs.append(
                        f"{results_dir}/tracks/mutation_stratified/bigwig/{{sample}}.{mt}.{k}.{strand}.bw"
                    )
    return outputs


def mutation_track_targets(
    config: dict[str, Any], samples: list[dict[str, str]], results_dir: str
) -> list[str]:
    if not _enabled(config, "mutation_tracks"):
        return []
    patterns = mutation_track_patterns(config, results_dir)
    targets = [
        pattern.format(sample=sample)
        for sample in sample_ids(samples)
        for pattern in patterns
    ]
    fmt = track_format_setting(config)
    emit_session = bool(_module(config, "mutation_tracks").get("emit_igv_session", True))
    if fmt in {"bigwig", "both"} and emit_session:
        targets.append(f"{results_dir}/tracks/mutation_stratified/bigwig/igv_session.xml")
    return targets


def nrseq_multiqc_targets(results_dir: str) -> list[str]:
    return [
        f"{results_dir}/qc/nrseq/nrseq_general_stats_mqc.yaml",
        f"{results_dir}/qc/nrseq/nrseq_mut_spectrum_mqc.yaml",
        f"{results_dir}/qc/nrseq/nrseq_read_muts_mqc.yaml",
    ]


def nrseq_fc_summary_targets(
    config: dict[str, Any], samples: list[dict[str, str]], results_dir: str
) -> list[str]:
    modes = []
    for mode in ("genes", "exons", "transcripts", "exonic_bins", "three_prime_utr"):
        if nrseq_feature_enabled(config, mode):
            modes.append(mode)
    return [
        f"{results_dir}/features/{mode}/{sample}/{sample}.featureCounts.summary"
        for mode in modes
        for sample in sample_ids(samples)
    ]


def nrseq_control_samples(samples: list[dict[str, str]]) -> list[str]:
    return samples_by_library_type(samples, "negative_control")


def normalization_mode_source(config: dict[str, Any]) -> str:
    """Resolve whether track normalization uses exon counts, gene counts, or none."""
    mt_cfg = _module(config, "mutation_tracks")
    if not _enabled(config, "mutation_tracks") or not bool(mt_cfg.get("normalize", True)):
        return "none"
    use_exons = bool(mt_cfg.get("use_exons_only", True))
    if use_exons and nrseq_feature_enabled(config, "exons"):
        return "exons"
    if nrseq_feature_enabled(config, "genes"):
        return "genes"
    if nrseq_feature_enabled(config, "exons"):
        return "exons"
    return "none"


def nrseq_needs_fc_genes(config: dict[str, Any]) -> bool:
    return nrseq_feature_enabled(config, "genes") or (
        normalization_mode_source(config) == "genes"
    )


def nrseq_needs_fc_exons(config: dict[str, Any]) -> bool:
    return nrseq_feature_enabled(config, "exons") or (
        normalization_mode_source(config) == "exons"
    )
