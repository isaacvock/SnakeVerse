from mutprof import anomaly_targets
from nrseq import (
    ezbakr_table_targets,
    mutation_track_targets,
    nrseq_fc_summary_targets,
    nrseq_feature_enabled,
    nrseq_multiqc_targets,
    site_mutation_targets,
    three_prime_utr_gtf_path,
)
from samples import (
    bam_qc_targets,
    bigwig_targets,
    demultiplexing_active,
    filtered_bam_targets,
    input_fastqc_targets,
    input_stage,
    markdup_bam_targets,
    pool_ids,
    pre_dedup_bam_targets,
    pre_dedup_qc_targets,
    raw_bam_targets,
    sample_ids,
    transcriptome_bam_targets,
    trimmed_fastq_targets,
    umi_dedup_bam_targets,
)


NRSEQ_TARGETS = []
_IS_ALIGNED_BAM = input_stage(config) == "aligned_bam"

if not _IS_ALIGNED_BAM:
    if module_enabled("fastq_qc"):
        NRSEQ_TARGETS.extend(input_fastqc_targets(config, SAMPLES, RESULTS_DIR))

    if demultiplexing_active(config):
        NRSEQ_TARGETS.extend(
            f"{RESULTS_DIR}/qc/cutadapt/demultiplex.{pool}.json"
            for pool in pool_ids(SAMPLES, barcoded_only=True)
        )

    if module_enabled("trimming"):
        NRSEQ_TARGETS.extend(trimmed_fastq_targets(SAMPLES, RESULTS_DIR, config))

    if module_enabled("alignment"):
        NRSEQ_TARGETS.extend(raw_bam_targets(SAMPLES, RESULTS_DIR))
else:
    NRSEQ_TARGETS.extend(raw_bam_targets(SAMPLES, RESULTS_DIR))

if module_enabled("mark_duplicates"):
    NRSEQ_TARGETS.extend(markdup_bam_targets(SAMPLES, RESULTS_DIR))

if module_enabled("bam_filter") and not module_enabled("umi_deduplication"):
    NRSEQ_TARGETS.extend(filtered_bam_targets(SAMPLES, RESULTS_DIR))

if module_enabled("umi_deduplication"):
    NRSEQ_TARGETS.extend(pre_dedup_bam_targets(SAMPLES, RESULTS_DIR))
    NRSEQ_TARGETS.extend(umi_dedup_bam_targets(SAMPLES, RESULTS_DIR))
    NRSEQ_TARGETS.extend(pre_dedup_qc_targets(SAMPLES, RESULTS_DIR))
    NRSEQ_TARGETS.extend(
        f"{RESULTS_DIR}/qc/umi_tools/{sample}{suffix}"
        for sample in sample_ids(SAMPLES)
        for suffix in (
            "_edit_distance.tsv",
            "_per_umi.tsv",
            "_per_umi_per_position.tsv",
        )
    )

if module_enabled("bam_qc"):
    NRSEQ_TARGETS.extend(bam_qc_targets(SAMPLES, RESULTS_DIR))

if gene_count_mode_enabled("standard"):
    NRSEQ_TARGETS.append(f"{RESULTS_DIR}/counts/featurecounts/gene_counts.txt")

if gene_count_mode_enabled("exon_strict"):
    NRSEQ_TARGETS.append(f"{RESULTS_DIR}/counts/featurecounts/exon_strict_counts.txt")

if gene_count_mode_enabled("full_gene"):
    NRSEQ_TARGETS.append(f"{RESULTS_DIR}/counts/featurecounts/full_gene_counts.txt")

if not _IS_ALIGNED_BAM and module_settings("alignment").get("transcriptome_bam", False):
    NRSEQ_TARGETS.extend(transcriptome_bam_targets(SAMPLES, RESULTS_DIR))

if salmon_result_enabled("isoform_results"):
    NRSEQ_TARGETS.extend(
        f"{RESULTS_DIR}/counts/salmon/{sample}/quant.sf" for sample in SAMPLE_IDS
    )

if salmon_result_enabled("gene_results"):
    NRSEQ_TARGETS.extend(
        f"{RESULTS_DIR}/counts/salmon/{sample}/quant.genes.sf" for sample in SAMPLE_IDS
    )

if rsem_result_enabled("isoform_results"):
    NRSEQ_TARGETS.extend(
        f"{RESULTS_DIR}/counts/rsem/{sample}/{sample}.isoforms.results"
        for sample in SAMPLE_IDS
    )

if rsem_result_enabled("gene_results"):
    NRSEQ_TARGETS.extend(
        f"{RESULTS_DIR}/counts/rsem/{sample}/{sample}.genes.results"
        for sample in SAMPLE_IDS
    )

if module_enabled("coverage"):
    NRSEQ_TARGETS.extend(bigwig_targets(SAMPLES, RESULTS_DIR))

if nrseq_feature_enabled(config, "three_prime_utr"):
    NRSEQ_TARGETS.append(three_prime_utr_gtf_path(config, RESULTS_DIR, GENOME_SLUG))

if module_enabled("anomaly_calling"):
    NRSEQ_TARGETS.extend(anomaly_targets(RESULTS_DIR))

NRSEQ_TARGETS.extend(ezbakr_table_targets(config, SAMPLES, RESULTS_DIR))
NRSEQ_TARGETS.extend(site_mutation_targets(config, RESULTS_DIR))
NRSEQ_TARGETS.extend(mutation_track_targets(config, SAMPLES, RESULTS_DIR))

MULTIQC_INPUTS.extend(NRSEQ_TARGETS)
MULTIQC_INPUTS.extend(nrseq_fc_summary_targets(config, SAMPLES, RESULTS_DIR))
if module_enabled("multiqc") and module_enabled("read_mutation_counts"):
    MULTIQC_INPUTS.extend(nrseq_multiqc_targets(RESULTS_DIR))

if module_enabled("multiqc"):
    NRSEQ_TARGETS.append(f"{RESULTS_DIR}/multiqc/multiqc_report.html")

ASSAY_TARGETS.extend(NRSEQ_TARGETS)

include: workflow_file("rules/common/rna_quantification.smk")
include: workflow_file("rules/common/mutational_profiling.smk")
if nrseq_feature_enabled(config, "three_prime_utr"):
    include: workflow_file("rules/common/nrseq_3putr.smk")
include: workflow_file("rules/common/nrseq_features.smk")
include: workflow_file("rules/common/nrseq.smk")
