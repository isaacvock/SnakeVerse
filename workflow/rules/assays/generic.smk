from oligo import oligo_counts_targets
from samples import (
    bam_qc_targets,
    bigwig_targets,
    demultiplexing_active,
    filtered_bam_targets,
    input_fastqc_targets,
    markdup_bam_targets,
    pool_ids,
    pre_dedup_bam_targets,
    pre_dedup_qc_targets,
    raw_bam_targets,
    sample_ids,
    trimmed_fastq_targets,
    umi_dedup_bam_targets,
)


GENERIC_TARGETS = []

if module_enabled("fastq_qc"):
    GENERIC_TARGETS.extend(input_fastqc_targets(config, SAMPLES, RESULTS_DIR))

if demultiplexing_active(config):
    GENERIC_TARGETS.extend(
        f"{RESULTS_DIR}/qc/cutadapt/demultiplex.{pool}.json"
        for pool in pool_ids(SAMPLES, barcoded_only=True)
    )

if module_enabled("trimming"):
    GENERIC_TARGETS.extend(trimmed_fastq_targets(SAMPLES, RESULTS_DIR, config))

if module_enabled("alignment"):
    GENERIC_TARGETS.extend(raw_bam_targets(SAMPLES, RESULTS_DIR))

if module_enabled("mark_duplicates"):
    GENERIC_TARGETS.extend(markdup_bam_targets(SAMPLES, RESULTS_DIR))

if module_enabled("bam_filter") and not module_enabled("umi_deduplication"):
    GENERIC_TARGETS.extend(filtered_bam_targets(SAMPLES, RESULTS_DIR))

if module_enabled("umi_deduplication"):
    GENERIC_TARGETS.extend(pre_dedup_bam_targets(SAMPLES, RESULTS_DIR))
    GENERIC_TARGETS.extend(umi_dedup_bam_targets(SAMPLES, RESULTS_DIR))
    GENERIC_TARGETS.extend(pre_dedup_qc_targets(SAMPLES, RESULTS_DIR))
    GENERIC_TARGETS.extend(
        f"{RESULTS_DIR}/qc/umi_tools/{sample}{suffix}"
        for sample in sample_ids(SAMPLES)
        for suffix in (
            "_edit_distance.tsv",
            "_per_umi.tsv",
            "_per_umi_per_position.tsv",
        )
    )

if module_enabled("bam_qc"):
    GENERIC_TARGETS.extend(bam_qc_targets(SAMPLES, RESULTS_DIR))

if module_enabled("oligo_counts"):
    GENERIC_TARGETS.extend(oligo_counts_targets(config, RESULTS_DIR))

if module_enabled("coverage"):
    GENERIC_TARGETS.extend(bigwig_targets(SAMPLES, RESULTS_DIR))

MULTIQC_INPUTS.extend(GENERIC_TARGETS)

if module_enabled("multiqc"):
    GENERIC_TARGETS.append(f"{RESULTS_DIR}/multiqc/multiqc_report.html")

ASSAY_TARGETS.extend(GENERIC_TARGETS)
