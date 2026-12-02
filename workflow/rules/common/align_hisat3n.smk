from params import module_tool_extra, render_hisat3n_alignment, resource_value
from refs import (
    aligner_index_inputs,
    aligner_index_prefix,
    genome_gtf,
    hisat3n_base_change,
)
from samples import bowtie2_reads_arg, processed_sample_layout, sample_strandedness


if genome_gtf(config):
    rule hisat3n_splice_sites:
        input:
            gtf=lambda wildcards: genome_gtf(config)
        output:
            ss=f"{RESULTS_DIR}/reference/hisat3n/{GENOME_SLUG}.splice_sites.ss"
        log:
            f"{RESULTS_DIR}/logs/hisat3n/splice_sites.{GENOME_SLUG}.log"
        threads:
            int(resource_value(config, "hisat3n_splice_sites", "threads", 2))
        resources:
            mem_mb=int(resource_value(config, "hisat3n_splice_sites", "mem_mb", 8000)),
            runtime_min=int(resource_value(config, "hisat3n_splice_sites", "runtime_min", 240))
        conda:
            workflow_file("envs/hisat3n.yaml")
        params:
            script=lambda wildcards: workflow_file("scripts/extract_splice_sites.py")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.ss:q}) $(dirname {log:q})
            python {params.script:q} {input.gtf:q} > {output.ss:q} 2> {log:q}
            """


rule hisat3n_align:
    input:
        index=lambda wildcards: aligner_index_inputs(config, RESULTS_DIR, "hisat3n"),
        ss=(
            [f"{RESULTS_DIR}/reference/hisat3n/{GENOME_SLUG}.splice_sites.ss"]
            if genome_gtf(config)
            else []
        ),
        r1=alignment_r1,
        r2=alignment_r2
    output:
        bam=f"{RESULTS_DIR}/bam/raw/{{sample}}.bam",
        bai=f"{RESULTS_DIR}/bam/raw/{{sample}}.bam.bai",
        summary=f"{RESULTS_DIR}/qc/hisat3n/{{sample}}.summary.txt"
    log:
        f"{RESULTS_DIR}/logs/hisat3n/{{sample}}.log"
    threads:
        int(resource_value(config, "hisat3n", "threads", 20))
    resources:
        mem_mb=int(resource_value(config, "hisat3n", "mem_mb", 64000)),
        runtime_min=int(resource_value(config, "hisat3n", "runtime_min", 240))
    conda:
        workflow_file("envs/hisat3n.yaml")
    params:
        prefix=lambda wildcards: aligner_index_prefix(config, RESULTS_DIR, "hisat3n"),
        base_change=lambda wildcards: hisat3n_base_change(config),
        reads=lambda wildcards, input: bowtie2_reads_arg(input.r1, input.r2),
        ss_arg=lambda wildcards, input: (
            f"--known-splicesite-infile {input.ss[0]}" if len(input.ss) > 0 else ""
        ),
        rendered=lambda wildcards: render_hisat3n_alignment(
            config,
            sample_strandedness(SAMPLES, wildcards.sample),
            processed_sample_layout(config, SAMPLES, wildcards.sample) == "paired",
        ),
        extra=lambda wildcards: module_tool_extra(
            config, "alignment", "hisat3n", section="align"
        )
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.bam:q}) $(dirname {output.summary:q}) $(dirname {log:q})
        hisat-3n \
            --index {params.prefix:q} \
            -p {threads} \
            -q \
            {params.reads} \
            --base-change {params.base_change:q} \
            {params.ss_arg} \
            --new-summary \
            --summary-file {output.summary:q} \
            {params.rendered} \
            {params.extra} 2> {log:q} \
            | samtools sort -@ {threads} -o {output.bam:q} - 2>> {log:q}
        samtools index -@ {threads} {output.bam:q} {output.bai:q} 2>> {log:q}
        """
