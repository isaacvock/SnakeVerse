from oligo import (
    oligo_counts_mode,
    oligo_umi_enabled,
    render_oligo_sample_args,
)
from params import resource_value
from refs import genome_fasta
from samples import processed_sample_layout
import shlex


rule oligo_counts_sample:
    input:
        bam=lambda wildcards: raw_bam_path(wildcards.sample),
        bai=lambda wildcards: raw_bai_path(wildcards.sample)
    output:
        counts=temp(f"{RESULTS_DIR}/counts/oligo_counts/per_sample/{{sample}}.counts.tsv.gz"),
        summary=temp(f"{RESULTS_DIR}/qc/oligo_counts/per_sample/{{sample}}.summary.tsv")
    wildcard_constraints:
        sample="[^/]+"
    log:
        f"{RESULTS_DIR}/logs/oligo_counts/sample.{{sample}}.log"
    threads:
        int(resource_value(config, "oligo_counts", "threads", 2))
    resources:
        mem_mb=int(resource_value(config, "oligo_counts", "mem_mb", 8000)),
        runtime_min=int(resource_value(config, "oligo_counts", "runtime_min", 240))
    conda:
        workflow_file("envs/oligo_counts.yaml")
    params:
        script=lambda wildcards: workflow_file("scripts/count_oligos.py"),
        rendered=lambda wildcards: render_oligo_sample_args(
            config, processed_sample_layout(config, SAMPLES, wildcards.sample)
        )
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.counts:q}) $(dirname {output.summary:q}) $(dirname {log:q})
        python {params.script:q} sample \
            --bam {input.bam:q} \
            --sample {wildcards.sample:q} \
            {params.rendered} \
            --out-counts {output.counts:q} \
            --out-summary {output.summary:q} > {log:q} 2>&1
        """


_OLIGO_MERGE_OUTS = {
    "construct_counts": f"{RESULTS_DIR}/counts/oligo_counts/construct_counts.tsv",
    "summary": f"{RESULTS_DIR}/qc/oligo_counts/oligo_counts_summary.tsv",
}
if oligo_umi_enabled(config):
    _OLIGO_MERGE_OUTS["read_counts"] = (
        f"{RESULTS_DIR}/counts/oligo_counts/construct_read_counts.tsv"
    )
if oligo_counts_mode(config) == "fragment_span":
    _OLIGO_MERGE_OUTS["span_counts"] = (
        f"{RESULTS_DIR}/counts/oligo_counts/fragment_span_counts.tsv.gz"
    )


rule merge_oligo_counts:
    input:
        counts=[
            f"{RESULTS_DIR}/counts/oligo_counts/per_sample/{sample}.counts.tsv.gz"
            for sample in SAMPLE_IDS
        ],
        summaries=[
            f"{RESULTS_DIR}/qc/oligo_counts/per_sample/{sample}.summary.tsv"
            for sample in SAMPLE_IDS
        ],
        fasta=lambda wildcards: [genome_fasta(config)] if genome_fasta(config) else []
    output:
        **_OLIGO_MERGE_OUTS
    log:
        f"{RESULTS_DIR}/logs/oligo_counts/merge.log"
    threads: 2
    resources:
        mem_mb=int(resource_value(config, "oligo_counts", "mem_mb", 8000)),
        runtime_min=int(resource_value(config, "oligo_counts", "runtime_min", 240))
    conda:
        workflow_file("envs/oligo_counts.yaml")
    params:
        script=lambda wildcards: workflow_file("scripts/count_oligos.py"),
        fasta_arg=lambda wildcards, input: (
            f"--fasta {shlex.quote(str(input.fasta[0]))}"
            if len(input.fasta) > 0
            else ""
        ),
        samples_arg=lambda wildcards: " ".join(shlex.quote(s) for s in SAMPLE_IDS),
        read_out_arg=lambda wildcards, output: (
            f"--out-read-counts {shlex.quote(str(output.read_counts))}"
            if hasattr(output, "read_counts")
            else ""
        ),
        span_out_arg=lambda wildcards, output: (
            f"--out-span-counts {shlex.quote(str(output.span_counts))}"
            if hasattr(output, "span_counts")
            else ""
        )
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.construct_counts:q}) $(dirname {output.summary:q}) $(dirname {log:q})
        python {params.script:q} merge \
            {params.fasta_arg} \
            --samples {params.samples_arg} \
            --sample-counts {input.counts:q} \
            --sample-summaries {input.summaries:q} \
            --out-construct-counts {output.construct_counts:q} \
            {params.read_out_arg} \
            {params.span_out_arg} \
            --out-summary {output.summary:q} > {log:q} 2>&1
        """
