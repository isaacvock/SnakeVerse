from nrseq import (
    nrseq_feature_enabled,
    nrseq_needs_fc_exons,
    nrseq_needs_fc_genes,
    nrseq_tec_end_overhang,
    render_nrseq_fc_args,
    render_nrseq_junction_args,
    resolve_nrseq_tec_mode,
    sample_is_paired_for_nrseq,
    three_prime_utr_gtf_path,
)
from params import resource_value
from samples import sample_strandedness


if nrseq_feature_enabled(config, "exonic_bins"):
    rule flatten_gtf_for_nrseq:
        input:
            gtf=lambda wildcards: config["reference"]["gtf"]
        output:
            flat_gtf=f"{RESULTS_DIR}/reference/annotation/{GENOME_SLUG}.flat.gtf"
        log:
            f"{RESULTS_DIR}/logs/nrseq/flatten_annotation.{GENOME_SLUG}.log"
        threads:
            int(resource_value(config, "nrseq_flatten", "threads", 2))
        resources:
            mem_mb=int(resource_value(config, "nrseq_flatten", "mem_mb", 8000)),
            runtime_min=int(resource_value(config, "nrseq_flatten", "runtime_min", 240))
        conda:
            workflow_file("envs/mutational_profiling.yaml")
        params:
            script=lambda wildcards: workflow_file("scripts/flatten_annotation.py")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.flat_gtf:q}) $(dirname {log:q})
            python {params.script:q} -g {input.gtf:q} -o {output.flat_gtf:q} > {log:q} 2>&1
            """


if nrseq_needs_fc_genes(config):
    rule nrseq_fc_genes:
        input:
            bam=f"{RESULTS_DIR}/mutations/tmp/{{sample}}.qname.bam",
            gtf=lambda wildcards: config["reference"]["gtf"]
        output:
            counts=f"{RESULTS_DIR}/features/genes/{{sample}}/{{sample}}.featureCounts",
            summary=f"{RESULTS_DIR}/features/genes/{{sample}}/{{sample}}.featureCounts.summary",
            core=temp(f"{RESULTS_DIR}/features/genes/{{sample}}.core.tsv")
        wildcard_constraints:
            sample="[^/]+"
        log:
            f"{RESULTS_DIR}/logs/nrseq/fc_genes.{{sample}}.log"
        threads:
            int(resource_value(config, "featurecounts", "threads", 20))
        resources:
            mem_mb=int(resource_value(config, "featurecounts", "mem_mb", 64000)),
            runtime_min=int(resource_value(config, "featurecounts", "runtime_min", 240))
        conda:
            workflow_file("envs/subread.yaml")
        params:
            rendered=lambda wildcards: render_nrseq_fc_args(
                config, SAMPLES, wildcards.sample, "genes"
            )
        shell:
            """
            set -euo pipefail
            outdir=$(dirname {output.counts:q})
            mkdir -p "$outdir" $(dirname {output.core:q}) $(dirname {log:q})
            featureCounts -T {threads} -a {input.gtf:q} -o {output.counts:q} \
                --Rpath "$outdir" {params.rendered} {input.bam:q} > {log:q} 2>&1
            mv "$outdir/$(basename {input.bam:q}).featureCounts" {output.core:q}
            """


if nrseq_needs_fc_exons(config):
    rule nrseq_fc_exons:
        input:
            bam=f"{RESULTS_DIR}/mutations/tmp/{{sample}}.qname.bam",
            gtf=lambda wildcards: config["reference"]["gtf"]
        output:
            counts=f"{RESULTS_DIR}/features/exons/{{sample}}/{{sample}}.featureCounts",
            summary=f"{RESULTS_DIR}/features/exons/{{sample}}/{{sample}}.featureCounts.summary",
            jcounts=f"{RESULTS_DIR}/features/exons/{{sample}}/{{sample}}.featureCounts.jcounts",
            core=temp(f"{RESULTS_DIR}/features/exons/{{sample}}.core.tsv")
        wildcard_constraints:
            sample="[^/]+"
        log:
            f"{RESULTS_DIR}/logs/nrseq/fc_exons.{{sample}}.log"
        threads:
            int(resource_value(config, "featurecounts", "threads", 20))
        resources:
            mem_mb=int(resource_value(config, "featurecounts", "mem_mb", 64000)),
            runtime_min=int(resource_value(config, "featurecounts", "runtime_min", 240))
        conda:
            workflow_file("envs/subread.yaml")
        params:
            rendered=lambda wildcards: render_nrseq_fc_args(
                config, SAMPLES, wildcards.sample, "exons"
            )
        shell:
            """
            set -euo pipefail
            outdir=$(dirname {output.counts:q})
            mkdir -p "$outdir" $(dirname {output.core:q}) $(dirname {log:q})
            featureCounts -T {threads} -a {input.gtf:q} -o {output.counts:q} \
                --Rpath "$outdir" {params.rendered} {input.bam:q} > {log:q} 2>&1
            mv "$outdir/$(basename {input.bam:q}).featureCounts" {output.core:q}
            """


if nrseq_feature_enabled(config, "transcripts"):
    rule nrseq_fc_transcripts:
        input:
            bam=f"{RESULTS_DIR}/mutations/tmp/{{sample}}.qname.bam",
            gtf=lambda wildcards: config["reference"]["gtf"]
        output:
            counts=f"{RESULTS_DIR}/features/transcripts/{{sample}}/{{sample}}.featureCounts",
            summary=f"{RESULTS_DIR}/features/transcripts/{{sample}}/{{sample}}.featureCounts.summary",
            core=temp(f"{RESULTS_DIR}/features/transcripts/{{sample}}.core.tsv")
        wildcard_constraints:
            sample="[^/]+"
        log:
            f"{RESULTS_DIR}/logs/nrseq/fc_transcripts.{{sample}}.log"
        threads:
            int(resource_value(config, "featurecounts", "threads", 20))
        resources:
            mem_mb=int(resource_value(config, "featurecounts", "mem_mb", 64000)),
            runtime_min=int(resource_value(config, "featurecounts", "runtime_min", 240))
        conda:
            workflow_file("envs/subread.yaml")
        params:
            rendered=lambda wildcards: render_nrseq_fc_args(
                config, SAMPLES, wildcards.sample, "transcripts"
            )
        shell:
            """
            set -euo pipefail
            outdir=$(dirname {output.counts:q})
            mkdir -p "$outdir" $(dirname {output.core:q}) $(dirname {log:q})
            featureCounts -T {threads} -a {input.gtf:q} -o {output.counts:q} \
                --Rpath "$outdir" {params.rendered} {input.bam:q} > {log:q} 2>&1
            mv "$outdir/$(basename {input.bam:q}).featureCounts" {output.core:q}
            """


if nrseq_feature_enabled(config, "exonic_bins"):
    rule nrseq_fc_exonbins:
        input:
            bam=f"{RESULTS_DIR}/mutations/tmp/{{sample}}.qname.bam",
            gtf=f"{RESULTS_DIR}/reference/annotation/{GENOME_SLUG}.flat.gtf"
        output:
            counts=f"{RESULTS_DIR}/features/exonic_bins/{{sample}}/{{sample}}.featureCounts",
            summary=f"{RESULTS_DIR}/features/exonic_bins/{{sample}}/{{sample}}.featureCounts.summary",
            core=temp(f"{RESULTS_DIR}/features/exonic_bins/{{sample}}.core.tsv")
        wildcard_constraints:
            sample="[^/]+"
        log:
            f"{RESULTS_DIR}/logs/nrseq/fc_exonbins.{{sample}}.log"
        threads:
            int(resource_value(config, "featurecounts", "threads", 20))
        resources:
            mem_mb=int(resource_value(config, "featurecounts", "mem_mb", 64000)),
            runtime_min=int(resource_value(config, "featurecounts", "runtime_min", 240))
        conda:
            workflow_file("envs/subread.yaml")
        params:
            rendered=lambda wildcards: render_nrseq_fc_args(
                config, SAMPLES, wildcards.sample, "exonic_bins"
            )
        shell:
            """
            set -euo pipefail
            outdir=$(dirname {output.counts:q})
            mkdir -p "$outdir" $(dirname {output.core:q}) $(dirname {log:q})
            featureCounts -T {threads} -a {input.gtf:q} -o {output.counts:q} \
                --Rpath "$outdir" {params.rendered} {input.bam:q} > {log:q} 2>&1
            mv "$outdir/$(basename {input.bam:q}).featureCounts" {output.core:q}
            """


if nrseq_feature_enabled(config, "three_prime_utr"):
    rule nrseq_fc_3utr:
        input:
            bam=lambda wildcards: (
                f"{RESULTS_DIR}/features/three_prime_utr/informative/{wildcards.sample}.bam"
                if sample_is_paired_for_nrseq(config, SAMPLES, wildcards.sample)
                else final_bam_path(wildcards.sample)
            ),
            gtf=three_prime_utr_gtf_path(config, RESULTS_DIR, GENOME_SLUG)
        output:
            counts=f"{RESULTS_DIR}/features/three_prime_utr/{{sample}}/{{sample}}.featureCounts",
            summary=f"{RESULTS_DIR}/features/three_prime_utr/{{sample}}/{{sample}}.featureCounts.summary",
            core=temp(f"{RESULTS_DIR}/features/three_prime_utr/{{sample}}.core.tsv")
        wildcard_constraints:
            sample="[^/]+"
        log:
            f"{RESULTS_DIR}/logs/nrseq/fc_3utr.{{sample}}.log"
        threads:
            int(resource_value(config, "featurecounts", "threads", 20))
        resources:
            mem_mb=int(resource_value(config, "featurecounts", "mem_mb", 64000)),
            runtime_min=int(resource_value(config, "featurecounts", "runtime_min", 240))
        conda:
            workflow_file("envs/subread.yaml")
        params:
            rendered=lambda wildcards: render_nrseq_fc_args(
                config, SAMPLES, wildcards.sample, "three_prime_utr"
            )
        shell:
            """
            set -euo pipefail
            outdir=$(dirname {output.counts:q})
            mkdir -p "$outdir" $(dirname {output.core:q}) $(dirname {log:q})
            featureCounts -T {threads} -a {input.gtf:q} -o {output.counts:q} \
                --Rpath "$outdir" {params.rendered} {input.bam:q} > {log:q} 2>&1
            mv "$outdir/$(basename {input.bam:q}).featureCounts" {output.core:q}
            """


if nrseq_feature_enabled(config, "tec"):
    if resolve_nrseq_tec_mode(config) == "transcriptome":
        rule nrseq_read_to_tec:
            input:
                bam=(
                    f"{RESULTS_DIR}/counts/rsem/{{sample}}/{{sample}}.transcript.bam"
                    if rsem_quant_enabled()
                    else QUANT_TX_BAM
                )
            output:
                table=temp(f"{RESULTS_DIR}/features/tec/{{sample}}.csv")
            wildcard_constraints:
                sample="[^/]+"
            log:
                f"{RESULTS_DIR}/logs/nrseq/tec.{{sample}}.log"
            threads:
                int(resource_value(config, "nrseq_tec", "threads", 8))
            resources:
                mem_mb=int(resource_value(config, "nrseq_tec", "mem_mb", 64000)),
                runtime_min=int(resource_value(config, "nrseq_tec", "runtime_min", 240))
            conda:
                workflow_file("envs/mutational_profiling.yaml")
            params:
                strandedness=lambda wildcards: sample_strandedness(SAMPLES, wildcards.sample),
                script=lambda wildcards: workflow_file("scripts/transcript_assignment.py")
            shell:
                """
                set -euo pipefail
                mkdir -p $(dirname {output.table:q}) $(dirname {log:q})
                python {params.script:q} \
                    -b {input.bam:q} \
                    -o {output.table:q} \
                    -s {params.strandedness:q} \
                    -t {threads} > {log:q} 2>&1
                """
    else:
        rule nrseq_read_to_tec:
            input:
                bam=f"{RESULTS_DIR}/mutations/tmp/{{sample}}.qname.bam",
                gtf=lambda wildcards: config["reference"]["gtf"]
            output:
                table=temp(f"{RESULTS_DIR}/features/tec/{{sample}}.csv")
            wildcard_constraints:
                sample="[^/]+"
            log:
                f"{RESULTS_DIR}/logs/nrseq/tec.{{sample}}.log"
            threads:
                int(resource_value(config, "nrseq_tec", "threads", 8))
            resources:
                mem_mb=int(resource_value(config, "nrseq_tec", "mem_mb", 64000)),
                runtime_min=int(resource_value(config, "nrseq_tec", "runtime_min", 240))
            conda:
                workflow_file("envs/mutational_profiling.yaml")
            params:
                strandedness=lambda wildcards: sample_strandedness(SAMPLES, wildcards.sample),
                end_overhang=lambda wildcards: nrseq_tec_end_overhang(config),
                script=lambda wildcards: workflow_file("scripts/genome_tec_assignment.py")
            shell:
                """
                set -euo pipefail
                mkdir -p $(dirname {output.table:q}) $(dirname {log:q})
                python {params.script:q} \
                    -b {input.bam:q} \
                    -g {input.gtf:q} \
                    -o {output.table:q} \
                    -s {params.strandedness:q} \
                    -t {threads} \
                    --end-overhang {params.end_overhang} > {log:q} 2>&1
                """


if nrseq_feature_enabled(config, "junctions"):
    rule nrseq_read_to_junctions:
        input:
            bam=f"{RESULTS_DIR}/mutations/tmp/{{sample}}.qname.bam"
        output:
            table=temp(f"{RESULTS_DIR}/features/junctions/{{sample}}.csv.gz")
        wildcard_constraints:
            sample="[^/]+"
        log:
            f"{RESULTS_DIR}/logs/nrseq/junctions.{{sample}}.log"
        threads:
            int(resource_value(config, "nrseq_junctions", "threads", 8))
        resources:
            mem_mb=int(resource_value(config, "nrseq_junctions", "mem_mb", 64000)),
            runtime_min=int(resource_value(config, "nrseq_junctions", "runtime_min", 240))
        conda:
            workflow_file("envs/mutational_profiling.yaml")
        params:
            rendered=lambda wildcards: render_nrseq_junction_args(config),
            script=lambda wildcards: workflow_file("scripts/junction_assignment.py")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.table:q}) $(dirname {log:q})
            python {params.script:q} \
                -b {input.bam:q} \
                -o {output.table:q} \
                -t {threads} \
                {params.rendered} > {log:q} 2>&1
            """
