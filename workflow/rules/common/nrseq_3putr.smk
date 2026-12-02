from nrseq import (
    render_nrseq_3utr_make_args,
    sample_3utr_bedgraph_flags,
    sample_3utr_informative_flag,
    sample_is_paired_for_nrseq,
    three_prime_utr_mode,
    three_prime_utr_settings,
)
from params import resource_value


rule extract_informative_3utr_mate:
    input:
        bam=lambda wildcards: final_bam_path(wildcards.sample),
        bai=lambda wildcards: final_bai_path(wildcards.sample)
    output:
        bam=temp(f"{RESULTS_DIR}/features/three_prime_utr/informative/{{sample}}.bam")
    wildcard_constraints:
        sample="[^/]+"
    log:
        f"{RESULTS_DIR}/logs/nrseq/informative_3utr_mate.{{sample}}.log"
    threads:
        int(resource_value(config, "samtools_filter", "threads", 8))
    resources:
        mem_mb=int(resource_value(config, "samtools_filter", "mem_mb", 64000)),
        runtime_min=int(resource_value(config, "samtools_filter", "runtime_min", 240))
    conda:
        workflow_file("envs/samtools.yaml")
    params:
        flag=lambda wildcards: sample_3utr_informative_flag(SAMPLES, wildcards.sample)
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.bam:q}) $(dirname {log:q})
        samtools view -@ {threads} -hb -f {params.flag} -o {output.bam:q} {input.bam:q} > {log:q} 2>&1
        """


if three_prime_utr_mode(config) == "denovo":
    rule bam_to_3pend_bg:
        input:
            bam=lambda wildcards: (
                f"{RESULTS_DIR}/features/three_prime_utr/informative/{wildcards.sample}.bam"
                if sample_is_paired_for_nrseq(config, SAMPLES, wildcards.sample)
                else final_bam_path(wildcards.sample)
            )
        output:
            bg=temp(f"{RESULTS_DIR}/features/three_prime_utr/bedgraph/{{sample}}.{{strand}}.bg")
        wildcard_constraints:
            sample="[^/]+",
            strand="plus|minus"
        log:
            f"{RESULTS_DIR}/logs/nrseq/bam_to_3pend_bg.{{sample}}.{{strand}}.log"
        threads:
            int(resource_value(config, "nrseq_3utr", "threads", 2))
        resources:
            mem_mb=int(resource_value(config, "nrseq_3utr", "mem_mb", 64000)),
            runtime_min=int(resource_value(config, "nrseq_3utr", "runtime_min", 240))
        conda:
            workflow_file("envs/bedtools.yaml")
        params:
            bg_flags=lambda wildcards: sample_3utr_bedgraph_flags(
                config, SAMPLES, wildcards.sample, wildcards.strand
            ),
            cutoff=lambda wildcards: int(
                three_prime_utr_settings(config).get("coverage_cutoff", 10)
            )
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.bg:q}) $(dirname {log:q})
            genomeCoverageBed -ibam {input.bam:q} -bg {params.bg_flags} 2> {log:q} \
                | awk -v T={params.cutoff} -v OFS='\\t' '$4>=T' \
                | LC_COLLATE=C sort -k1,1 -k2,2n > {output.bg:q}
            """

    rule merge_3pend_bg:
        input:
            bgs=lambda wildcards: [
                f"{RESULTS_DIR}/features/three_prime_utr/bedgraph/{sample}.{wildcards.strand}.bg"
                for sample in SAMPLE_IDS
            ]
        output:
            bg=temp(f"{RESULTS_DIR}/features/three_prime_utr/merged/merged_3pend_{{strand}}.bg")
        wildcard_constraints:
            strand="plus|minus"
        log:
            f"{RESULTS_DIR}/logs/nrseq/merge_3pend_bg.{{strand}}.log"
        threads:
            int(resource_value(config, "nrseq_3utr", "threads", 2))
        resources:
            mem_mb=int(resource_value(config, "nrseq_3utr", "mem_mb", 64000)),
            runtime_min=int(resource_value(config, "nrseq_3utr", "runtime_min", 240))
        conda:
            workflow_file("envs/bedtools.yaml")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.bg:q}) $(dirname {log:q})
            non_empty=()
            for f in {input.bgs:q}; do
                if [ -s "$f" ]; then
                    non_empty+=("$f")
                fi
            done
            if [ "${{#non_empty[@]}}" -eq 0 ]; then
                : > {output.bg:q}
                : > {log:q}
            elif [ "${{#non_empty[@]}}" -eq 1 ]; then
                LC_COLLATE=C sort -k1,1 -k2,2n "${{non_empty[0]}}" > {output.bg:q} 2> {log:q}
            else
                bedtools unionbedg -i "${{non_empty[@]}}" 2> {log:q} \
                    | awk 'BEGIN{{OFS="\\t"}}{{s=0; for(i=4;i<=NF;i++) s+=$i; print $1,$2,$3,s}}' \
                    | LC_COLLATE=C sort -k1,1 -k2,2n > {output.bg:q} 2>> {log:q}
            fi
            """

    rule cluster_PAS_bedtools:
        input:
            bg=f"{RESULTS_DIR}/features/three_prime_utr/merged/merged_3pend_{{strand}}.bg"
        output:
            bg=temp(f"{RESULTS_DIR}/features/three_prime_utr/clusters/bedtools_clusters_{{strand}}.bg")
        wildcard_constraints:
            strand="plus|minus"
        log:
            f"{RESULTS_DIR}/logs/nrseq/cluster_PAS.{{strand}}.log"
        threads:
            int(resource_value(config, "nrseq_3utr", "threads", 2))
        resources:
            mem_mb=int(resource_value(config, "nrseq_3utr", "mem_mb", 64000)),
            runtime_min=int(resource_value(config, "nrseq_3utr", "runtime_min", 240))
        conda:
            workflow_file("envs/bedtools.yaml")
        params:
            distance=lambda wildcards: int(
                three_prime_utr_settings(config).get("cluster_distance_bp", 100)
            )
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.bg:q}) $(dirname {log:q})
            if [ ! -s {input.bg:q} ]; then
                : > {output.bg:q}
                : > {log:q}
            else
                bedtools cluster -d {params.distance} -i {input.bg:q} > {output.bg:q} 2> {log:q}
            fi
            """

    rule summarise_PAS_clusters:
        input:
            bg=f"{RESULTS_DIR}/features/three_prime_utr/clusters/bedtools_clusters_{{strand}}.bg"
        output:
            bg=f"{RESULTS_DIR}/features/three_prime_utr/clusters/summarise_clusters_{{strand}}.bg"
        wildcard_constraints:
            strand="plus|minus"
        log:
            f"{RESULTS_DIR}/logs/nrseq/summarise_PAS.{{strand}}.log"
        threads:
            int(resource_value(config, "nrseq_3utr", "threads", 2))
        resources:
            mem_mb=int(resource_value(config, "nrseq_3utr", "mem_mb", 64000)),
            runtime_min=int(resource_value(config, "nrseq_3utr", "runtime_min", 240))
        conda:
            workflow_file("envs/bedtools.yaml")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.bg:q}) $(dirname {log:q})
            if [ ! -s {input.bg:q} ]; then
                : > {output.bg:q}
                : > {log:q}
            else
                awk 'BEGIN{{OFS="\\t"}} {{$4 *= ($3 - $2); print}}' {input.bg:q} \
                    | bedtools groupby -g 1,5 -c 2,3,4 -o min,max,sum -i - > {output.bg:q} 2> {log:q}
            fi
            """

    rule make_threepUTR_gtf:
        input:
            minus=f"{RESULTS_DIR}/features/three_prime_utr/clusters/summarise_clusters_minus.bg",
            plus=f"{RESULTS_DIR}/features/three_prime_utr/clusters/summarise_clusters_plus.bg",
            gtf=lambda wildcards: config["reference"]["gtf"],
            fasta=lambda wildcards: config["reference"]["fasta"]
        output:
            gtf=f"{RESULTS_DIR}/reference/three_prime_utr/{GENOME_SLUG}.denovo_3utr.gtf"
        log:
            f"{RESULTS_DIR}/logs/nrseq/make_threepUTR_gtf.log"
        threads:
            int(resource_value(config, "nrseq_3utr", "threads", 2))
        resources:
            mem_mb=int(resource_value(config, "nrseq_3utr", "mem_mb", 64000)),
            runtime_min=int(resource_value(config, "nrseq_3utr", "runtime_min", 240))
        conda:
            workflow_file("envs/nrseq_3utr.yaml")
        params:
            script=lambda wildcards: workflow_file("scripts/make_3pgtf.R"),
            rendered=lambda wildcards: render_nrseq_3utr_make_args(config, len(SAMPLE_IDS))
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.gtf:q}) $(dirname {log:q})
            Rscript {params.script:q} \
                --bed_minus {input.minus:q} \
                --bed_plus {input.plus:q} \
                --gtf {input.gtf:q} \
                --fasta {input.fasta:q} \
                --output {output.gtf:q} \
                {params.rendered} > {log:q} 2>&1
            """
else:
    rule annotate_threepUTR_gtf:
        input:
            gtf=lambda wildcards: config["reference"]["gtf"]
        output:
            gtf=f"{RESULTS_DIR}/reference/three_prime_utr/{GENOME_SLUG}.annotated_3utr.gtf"
        log:
            f"{RESULTS_DIR}/logs/nrseq/annotate_threepUTR_gtf.log"
        threads:
            int(resource_value(config, "nrseq_3utr", "threads", 2))
        resources:
            mem_mb=int(resource_value(config, "nrseq_3utr", "mem_mb", 64000)),
            runtime_min=int(resource_value(config, "nrseq_3utr", "runtime_min", 240))
        conda:
            workflow_file("envs/nrseq_3utr.yaml")
        params:
            script=lambda wildcards: workflow_file("scripts/annotate_3pgtf.R")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.gtf:q}) $(dirname {log:q})
            Rscript {params.script:q} \
                --gtf {input.gtf:q} \
                --output {output.gtf:q} > {log:q} 2>&1
            """
