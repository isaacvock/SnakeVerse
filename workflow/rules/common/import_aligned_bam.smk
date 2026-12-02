from params import resource_value
from samples import sample_bam_inputs


rule stage_aligned_bam:
    input:
        bams=lambda wildcards: sample_bam_inputs(SAMPLES, wildcards.sample)
    output:
        bam=f"{RESULTS_DIR}/bam/raw/{{sample}}.bam",
        bai=f"{RESULTS_DIR}/bam/raw/{{sample}}.bam.bai"
    log:
        f"{RESULTS_DIR}/logs/samtools/stage_aligned_bam.{{sample}}.log"
    threads:
        int(resource_value(config, "samtools_sort", "threads", 8))
    resources:
        mem_mb=int(resource_value(config, "samtools_sort", "mem_mb", 64000)),
        runtime_min=int(resource_value(config, "samtools_sort", "runtime_min", 240))
    conda:
        workflow_file("envs/samtools.yaml")
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.bam:q}) $(dirname {log:q})
        inputs=({input.bams:q})
        if [ "${{#inputs[@]}}" -gt 1 ]; then
            tmp_merged=$(mktemp --tmpdir=$(dirname {output.bam:q}) {wildcards.sample}.merge.XXXXXX.bam)
            trap 'rm -f "$tmp_merged"' EXIT
            samtools merge -@ {threads} -f "$tmp_merged" {input.bams:q} > {log:q} 2>&1
            samtools sort -@ {threads} -o {output.bam:q} "$tmp_merged" >> {log:q} 2>&1
        else
            samtools sort -@ {threads} -o {output.bam:q} "${{inputs[0]}}" > {log:q} 2>&1
        fi
        samtools index -@ {threads} {output.bam:q} {output.bai:q} >> {log:q} 2>&1
        """
