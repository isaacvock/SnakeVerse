from params import render_tool_params, resource_value, tool_extra
from samples import fastqc_input_fastq


rule fastqc:
    input:
        lambda wildcards: fastqc_input_fastq(
            config, SAMPLES, wildcards.unit, wildcards.read, RESULTS_DIR
        )
    output:
        directory(f"{RESULTS_DIR}/qc/fastqc/{{unit}}.{{read}}")
    log:
        f"{RESULTS_DIR}/logs/fastqc/{{unit}}.{{read}}.log"
    threads:
        int(resource_value(config, "fastqc", "threads", 2))
    resources:
        mem_mb=int(resource_value(config, "fastqc", "mem_mb", 8000)),
        runtime_min=int(resource_value(config, "fastqc", "runtime_min", 240))
    conda:
        workflow_file("envs/fastqc.yaml")
    params:
        rendered=lambda wildcards: render_tool_params(config, "fastqc"),
        extra=lambda wildcards: tool_extra(config, "fastqc")
    shell:
        """
        set -euo pipefail
        mkdir -p {output} $(dirname {log})
        fastqc --threads {threads} {params.rendered} {params.extra} --outdir {output} {input} > {log} 2>&1
        """
