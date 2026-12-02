from params import module_tool_extra, render_tool_params, resource_value
from refs import (
    aligner_index_marker,
    aligner_index_prefix,
    genome_fasta,
    hisat3n_base_change,
    index_requires_build,
)


if index_requires_build(config, "hisat3n"):
    rule hisat3n_index:
        input:
            fasta=lambda wildcards: genome_fasta(config)
        output:
            marker=touch(aligner_index_marker(config, RESULTS_DIR, "hisat3n"))
        log:
            f"{RESULTS_DIR}/logs/hisat3n/index.{GENOME_SLUG}.log"
        threads:
            int(resource_value(config, "hisat3n_index", "threads", 20))
        resources:
            mem_mb=int(resource_value(config, "hisat3n_index", "mem_mb", 64000)),
            runtime_min=int(resource_value(config, "hisat3n_index", "runtime_min", 240))
        conda:
            workflow_file("envs/hisat3n.yaml")
        params:
            prefix=lambda wildcards: aligner_index_prefix(config, RESULTS_DIR, "hisat3n"),
            base_change=lambda wildcards: hisat3n_base_change(config),
            rendered=lambda wildcards: render_tool_params(
                config, "hisat3n", section="index", module="alignment"
            ),
            extra=lambda wildcards: module_tool_extra(
                config, "alignment", "hisat3n", section="index"
            )
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {params.prefix:q}) $(dirname {output.marker:q}) $(dirname {log:q})
            hisat-3n-build \
                --base-change {params.base_change:q} \
                -p {threads} \
                {params.rendered} \
                {params.extra} \
                {input.fasta:q} \
                {params.prefix:q} > {log:q} 2>&1
            """
