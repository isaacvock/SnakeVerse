from params import render_tool_params, resource_value, tool_extra
from refs import aligner_index_marker, aligner_index_prefix, genome_fasta, star_gtf_arg


rule star_index:
    input:
        fasta=lambda wildcards: genome_fasta(config)
    output:
        touch(aligner_index_marker(config, RESULTS_DIR, "star"))
    log:
        f"{RESULTS_DIR}/logs/star/build_index.log"
    threads:
        int(resource_value(config, "star_index", "threads", 20))
    resources:
        mem_mb=int(resource_value(config, "star_index", "mem_mb", 64000)),
        runtime_min=int(resource_value(config, "star_index", "runtime_min", 240))
    conda:
        workflow_file("envs/star.yaml")
    params:
        genome_dir=lambda wildcards: aligner_index_prefix(config, RESULTS_DIR, "star"),
        gtf_arg=lambda wildcards: star_gtf_arg(config),
        rendered=lambda wildcards: render_tool_params(config, "star", section="index"),
        extra=lambda wildcards: tool_extra(config, "star", section="index")
    shell:
        """
        set -euo pipefail
        mkdir -p {params.genome_dir} $(dirname {log})
        STAR --runMode genomeGenerate \
            --runThreadN {threads} \
            --genomeDir {params.genome_dir} \
            --outFileNamePrefix {params.genome_dir}/ \
            --genomeFastaFiles {input.fasta} \
            {params.gtf_arg} {params.rendered} {params.extra} > {log} 2>&1
        """
