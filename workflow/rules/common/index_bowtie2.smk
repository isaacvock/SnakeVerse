from params import render_tool_params, resource_value, tool_extra
from refs import aligner_index_marker, aligner_index_prefix, genome_fasta


rule bowtie2_index:
    input:
        fasta=lambda wildcards: genome_fasta(config)
    output:
        touch(aligner_index_marker(config, RESULTS_DIR, "bowtie2"))
    log:
        f"{RESULTS_DIR}/logs/bowtie2/build_index.log"
    threads:
        int(resource_value(config, "bowtie2_index", "threads", 20))
    resources:
        mem_mb=int(resource_value(config, "bowtie2_index", "mem_mb", 64000)),
        runtime_min=int(resource_value(config, "bowtie2_index", "runtime_min", 240))
    conda:
        workflow_file("envs/bowtie2.yaml")
    params:
        prefix=lambda wildcards: aligner_index_prefix(config, RESULTS_DIR, "bowtie2"),
        rendered=lambda wildcards: render_tool_params(config, "bowtie2", section="index"),
        extra=lambda wildcards: tool_extra(config, "bowtie2", section="index")
    shell:
        """
        mkdir -p $(dirname {params.prefix}) $(dirname {log})
        bowtie2-build --threads {threads} {params.rendered} {params.extra} \
            {input.fasta} {params.prefix} > {log} 2>&1
        """
