from params import render_tool_params, resource_value, tool_extra


rule multiqc:
    input:
        lambda wildcards: MULTIQC_INPUTS
    output:
        html=f"{RESULTS_DIR}/multiqc/multiqc_report.html"
    log:
        f"{RESULTS_DIR}/logs/multiqc.log"
    threads:
        int(resource_value(config, "multiqc", "threads", 2))
    resources:
        mem_mb=int(resource_value(config, "multiqc", "mem_mb", 8000)),
        runtime_min=int(resource_value(config, "multiqc", "runtime_min", 240))
    conda:
        workflow_file("envs/multiqc.yaml")
    params:
        search_dir=lambda wildcards, output: Path(output.html).parents[1].as_posix(),
        outdir=lambda wildcards, output: Path(output.html).parent.as_posix(),
        filename=lambda wildcards, output: Path(output.html).name,
        rendered=lambda wildcards: render_tool_params(config, "multiqc"),
        extra=lambda wildcards: tool_extra(config, "multiqc")
    shell:
        """
        set -euo pipefail
        mkdir -p {params.outdir} $(dirname {log})
        multiqc {params.search_dir} --outdir {params.outdir} --filename {params.filename} \
            {params.rendered} {params.extra} > {log} 2>&1
        """
