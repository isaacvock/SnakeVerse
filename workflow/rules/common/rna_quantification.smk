from params import render_featurecounts_for_config, render_tool_params, resource_value, tool_extra
from samples import processed_sample_layout, rsem_strandedness_arg


QUANT_TX_BAM = (
    f"{RESULTS_DIR}/bam/transcriptome_umi_dedup/{{sample}}.bam"
    if (
        module_enabled("umi_deduplication")
        and (salmon_quant_enabled() or rsem_quant_enabled() or needs_transcriptome_bam())
    )
    else f"{RESULTS_DIR}/bam/transcriptome/{{sample}}.bam"
)


if (
    module_enabled("umi_deduplication")
    and needs_transcriptome_bam()
):
    rule filter_transcriptome_bam_umi_dedup:
        input:
            tx_bam=f"{RESULTS_DIR}/bam/transcriptome/{{sample}}.bam",
            genome_bam=lambda wildcards: umi_dedup_bam_path(wildcards.sample),
            genome_bai=lambda wildcards: umi_dedup_bai_path(wildcards.sample)
        output:
            bam=temp(f"{RESULTS_DIR}/bam/transcriptome_umi_dedup/{{sample}}.bam")
        log:
            f"{RESULTS_DIR}/logs/umi_tools/filter_transcriptome_bam.{{sample}}.log"
        threads:
            int(resource_value(config, "samtools_filter", "threads", 8))
        resources:
            mem_mb=int(resource_value(config, "samtools_filter", "mem_mb", 64000)),
            runtime_min=int(resource_value(config, "samtools_filter", "runtime_min", 240))
        conda:
            workflow_file("envs/samtools.yaml")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.bam:q}) $(dirname {log:q})
            qnames=$(mktemp --tmpdir=$(dirname {output.bam:q}) {wildcards.sample}.qnames.XXXXXX.txt)
            trap 'rm -f "$qnames"' EXIT
            samtools view -@ {threads} {input.genome_bam:q} | cut -f1 | LC_ALL=C sort -u > "$qnames"
            if [ -s "$qnames" ]; then
                samtools view -@ {threads} -b -N "$qnames" -o {output.bam:q} {input.tx_bam:q} > {log:q} 2>&1
            else
                samtools view -@ {threads} -b -H -o {output.bam:q} {input.tx_bam:q} > {log:q} 2>&1
            fi
            """


rule featurecounts:
    input:
        bam=lambda wildcards: [final_bam_path(sample) for sample in SAMPLE_IDS],
        bai=lambda wildcards: [final_bai_path(sample) for sample in SAMPLE_IDS]
    output:
        counts=f"{RESULTS_DIR}/counts/featurecounts/gene_counts.txt",
        summary=f"{RESULTS_DIR}/counts/featurecounts/gene_counts.txt.summary"
    log:
        f"{RESULTS_DIR}/logs/featurecounts/gene_counts.log"
    threads:
        int(resource_value(config, "featurecounts", "threads", 20))
    resources:
        mem_mb=int(resource_value(config, "featurecounts", "mem_mb", 64000)),
        runtime_min=int(resource_value(config, "featurecounts", "runtime_min", 240))
    conda:
        workflow_file("envs/subread.yaml")
    params:
        annotation=lambda wildcards: config["reference"]["gtf"],
        rendered=lambda wildcards: render_featurecounts_for_config(config, SAMPLES),
        extra=lambda wildcards: tool_extra(config, "featurecounts")
    shell:
        """
        mkdir -p $(dirname {output.counts}) $(dirname {log})
        featureCounts -T {threads} -a {params.annotation} -o {output.counts} \
            {params.rendered} {params.extra} {input.bam} > {log} 2>&1
        """


rule featurecounts_exon_strict:
    input:
        bam=lambda wildcards: [final_bam_path(sample) for sample in SAMPLE_IDS],
        bai=lambda wildcards: [final_bai_path(sample) for sample in SAMPLE_IDS]
    output:
        counts=f"{RESULTS_DIR}/counts/featurecounts/exon_strict_counts.txt",
        summary=f"{RESULTS_DIR}/counts/featurecounts/exon_strict_counts.txt.summary"
    log:
        f"{RESULTS_DIR}/logs/featurecounts/exon_strict_counts.log"
    threads:
        int(resource_value(config, "featurecounts", "threads", 20))
    resources:
        mem_mb=int(resource_value(config, "featurecounts", "mem_mb", 64000)),
        runtime_min=int(resource_value(config, "featurecounts", "runtime_min", 240))
    conda:
        workflow_file("envs/subread.yaml")
    params:
        annotation=lambda wildcards: config["reference"]["gtf"],
        rendered=lambda wildcards: render_featurecounts_for_config(
            config,
            SAMPLES,
            overrides={"feature_type": "exon", "non_overlap": 0}
        ),
        extra=lambda wildcards: tool_extra(config, "featurecounts")
    shell:
        """
        mkdir -p $(dirname {output.counts}) $(dirname {log})
        featureCounts -T {threads} -a {params.annotation} -o {output.counts} \
            {params.rendered} {params.extra} {input.bam} > {log} 2>&1
        """


rule gene_regions_saf:
    input:
        gtf=lambda wildcards: config["reference"]["gtf"]
    output:
        saf=f"{RESULTS_DIR}/reference/annotation/{GENOME_SLUG}.gene_regions.saf"
    log:
        f"{RESULTS_DIR}/logs/featurecounts/gene_regions_saf.log"
    threads: 2
    resources:
        mem_mb=8000,
        runtime_min=240
    conda:
        workflow_file("envs/subread.yaml")
    params:
        project_root=PROJECT_ROOT
    script:
        workflow_file("scripts/gtf_to_gene_saf.py")


rule featurecounts_full_gene:
    input:
        annotation=f"{RESULTS_DIR}/reference/annotation/{GENOME_SLUG}.gene_regions.saf",
        bam=lambda wildcards: [final_bam_path(sample) for sample in SAMPLE_IDS],
        bai=lambda wildcards: [final_bai_path(sample) for sample in SAMPLE_IDS]
    output:
        counts=f"{RESULTS_DIR}/counts/featurecounts/full_gene_counts.txt",
        summary=f"{RESULTS_DIR}/counts/featurecounts/full_gene_counts.txt.summary"
    log:
        f"{RESULTS_DIR}/logs/featurecounts/full_gene_counts.log"
    threads:
        int(resource_value(config, "featurecounts", "threads", 20))
    resources:
        mem_mb=int(resource_value(config, "featurecounts", "mem_mb", 64000)),
        runtime_min=int(resource_value(config, "featurecounts", "runtime_min", 240))
    conda:
        workflow_file("envs/subread.yaml")
    params:
        rendered=lambda wildcards: render_featurecounts_for_config(
            config,
            SAMPLES,
            overrides={"annotation_format": "SAF"},
            drop_keys=("feature_type", "attribute_type"),
        ),
        extra=lambda wildcards: tool_extra(config, "featurecounts")
    shell:
        """
        mkdir -p $(dirname {output.counts}) $(dirname {log})
        featureCounts -T {threads} -a {input.annotation} -o {output.counts} \
            {params.rendered} {params.extra} {input.bam} > {log} 2>&1
        """


if salmon_quant_enabled():
    rule salmon_transcripts:
        input:
            fasta=lambda wildcards: config["reference"]["fasta"],
            gtf=lambda wildcards: config["reference"]["gtf"]
        output:
            fasta=f"{RESULTS_DIR}/reference/salmon/{GENOME_SLUG}.transcripts.fa"
        log:
            f"{RESULTS_DIR}/logs/salmon/build_transcripts.log"
        threads: 2
        resources:
            mem_mb=8000,
            runtime_min=240
        conda:
            workflow_file("envs/salmon.yaml")
        shell:
            """
            mkdir -p $(dirname {output.fasta}) $(dirname {log})
            gffread {input.gtf} -g {input.fasta} -w {output.fasta} > {log} 2>&1
            """

    if salmon_result_enabled("gene_results"):
        rule salmon_quant:
            input:
                bam=QUANT_TX_BAM,
                transcripts=f"{RESULTS_DIR}/reference/salmon/{GENOME_SLUG}.transcripts.fa",
                gtf=lambda wildcards: config["reference"]["gtf"]
            output:
                isoforms=f"{RESULTS_DIR}/counts/salmon/{{sample}}/quant.sf",
                genes=f"{RESULTS_DIR}/counts/salmon/{{sample}}/quant.genes.sf"
            log:
                f"{RESULTS_DIR}/logs/salmon/{{sample}}.log"
            threads:
                int(resource_value(config, "salmon", "threads", 20))
            resources:
                mem_mb=int(resource_value(config, "salmon", "mem_mb", 64000)),
                runtime_min=int(resource_value(config, "salmon", "runtime_min", 240))
            conda:
                workflow_file("envs/salmon.yaml")
            params:
                outdir=lambda wildcards: f"{RESULTS_DIR}/counts/salmon/{wildcards.sample}",
                gene_map=lambda wildcards, input: f"--geneMap {input.gtf}",
                rendered=lambda wildcards: render_tool_params(config, "salmon"),
                extra=lambda wildcards: tool_extra(config, "salmon")
            shell:
                """
                mkdir -p {params.outdir} $(dirname {log})
                salmon quant -p {threads} -t {input.transcripts} -a {input.bam} \
                    {params.rendered} {params.gene_map} {params.extra} \
                    -o {params.outdir} > {log} 2>&1
                """
    else:
        rule salmon_quant:
            input:
                bam=QUANT_TX_BAM,
                transcripts=f"{RESULTS_DIR}/reference/salmon/{GENOME_SLUG}.transcripts.fa"
            output:
                isoforms=f"{RESULTS_DIR}/counts/salmon/{{sample}}/quant.sf"
            log:
                f"{RESULTS_DIR}/logs/salmon/{{sample}}.log"
            threads:
                int(resource_value(config, "salmon", "threads", 20))
            resources:
                mem_mb=int(resource_value(config, "salmon", "mem_mb", 64000)),
                runtime_min=int(resource_value(config, "salmon", "runtime_min", 240))
            conda:
                workflow_file("envs/salmon.yaml")
            params:
                outdir=lambda wildcards: f"{RESULTS_DIR}/counts/salmon/{wildcards.sample}",
                rendered=lambda wildcards: render_tool_params(config, "salmon"),
                extra=lambda wildcards: tool_extra(config, "salmon")
            shell:
                """
                mkdir -p {params.outdir} $(dirname {log})
                salmon quant -p {threads} -t {input.transcripts} -a {input.bam} \
                    {params.rendered} {params.extra} -o {params.outdir} > {log} 2>&1
                """


if rsem_quant_enabled():
    rule rsem_reference:
        input:
            fasta=lambda wildcards: config["reference"]["fasta"],
            gtf=lambda wildcards: config["reference"]["gtf"]
        output:
            marker=touch(f"{RESULTS_DIR}/reference/rsem/{GENOME_SLUG}/.snakeverse_rsem_reference.done")
        log:
            f"{RESULTS_DIR}/logs/rsem/build_reference.log"
        threads:
            int(resource_value(config, "rsem_prepare_reference", "threads", 2))
        resources:
            mem_mb=int(resource_value(config, "rsem_prepare_reference", "mem_mb", 64000)),
            runtime_min=int(resource_value(config, "rsem_prepare_reference", "runtime_min", 240))
        conda:
            workflow_file("envs/rsem.yaml")
        params:
            prefix=lambda wildcards: f"{RESULTS_DIR}/reference/rsem/{GENOME_SLUG}/{GENOME_SLUG}",
            rendered=lambda wildcards: render_tool_params(config, "rsem", section="prepare_reference"),
            extra=lambda wildcards: tool_extra(config, "rsem", section="prepare_reference")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {params.prefix:q}) $(dirname {log:q})
            tmp_dir=""
            cleanup() {{ if [ -n "$tmp_dir" ]; then rm -rf "$tmp_dir"; fi; }}
            trap cleanup EXIT
            fa={input.fasta:q}
            gtf={input.gtf:q}
            if head -n 5 "$fa" | LC_ALL=C grep -q $'\\r'; then
                tmp_dir=$(mktemp -d)
                tr -d '\\r' < "$fa" > "$tmp_dir/genome.fa"
                fa="$tmp_dir/genome.fa"
            fi
            if head -n 5 "$gtf" | LC_ALL=C grep -q $'\\r'; then
                if [ -z "$tmp_dir" ]; then tmp_dir=$(mktemp -d); fi
                tr -d '\\r' < "$gtf" > "$tmp_dir/annot.gtf"
                gtf="$tmp_dir/annot.gtf"
            fi
            rsem-prepare-reference --gtf "$gtf" {params.rendered} {params.extra} \
                "$fa" {params.prefix:q} > {log:q} 2>&1
            """

    _RSEM_OUTS = {
        "isoforms": f"{RESULTS_DIR}/counts/rsem/{{sample}}/{{sample}}.isoforms.results"
    }
    if rsem_result_enabled("gene_results"):
        _RSEM_OUTS["genes"] = f"{RESULTS_DIR}/counts/rsem/{{sample}}/{{sample}}.genes.results"
    if rsem_transcript_bam_needed():
        _RSEM_OUTS["transcript_bam"] = temp(
            f"{RESULTS_DIR}/counts/rsem/{{sample}}/{{sample}}.transcript.bam"
        )

    rule rsem_quant:
        input:
            bam=QUANT_TX_BAM,
            reference=f"{RESULTS_DIR}/reference/rsem/{GENOME_SLUG}/.snakeverse_rsem_reference.done"
        output:
            **_RSEM_OUTS
        log:
            f"{RESULTS_DIR}/logs/rsem/{{sample}}.log"
        threads:
            int(resource_value(config, "rsem", "threads", 20))
        resources:
            mem_mb=int(resource_value(config, "rsem", "mem_mb", 64000)),
            runtime_min=int(resource_value(config, "rsem", "runtime_min", 240))
        conda:
            workflow_file("envs/rsem.yaml")
        params:
            reference_prefix=lambda wildcards: f"{RESULTS_DIR}/reference/rsem/{GENOME_SLUG}/{GENOME_SLUG}",
            output_prefix=lambda wildcards: f"{RESULTS_DIR}/counts/rsem/{wildcards.sample}/{wildcards.sample}",
            paired=lambda wildcards: "--paired-end" if processed_sample_layout(config, SAMPLES, wildcards.sample) == "paired" else "",
            strandedness=lambda wildcards: rsem_strandedness_arg(SAMPLES, wildcards.sample),
            no_bam=lambda wildcards: (
                "--no-bam-output"
                if (
                    not rsem_transcript_bam_needed()
                    and "--no-bam-output" not in render_tool_params(config, "rsem", section="quant").split()
                    and "--no-bam-output" not in tool_extra(config, "rsem", section="quant").split()
                    and "--output-genome-bam" not in tool_extra(config, "rsem", section="quant").split()
                )
                else ""
            ),
            rendered=lambda wildcards: render_tool_params(config, "rsem", section="quant"),
            extra=lambda wildcards: tool_extra(config, "rsem", section="quant")
        shell:
            """
            mkdir -p $(dirname {params.output_prefix}) $(dirname {log})
            rsem-calculate-expression --alignments {params.paired} {params.strandedness} {params.no_bam} -p {threads} \
                {params.rendered} {params.extra} {input.bam} \
                {params.reference_prefix} {params.output_prefix} > {log} 2>&1
            """
