import os
import shlex

from mutprof import parse_configured_mut_types
from nrseq import (
    ezbakr_formats,
    mutation_track_patterns,
    normalization_mode_source,
    nrseq_control_samples,
    nrseq_merge_inputs,
    render_nrseq_merge_args,
    render_read_mutation_counts_args,
    sample_mut_call_reads,
    sample_mut_call_strand,
    track_format_setting,
)
from params import resource_value


if module_enabled("read_mutation_counts"):
    if module_enabled("site_mutation_counts"):
        rule count_read_mutations:
            input:
                bam=f"{RESULTS_DIR}/mutations/tmp/{{sample}}.qname.bam",
                snps=(
                    [f"{RESULTS_DIR}/mutations/anomalies/snps.txt"]
                    if module_enabled("anomaly_calling")
                    else []
                )
            output:
                counts=temp(f"{RESULTS_DIR}/mutations/read_counts/{{sample}}_counts.csv.gz"),
                cu=temp(f"{RESULTS_DIR}/mutations/site_counts/{{sample}}_cU.csv.gz")
            wildcard_constraints:
                sample="[^/]+"
            log:
                f"{RESULTS_DIR}/logs/nrseq/count_read_mutations.{{sample}}.log"
            threads:
                int(resource_value(config, "read_mutation_counts", "threads", 8))
            resources:
                mem_mb=int(resource_value(config, "read_mutation_counts", "mem_mb", 64000)),
                runtime_min=int(resource_value(config, "read_mutation_counts", "runtime_min", 240))
            conda:
                workflow_file("envs/mutational_profiling.yaml")
            params:
                strand=lambda wildcards: sample_mut_call_strand(SAMPLES, wildcards.sample),
                reads=lambda wildcards: sample_mut_call_reads(config, SAMPLES, wildcards.sample),
                snp_arg=lambda wildcards, input: (
                    f"--SNPs {shlex.quote(input.snps[0])}" if len(input.snps) > 0 else ""
                ),
                rendered=lambda wildcards: render_read_mutation_counts_args(config),
                script=lambda wildcards: workflow_file("scripts/mut_call.py")
            shell:
                """
                set -euo pipefail
                mkdir -p $(dirname {output.counts:q}) $(dirname {output.cu:q}) $(dirname {log:q})
                python {params.script:q} \
                    -b {input.bam:q} \
                    -o {output.counts:q} \
                    --cUOutput {output.cu:q} \
                    -t {threads} \
                    --strandedness {params.strand:q} \
                    --reads {params.reads:q} \
                    --mutPos \
                    {params.snp_arg} \
                    {params.rendered} > {log:q} 2>&1
                """
    else:
        rule count_read_mutations:
            input:
                bam=f"{RESULTS_DIR}/mutations/tmp/{{sample}}.qname.bam",
                snps=(
                    [f"{RESULTS_DIR}/mutations/anomalies/snps.txt"]
                    if module_enabled("anomaly_calling")
                    else []
                )
            output:
                counts=temp(f"{RESULTS_DIR}/mutations/read_counts/{{sample}}_counts.csv.gz")
            wildcard_constraints:
                sample="[^/]+"
            log:
                f"{RESULTS_DIR}/logs/nrseq/count_read_mutations.{{sample}}.log"
            threads:
                int(resource_value(config, "read_mutation_counts", "threads", 8))
            resources:
                mem_mb=int(resource_value(config, "read_mutation_counts", "mem_mb", 64000)),
                runtime_min=int(resource_value(config, "read_mutation_counts", "runtime_min", 240))
            conda:
                workflow_file("envs/mutational_profiling.yaml")
            params:
                strand=lambda wildcards: sample_mut_call_strand(SAMPLES, wildcards.sample),
                reads=lambda wildcards: sample_mut_call_reads(config, SAMPLES, wildcards.sample),
                snp_arg=lambda wildcards, input: (
                    f"--SNPs {shlex.quote(input.snps[0])}" if len(input.snps) > 0 else ""
                ),
                rendered=lambda wildcards: render_read_mutation_counts_args(config),
                script=lambda wildcards: workflow_file("scripts/mut_call.py")
            shell:
                """
                set -euo pipefail
                mkdir -p $(dirname {output.counts:q}) $(dirname {log:q})
                python {params.script:q} \
                    -b {input.bam:q} \
                    -o {output.counts:q} \
                    -t {threads} \
                    --strandedness {params.strand:q} \
                    --reads {params.reads:q} \
                    {params.snp_arg} \
                    {params.rendered} > {log:q} 2>&1
                """


if module_enabled("ezbakr_tables"):
    _EZ_FMTS = ezbakr_formats(config)

    if _EZ_FMTS["arrow"]:
        rule merge_nrseq_features_and_muts:
            input:
                lambda wildcards: nrseq_merge_inputs(config, wildcards.sample, RESULTS_DIR)
            output:
                cb=temp(f"{RESULTS_DIR}/ezbakr/tmp/{{sample}}_cB.csv"),
                cup=temp(f"{RESULTS_DIR}/ezbakr/tmp/{{sample}}_cUP.csv"),
                arrow=f"{RESULTS_DIR}/ezbakr/arrow_dataset/sample={{sample}}/part-0.parquet"
            wildcard_constraints:
                sample="[^/]+"
            log:
                f"{RESULTS_DIR}/logs/nrseq/merge_features_and_muts.{{sample}}.log"
            threads:
                int(resource_value(config, "nrseq_merge", "threads", 8))
            resources:
                mem_mb=int(resource_value(config, "nrseq_merge", "mem_mb", 64000)),
                runtime_min=int(resource_value(config, "nrseq_merge", "runtime_min", 240))
            conda:
                workflow_file("envs/nrseq_merge.yaml")
            params:
                rendered=lambda wildcards: render_nrseq_merge_args(
                    config, wildcards.sample, RESULTS_DIR
                ),
                script=lambda wildcards: workflow_file("scripts/merge_features_and_muts.R")
            shell:
                """
                set -euo pipefail
                mkdir -p $(dirname {output.cb:q}) $(dirname {output.arrow:q}) $(dirname {log:q})
                Rscript {params.script:q} \
                    {params.rendered} \
                    -c {output.cb:q} \
                    --cUPoutput {output.cup:q} \
                    --makeArrow TRUE \
                    --Arrowoutput {output.arrow:q} \
                    --threads {threads} > {log:q} 2>&1
                """
    else:
        rule merge_nrseq_features_and_muts:
            input:
                lambda wildcards: nrseq_merge_inputs(config, wildcards.sample, RESULTS_DIR)
            output:
                cb=temp(f"{RESULTS_DIR}/ezbakr/tmp/{{sample}}_cB.csv"),
                cup=temp(f"{RESULTS_DIR}/ezbakr/tmp/{{sample}}_cUP.csv")
            wildcard_constraints:
                sample="[^/]+"
            log:
                f"{RESULTS_DIR}/logs/nrseq/merge_features_and_muts.{{sample}}.log"
            threads:
                int(resource_value(config, "nrseq_merge", "threads", 8))
            resources:
                mem_mb=int(resource_value(config, "nrseq_merge", "mem_mb", 64000)),
                runtime_min=int(resource_value(config, "nrseq_merge", "runtime_min", 240))
            conda:
                workflow_file("envs/nrseq_merge.yaml")
            params:
                rendered=lambda wildcards: render_nrseq_merge_args(
                    config, wildcards.sample, RESULTS_DIR
                ),
                script=lambda wildcards: workflow_file("scripts/merge_features_and_muts.R")
            shell:
                """
                set -euo pipefail
                mkdir -p $(dirname {output.cb:q}) $(dirname {log:q})
                Rscript {params.script:q} \
                    {params.rendered} \
                    -c {output.cb:q} \
                    --cUPoutput {output.cup:q} \
                    --makeArrow FALSE \
                    --threads {threads} > {log:q} 2>&1
                """

    if _EZ_FMTS["cB"]:
        rule concat_nrseq_cb:
            input:
                cbs=[f"{RESULTS_DIR}/ezbakr/tmp/{sample}_cB.csv" for sample in SAMPLE_IDS]
            output:
                cb=f"{RESULTS_DIR}/ezbakr/cB.csv.gz"
            log:
                f"{RESULTS_DIR}/logs/nrseq/concat_cB.log"
            threads:
                int(resource_value(config, "nrseq_concat", "threads", 8))
            resources:
                mem_mb=int(resource_value(config, "nrseq_concat", "mem_mb", 8000)),
                runtime_min=int(resource_value(config, "nrseq_concat", "runtime_min", 240))
            conda:
                workflow_file("envs/mutational_profiling.yaml")
            params:
                script=lambda wildcards: workflow_file("scripts/merge_cu_tables.py")
            shell:
                """
                set -euo pipefail
                mkdir -p $(dirname {output.cb:q}) $(dirname {log:q})
                python {params.script:q} \
                    --mode concat_csv \
                    --inputs {input.cbs:q} \
                    --output {output.cb:q} \
                    -t {threads} > {log:q} 2>&1
                """

    if _EZ_FMTS["cUP"]:
        rule concat_nrseq_cup:
            input:
                cups=[f"{RESULTS_DIR}/ezbakr/tmp/{sample}_cUP.csv" for sample in SAMPLE_IDS]
            output:
                cup=f"{RESULTS_DIR}/ezbakr/cUP.csv.gz"
            log:
                f"{RESULTS_DIR}/logs/nrseq/concat_cUP.log"
            threads:
                int(resource_value(config, "nrseq_concat", "threads", 8))
            resources:
                mem_mb=int(resource_value(config, "nrseq_concat", "mem_mb", 8000)),
                runtime_min=int(resource_value(config, "nrseq_concat", "runtime_min", 240))
            conda:
                workflow_file("envs/mutational_profiling.yaml")
            params:
                script=lambda wildcards: workflow_file("scripts/merge_cu_tables.py")
            shell:
                """
                set -euo pipefail
                mkdir -p $(dirname {output.cup:q}) $(dirname {log:q})
                python {params.script:q} \
                    --mode concat_csv \
                    --inputs {input.cups:q} \
                    --output {output.cup:q} \
                    -t {threads} > {log:q} 2>&1
                """


if module_enabled("site_mutation_counts"):
    rule build_nrseq_site_counts:
        input:
            cus=[
                f"{RESULTS_DIR}/mutations/site_counts/{sample}_cU.csv.gz"
                for sample in SAMPLE_IDS
            ]
        output:
            mutpos=f"{RESULTS_DIR}/ezbakr/mutpos.csv.gz",
            filtered=f"{RESULTS_DIR}/ezbakr/mutpos_filtered.csv.gz"
        log:
            f"{RESULTS_DIR}/logs/nrseq/site_mutation_counts.log"
        threads:
            int(resource_value(config, "site_mutation_counts", "threads", 8))
        resources:
            mem_mb=int(resource_value(config, "site_mutation_counts", "mem_mb", 8000)),
            runtime_min=int(resource_value(config, "site_mutation_counts", "runtime_min", 240))
        conda:
            workflow_file("envs/mutational_profiling.yaml")
        params:
            samples=SAMPLE_IDS,
            min_cov=lambda wildcards: int(
                module_settings("site_mutation_counts").get("min_coverage", 10)
            ),
            max_cov=lambda wildcards: int(
                module_settings("site_mutation_counts").get("max_coverage", 1000000)
            ),
            script=lambda wildcards: workflow_file("scripts/merge_cu_tables.py")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.mutpos:q}) $(dirname {log:q})
            python {params.script:q} \
                --mode merge_cu \
                --samples {params.samples:q} \
                --inputs {input.cus:q} \
                --out-mutpos {output.mutpos:q} \
                --out-filtered {output.filtered:q} \
                --min-coverage {params.min_cov} \
                --max-coverage {params.max_cov} \
                -t {threads} > {log:q} 2>&1
            """


if module_enabled("mutation_tracks"):
    _NORM_SOURCE = normalization_mode_source(config)

    if _NORM_SOURCE in {"exons", "genes"}:
        rule compute_nrseq_track_scales:
            input:
                counts=[
                    f"{RESULTS_DIR}/features/{_NORM_SOURCE}/{sample}/{sample}.featureCounts"
                    for sample in SAMPLE_IDS
                ]
            output:
                scale=f"{RESULTS_DIR}/mutations/track_scale_factors.tsv"
            log:
                f"{RESULTS_DIR}/logs/nrseq/track_normalization.log"
            threads:
                int(resource_value(config, "nrseq_normalize", "threads", 2))
            resources:
                mem_mb=int(resource_value(config, "nrseq_normalize", "mem_mb", 8000)),
                runtime_min=int(resource_value(config, "nrseq_normalize", "runtime_min", 240))
            conda:
                workflow_file("envs/nrseq_normalize.yaml")
            params:
                inputs_csv=lambda wildcards, input: ",".join(input.counts),
                samples_csv=lambda wildcards: ",".join(SAMPLE_IDS),
                spike_arg=lambda wildcards: (
                    f"--spikename {shlex.quote(val)}"
                    if (
                        val := str(
                            module_settings("mutation_tracks").get("spikein_prefix", "")
                            or ""
                        ).strip()
                    )
                    else ""
                ),
                gene_flag="--use_genes" if _NORM_SOURCE == "genes" else "",
                script=lambda wildcards: workflow_file("scripts/normalize.R")
            shell:
                """
                set -euo pipefail
                mkdir -p $(dirname {output.scale:q}) $(dirname {log:q})
                Rscript {params.script:q} \
                    --inputs {params.inputs_csv:q} \
                    --samples {params.samples_csv:q} \
                    {params.spike_arg} \
                    {params.gene_flag} \
                    --output {output.scale:q} > {log:q} 2>&1
                """
    else:
        rule compute_nrseq_track_scales:
            output:
                scale=f"{RESULTS_DIR}/mutations/track_scale_factors.tsv"
            log:
                f"{RESULTS_DIR}/logs/nrseq/track_normalization.log"
            threads:
                int(resource_value(config, "nrseq_normalize", "threads", 2))
            resources:
                mem_mb=int(resource_value(config, "nrseq_normalize", "mem_mb", 8000)),
                runtime_min=int(resource_value(config, "nrseq_normalize", "runtime_min", 240))
            conda:
                workflow_file("envs/mutational_profiling.yaml")
            params:
                samples=SAMPLE_IDS
            shell:
                """
                set -euo pipefail
                mkdir -p $(dirname {output.scale:q}) $(dirname {log:q})
                python -c 'import sys; open(sys.argv[1], "w").writelines(f"{{s}}\\t1.0\\n" for s in sys.argv[2:])' \
                    {output.scale:q} {params.samples:q} > {log:q} 2>&1
                """

    _TRACK_FMT = track_format_setting(config)

    rule build_nrseq_mutation_tracks:
        input:
            bam=f"{RESULTS_DIR}/mutations/tmp/{{sample}}.qname.bam",
            counts=f"{RESULTS_DIR}/mutations/read_counts/{{sample}}_counts.csv.gz",
            scale=f"{RESULTS_DIR}/mutations/track_scale_factors.tsv"
        output:
            tracks=mutation_track_patterns(config, RESULTS_DIR)
        wildcard_constraints:
            sample="[^/]+"
        log:
            f"{RESULTS_DIR}/logs/nrseq/mutation_tracks.{{sample}}.log"
        threads:
            int(resource_value(config, "mutation_tracks", "threads", 8))
        resources:
            mem_mb=int(resource_value(config, "mutation_tracks", "mem_mb", 64000)),
            runtime_min=int(resource_value(config, "mutation_tracks", "runtime_min", 240))
        conda:
            workflow_file("envs/mutational_profiling.yaml")
            if _TRACK_FMT == "bigwig"
            else workflow_file("envs/nrseq_tracks.yaml")
        params:
            mut_types=lambda wildcards: ",".join(
                parse_configured_mut_types(config, "read_mutation_counts")
            ),
            strand=lambda wildcards: sample_mut_call_strand(SAMPLES, wildcards.sample),
            fmt=_TRACK_FMT,
            tdf_dir=lambda wildcards, output: (
                os.path.dirname(os.path.dirname(output.tracks[0]))
                if output.tracks[0].endswith(".bw")
                else os.path.dirname(output.tracks[0])
            ),
            bw_dir=lambda wildcards, output: (
                os.path.dirname(output.tracks[0])
                if output.tracks[0].endswith(".bw")
                else f"{os.path.dirname(output.tracks[0])}/bigwig"
            ),
            normalize=lambda wildcards: str(
                bool(module_settings("mutation_tracks").get("normalize", True))
            ),
            script=lambda wildcards: workflow_file("scripts/build_mutation_tracks.py")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {log:q})
            python {params.script:q} \
                --bam {input.bam:q} \
                --counts {input.counts:q} \
                --sample {wildcards.sample:q} \
                --mut-types {params.mut_types:q} \
                --strand {params.strand:q} \
                --format {params.fmt:q} \
                --out-dir {params.tdf_dir:q} \
                --bw-out-dir {params.bw_dir:q} \
                --scale {input.scale:q} \
                --normalize {params.normalize:q} \
                --threads {threads} > {log:q} 2>&1
            """

    if _TRACK_FMT in {"bigwig", "both"} and bool(
        module_settings("mutation_tracks").get("emit_igv_session", True)
    ):
        rule write_nrseq_igv_session:
            input:
                bws=[
                    f"{RESULTS_DIR}/tracks/mutation_stratified/bigwig/{sample}.{mt}.{k}.{s}.bw"
                    for sample in SAMPLE_IDS
                    for mt in parse_configured_mut_types(config, "read_mutation_counts")
                    for k in range(6)
                    for s in ("pos", "min")
                ]
            output:
                xml=f"{RESULTS_DIR}/tracks/mutation_stratified/bigwig/igv_session.xml"
            log:
                f"{RESULTS_DIR}/logs/nrseq/igv_session.log"
            threads: 2
            resources:
                mem_mb=8000,
                runtime_min=240
            conda:
                workflow_file("envs/mutational_profiling.yaml")
            params:
                samples=SAMPLE_IDS,
                mut_types=lambda wildcards: ",".join(
                    parse_configured_mut_types(config, "read_mutation_counts")
                ),
                genome_arg=lambda wildcards: (
                    f"--genome-id {shlex.quote(val)}"
                    if (
                        val := str(
                            (config.get("reference") or {}).get("genome_build")
                            or (config.get("reference") or {}).get("name")
                            or (config.get("reference") or {}).get("fasta")
                            or GENOME_SLUG
                            or ""
                        ).strip()
                    )
                    else ""
                ),
                igv_genome_arg=lambda wildcards: (
                    f"--igv-genome {shlex.quote(val)}"
                    if (
                        val := str(
                            module_settings("mutation_tracks").get("igv_genome", "")
                            or ""
                        ).strip()
                    )
                    else ""
                ),
                script=lambda wildcards: workflow_file("scripts/build_mutation_tracks.py")
            shell:
                """
                set -euo pipefail
                mkdir -p $(dirname {output.xml:q}) $(dirname {log:q})
                python {params.script:q} \
                    --write-igv-session {output.xml:q} \
                    --samples {params.samples:q} \
                    --mut-types {params.mut_types:q} \
                    {params.genome_arg} \
                    {params.igv_genome_arg} > {log:q} 2>&1
                """


if module_enabled("multiqc") and module_enabled("read_mutation_counts"):
    rule build_nrseq_multiqc:
        input:
            counts=[
                f"{RESULTS_DIR}/mutations/read_counts/{sample}_counts.csv.gz"
                for sample in SAMPLE_IDS
            ],
            snps=(
                [f"{RESULTS_DIR}/mutations/anomalies/snps.txt"]
                if module_enabled("anomaly_calling")
                else []
            )
        output:
            general=f"{RESULTS_DIR}/qc/nrseq/nrseq_general_stats_mqc.yaml",
            spectrum=f"{RESULTS_DIR}/qc/nrseq/nrseq_mut_spectrum_mqc.yaml",
            hist=f"{RESULTS_DIR}/qc/nrseq/nrseq_read_muts_mqc.yaml"
        log:
            f"{RESULTS_DIR}/logs/nrseq/nrseq_multiqc.log"
        threads:
            int(resource_value(config, "nrseq_qc", "threads", 8))
        resources:
            mem_mb=int(resource_value(config, "nrseq_qc", "mem_mb", 8000)),
            runtime_min=int(resource_value(config, "nrseq_qc", "runtime_min", 240))
        conda:
            workflow_file("envs/mutational_profiling.yaml")
        params:
            samples=SAMPLE_IDS,
            mut_types=lambda wildcards: ",".join(
                parse_configured_mut_types(config, "read_mutation_counts")
            ),
            snp_arg=lambda wildcards, input: (
                f"--snps {shlex.quote(input.snps[0])}" if len(input.snps) > 0 else ""
            ),
            controls_arg=lambda wildcards: (
                "--controls "
                + " ".join(shlex.quote(s) for s in nrseq_control_samples(SAMPLES))
                if nrseq_control_samples(SAMPLES)
                else ""
            ),
            script=lambda wildcards: workflow_file("scripts/nrseq_qc.py")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.general:q}) $(dirname {log:q})
            python {params.script:q} \
                --samples {params.samples:q} \
                --counts {input.counts:q} \
                --mut-types {params.mut_types:q} \
                {params.snp_arg} \
                {params.controls_arg} \
                --out-general {output.general:q} \
                --out-spectrum {output.spectrum:q} \
                --out-hist {output.hist:q} \
                --threads {threads} > {log:q} 2>&1
            """
