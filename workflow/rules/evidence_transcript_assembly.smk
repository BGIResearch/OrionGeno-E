if RUN_DIRECT_TRANSCRIPT_ASSEMBLY:

    rule oriongeno_evidence_rnaseq_short_stringtie:
        input:
            sorted_bam=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam.sorted.bam"),
        output:
            gtf=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam.sorted.bam.gtf"),
        wildcard_constraints:
            sample=_wildcard_choices(EVIDENCE_SHORT_STRINGTIE_SAMPLE_IDS),
        log:
            os.path.join(EVIDENCE_LOG_DIR, "01d_{sample}_stringtie.log"),
        benchmark:
            _benchmark_file("01d_{sample}_stringtie"),
        threads:
            EVIDENCE_STRINGTIE_THREADS,
        resources:
            mem_mb=memory_request(EVIDENCE_STRINGTIE_MEM_MB, workflow.global_resources.get("mem_mb")),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            stringtie_threads=_scaled_tool_threads(EVIDENCE_STRINGTIE_THREADS),
            min_tpm=EVIDENCE_CONFIG.get("stringtie_min_tpm", 0.25),
            extra_args=EVIDENCE_STRINGTIE_EXTRA_ARGS,
            tmp_gtf=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam.sorted.bam.gtf.tmp"),
        shell:
            r"""
            mkdir -p "$(dirname {output.gtf})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            stringtie -p {params.stringtie_threads} {params.extra_args} {input.sorted_bam:q} 2> {log:q} \
                | {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline filter-stringtie-tpm {params.min_tpm:q} \
                > {params.tmp_gtf:q}
            mv {params.tmp_gtf:q} {output.gtf:q}
            test -s {output.gtf:q}
            """


    if EVIDENCE_LONG_STRINGTIE_SAMPLE_IDS:

        rule oriongeno_evidence_rnaseq_long_stringtie:
            input:
                sorted_bam=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam.sorted.bam"),
            output:
                gtf=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam.sorted.bam.gtf"),
            wildcard_constraints:
                sample=_wildcard_choices(EVIDENCE_LONG_STRINGTIE_SAMPLE_IDS),
            log:
                os.path.join(EVIDENCE_LOG_DIR, "01d_{sample}_stringtie_lr.log"),
            benchmark:
                _benchmark_file("01d_{sample}_stringtie_lr"),
            threads:
                EVIDENCE_STRINGTIE_THREADS,
            resources:
                mem_mb=memory_request(EVIDENCE_STRINGTIE_MEM_MB, workflow.global_resources.get("mem_mb")),
            params:
                env_prefix=ENV_PREFIX,
                stringtie_threads=_scaled_tool_threads(EVIDENCE_STRINGTIE_THREADS),
                tmp_gtf=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam.sorted.bam.gtf.tmp"),
            shell:
                r"""
                mkdir -p "$(dirname {output.gtf})" "$(dirname {log})"
                export PATH="{params.env_prefix}/bin:$PATH"
                stringtie \
                    -p {params.stringtie_threads} \
                    {input.sorted_bam:q} \
                    -L \
                    -o {params.tmp_gtf:q} \
                    > {log:q} 2>&1
                mv {params.tmp_gtf:q} {output.gtf:q}
                test -s {output.gtf:q}
                """


    if EVIDENCE_MIX_STRINGTIE_SAMPLE_IDS:

        rule oriongeno_evidence_rnaseq_mix_stringtie:
            input:
                short_bam=_primary_sorted_bam,
                long_bam=_long_sorted_bam,
            output:
                gtf=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam.sorted.bam.gtf"),
            wildcard_constraints:
                sample=_wildcard_choices(EVIDENCE_MIX_STRINGTIE_SAMPLE_IDS),
            log:
                os.path.join(EVIDENCE_LOG_DIR, "01d_{sample}_stringtie_mix.log"),
            benchmark:
                _benchmark_file("01d_{sample}_stringtie_mix"),
            threads:
                EVIDENCE_STRINGTIE_THREADS,
            resources:
                mem_mb=memory_request(EVIDENCE_STRINGTIE_MEM_MB, workflow.global_resources.get("mem_mb")),
            params:
                runner=RUNNER,
                env_prefix=ENV_PREFIX,
                stringtie_threads=_scaled_tool_threads(EVIDENCE_STRINGTIE_THREADS),
                min_tpm=EVIDENCE_CONFIG.get("stringtie_min_tpm", 0.25),
                extra_args=EVIDENCE_STRINGTIE_EXTRA_ARGS,
                tmp_gtf=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam.sorted.bam.gtf.tmp"),
            shell:
                r"""
                mkdir -p "$(dirname {output.gtf})" "$(dirname {log})"
                export PATH="{params.env_prefix}/bin:$PATH"
                set -o pipefail
                stringtie \
                    -p {params.stringtie_threads} \
                    {params.extra_args} \
                    {input.short_bam:q} \
                    {input.long_bam:q} \
                    --mix \
                    2> {log:q} \
                    | {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline filter-stringtie-tpm {params.min_tpm:q} \
                    > {params.tmp_gtf:q}
                mv {params.tmp_gtf:q} {output.gtf:q}
                test -s {output.gtf:q}
                """


    rule oriongeno_evidence_transcript_assembly:
        input:
            manifest=EVIDENCE_RNASEQ_MANIFEST,
            gtfs=EVIDENCE_TRANSCRIPT_SAMPLE_GTFS,
        output:
            marker=EVIDENCE_MARKER_TRANSCRIPT_ASSEMBLY,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "01_transcript_assembly.log"),
        params:
            sample_count=len(EVIDENCE_TRANSCRIPT_SAMPLE_GTFS),
        shell:
            r"""
            mkdir -p "$(dirname {output.marker})" "$(dirname {log})"
            echo "Collected {params.sample_count} Snakemake-built transcript assemblies." > {log:q}
            test {params.sample_count} -gt 0
            touch {output.marker:q}
            """

else:

    rule oriongeno_evidence_transcript_assembly:
        input:
            manifest=EVIDENCE_RNASEQ_MANIFEST,
            evidence=EVIDENCE_INPUT_FILES,
        output:
            marker=EVIDENCE_MARKER_TRANSCRIPT_ASSEMBLY,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "01_transcript_assembly.log"),
        params:
            sample_count=len(EVIDENCE_TRANSCRIPT_SAMPLES),
            direct_count=len(EVIDENCE_DIRECT_TRANSCRIPT_SAMPLE_IDS),
        shell:
            r"""
            mkdir -p "$(dirname {output.marker})" "$(dirname {log})"
            {{
                echo "Transcript assembly is no longer delegated to the legacy shell driver."
                echo "Parsed transcript samples: {params.sample_count}"
                echo "Samples with direct Snakemake rules: {params.direct_count}"
                echo "Check rnaseq_manifest.json and the RNA-seq/EST input list for unsupported or malformed evidence records."
            }} > {log:q}
            exit 1
            """
