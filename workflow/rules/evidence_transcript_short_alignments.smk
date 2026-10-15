if RUN_DIRECT_TRANSCRIPT_ASSEMBLY:

    rule oriongeno_evidence_rnaseq_short_alignment:
        input:
            index=_hisat2_index_inputs,
            max_intron=EVIDENCE_MAX_INTRON_TXT,
            read1=_transcript_sample_file(0),
            read2=_transcript_sample_file(1),
        output:
            sorted_bam=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam.sorted.bam"),
        wildcard_constraints:
            sample=_wildcard_choices(EVIDENCE_PAIRED_SHORT_READ_SAMPLE_IDS),
        log:
            os.path.join(EVIDENCE_LOG_DIR, "01c_{sample}_hisat2.log"),
        benchmark:
            _benchmark_file("01c_{sample}_hisat2"),
        threads:
            EVIDENCE_SHORT_ALIGN_RULE_THREADS,
        resources:
            mem_mb=EVIDENCE_SHORT_ALIGN_RULE_MEM_MB,
        params:
            env_prefix=ENV_PREFIX,
            index_prefix=EVIDENCE_HISAT2_INDEX_PREFIX,
            runner=RUNNER,
            validator=os.fspath(WORKFLOW_DIR / "lib" / "runtime_resources.py"),
            hisat2_threads=_alignment_tool_threads(EVIDENCE_HISAT2_THREADS, "align"),
            samtools_sort_threads=_alignment_tool_threads(EVIDENCE_HISAT2_THREADS, "sort"),
            tmp_sorted=_transcript_sample_path(".bam.sorted.tmp.bam"),
            sort_tmp=_transcript_sample_path(".sort"),
            align_err=_transcript_sample_path(".err"),
            format_flag=_short_read_format_flag,
            expected_first_char=_short_read_first_char,
        shell:
            r"""
            mkdir -p "$(dirname {output.sorted_bam})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            {params.runner:q} {params.validator:q} {params.index_prefix:q} > {log:q} 2>&1
            MAX_INTRON=$(cat {input.max_intron:q})
            FIRSTCHAR=$(set +o pipefail; zcat -f {input.read1:q} | head -n 1 | cut -b 1)
            if [ "$FIRSTCHAR" != {params.expected_first_char:q} ]; then
                echo "Invalid short-read input for {wildcards.sample}: {input.read1}" > {log:q}
                exit 1
            fi
            set -o pipefail
            hisat2 \
                -x {params.index_prefix:q} \
                -p {params.hisat2_threads} \
                {params.format_flag} \
                --min-intronlen 20 \
                --max-intronlen "$MAX_INTRON" \
                -1 {input.read1:q} \
                -2 {input.read2:q} \
                2> {params.align_err:q} \
                | samtools sort \
                -@ {params.samtools_sort_threads} \
                -m 1G \
                - \
                -T {params.sort_tmp:q} \
                -O bam \
                > {params.tmp_sorted:q} 2> {log:q}
            mv {params.tmp_sorted:q} {output.sorted_bam:q}
            cat {params.align_err:q} >> {log:q}
            test -s {output.sorted_bam:q}
            """


    if EVIDENCE_SINGLE_SHORT_READ_SAMPLE_IDS:

        rule oriongeno_evidence_rnaseq_single_short_alignment:
            input:
                index=_hisat2_index_inputs,
                max_intron=EVIDENCE_MAX_INTRON_TXT,
                read1=_transcript_sample_file(0),
            output:
                sorted_bam=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam.sorted.bam"),
            wildcard_constraints:
                sample=_wildcard_choices(EVIDENCE_SINGLE_SHORT_READ_SAMPLE_IDS),
            log:
                os.path.join(EVIDENCE_LOG_DIR, "01c_{sample}_hisat2.log"),
            benchmark:
                _benchmark_file("01c_{sample}_hisat2"),
            threads:
                EVIDENCE_SHORT_ALIGN_RULE_THREADS,
            resources:
                mem_mb=EVIDENCE_SHORT_ALIGN_RULE_MEM_MB,
            params:
                env_prefix=ENV_PREFIX,
                index_prefix=EVIDENCE_HISAT2_INDEX_PREFIX,
                runner=RUNNER,
                validator=os.fspath(WORKFLOW_DIR / "lib" / "runtime_resources.py"),
                hisat2_threads=_alignment_tool_threads(EVIDENCE_HISAT2_THREADS, "align"),
                samtools_sort_threads=_alignment_tool_threads(EVIDENCE_HISAT2_THREADS, "sort"),
                tmp_sorted=_transcript_sample_path(".bam.sorted.tmp.bam"),
                sort_tmp=_transcript_sample_path(".sort"),
                align_err=_transcript_sample_path(".err"),
                format_flag=_short_read_format_flag,
                expected_first_char=_short_read_first_char,
            shell:
                r"""
                mkdir -p "$(dirname {output.sorted_bam})" "$(dirname {log})"
                export PATH="{params.env_prefix}/bin:$PATH"
                {params.runner:q} {params.validator:q} {params.index_prefix:q} > {log:q} 2>&1
                MAX_INTRON=$(cat {input.max_intron:q})
                FIRSTCHAR=$(set +o pipefail; zcat -f {input.read1:q} | head -n 1 | cut -b 1)
                if [ "$FIRSTCHAR" != {params.expected_first_char:q} ]; then
                    echo "Invalid short-read input for {wildcards.sample}: {input.read1}" > {log:q}
                    exit 1
                fi
                set -o pipefail
                hisat2 \
                    -x {params.index_prefix:q} \
                    -p {params.hisat2_threads} \
                    {params.format_flag} \
                    --min-intronlen 20 \
                    --max-intronlen "$MAX_INTRON" \
                    -U {input.read1:q} \
                    2> {params.align_err:q} \
                    | samtools sort \
                    -@ {params.samtools_sort_threads} \
                    -m 1G \
                    - \
                    -T {params.sort_tmp:q} \
                    -O bam \
                    > {params.tmp_sorted:q} 2> {log:q}
                mv {params.tmp_sorted:q} {output.sorted_bam:q}
                cat {params.align_err:q} >> {log:q}
                test -s {output.sorted_bam:q}
                """


    if EVIDENCE_PROVIDED_PRIMARY_BAM_SAMPLE_IDS:

        rule oriongeno_evidence_rnaseq_provided_primary_bam_preflight:
            input:
                bam=_transcript_sample_file(0),
                genome=config["genome"],
            output:
                report=os.path.join(
                    EVIDENCE_WORK_DIR,
                    "{sample}.provided_primary_bam.preflight.json",
                ),
            wildcard_constraints:
                sample=_wildcard_choices(EVIDENCE_PROVIDED_PRIMARY_BAM_SAMPLE_IDS),
            log:
                os.path.join(EVIDENCE_LOG_DIR, "01b_{sample}_provided_bam_preflight.log"),
            params:
                runner=RUNNER,
                env_prefix=ENV_PREFIX,
                complete_flag=_flag_cli(
                    "--require-complete-dictionary",
                    EVIDENCE_BAM_REQUIRE_COMPLETE_DICTIONARY,
                ),
            shell:
                r"""
                mkdir -p "$(dirname {output.report})" "$(dirname {log})"
                export PATH="{params.env_prefix}/bin:$PATH"
                {params.runner:q} -m oriongeno.evidence_tools.cli bam-preflight \
                    --bam {input.bam:q} \
                    --genome {input.genome:q} \
                    --output {output.report:q} \
                    {params.complete_flag} \
                    > {log:q} 2>&1
                test -s {output.report:q}
                """

        rule oriongeno_evidence_rnaseq_provided_primary_bam_sort:
            input:
                bam=_transcript_sample_file(0),
                preflight=os.path.join(
                    EVIDENCE_WORK_DIR,
                    "{sample}.provided_primary_bam.preflight.json",
                ),
            output:
                sorted_bam=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam.sorted.bam"),
            wildcard_constraints:
                sample=_wildcard_choices(EVIDENCE_PROVIDED_PRIMARY_BAM_SAMPLE_IDS),
            log:
                os.path.join(EVIDENCE_LOG_DIR, "01c_{sample}_provided_bam_sort.log"),
            benchmark:
                _benchmark_file("01c_{sample}_provided_bam_sort"),
            threads:
                EVIDENCE_SAMTOOLS_SORT_THREADS,
            resources:
                mem_mb=EVIDENCE_SAMTOOLS_SORT_MEM_MB,
            params:
                env_prefix=ENV_PREFIX,
                samtools_sort_threads=_sort_extra_threads,
                tmp_sorted=_transcript_sample_path(".bam.sorted.tmp.bam"),
                sort_tmp=_transcript_sample_path(".sort"),
            shell:
                r"""
                mkdir -p "$(dirname {output.sorted_bam})" "$(dirname {log})"
                export PATH="{params.env_prefix}/bin:$PATH"
                samtools sort \
                    -@ {params.samtools_sort_threads} \
                    -m 1G \
                    {input.bam:q} \
                    -T {params.sort_tmp:q} \
                    -O bam \
                    > {params.tmp_sorted:q} 2> {log:q}
                mv {params.tmp_sorted:q} {output.sorted_bam:q}
                test -s {output.sorted_bam:q}
                """
