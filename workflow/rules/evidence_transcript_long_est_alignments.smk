if RUN_DIRECT_TRANSCRIPT_ASSEMBLY:

    if EVIDENCE_LONG_READ_SAMPLE_IDS:

        rule oriongeno_evidence_rnaseq_long_alignment:
            input:
                genome=config["genome"],
                max_intron=EVIDENCE_MAX_INTRON_TXT,
                reads=_transcript_sample_file(0),
            output:
                sorted_bam=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam.sorted.bam"),
            wildcard_constraints:
                sample=_wildcard_choices(EVIDENCE_LONG_READ_SAMPLE_IDS),
            log:
                os.path.join(EVIDENCE_LOG_DIR, "01c_{sample}_minimap2.log"),
            benchmark:
                _benchmark_file("01c_{sample}_minimap2"),
            threads:
                EVIDENCE_LONG_ALIGN_RULE_THREADS,
            resources:
                mem_mb=memory_request(EVIDENCE_LONG_ALIGN_RULE_MEM_MB, workflow.global_resources.get("mem_mb")),
            params:
                runner=RUNNER,
                env_prefix=ENV_PREFIX,
                minimap2_threads=_alignment_tool_threads(EVIDENCE_MINIMAP2_THREADS, "align"),
                samtools_sort_threads=_alignment_tool_threads(EVIDENCE_MINIMAP2_THREADS, "sort"),
                tmp_sorted=_transcript_sample_path(".bam.sorted.tmp.bam"),
                sort_tmp=_transcript_sample_path(".sort"),
                align_err=_transcript_sample_path(".err"),
                minimap_preset=_long_read_minimap_preset,
            shell:
                r"""
                mkdir -p "$(dirname {output.sorted_bam})" "$(dirname {log})"
                export PATH="{params.env_prefix}/bin:$PATH"
                MAX_INTRON=$(cat {input.max_intron:q})
                FIRSTCHAR=$(set +o pipefail; zcat -f {input.reads:q} | head -n 1 | cut -b 1)
                if [ "$FIRSTCHAR" != ">" ] && [ "$FIRSTCHAR" != "@" ]; then
                    echo "Invalid long-read input for {wildcards.sample}: {input.reads}" > {log:q}
                    exit 1
                fi
                set -o pipefail
                minimap2 \
                        -a \
                        -u f \
                        -x {params.minimap_preset:q} \
                        -t {params.minimap2_threads} \
                        -G "$MAX_INTRON" \
                        {input.genome:q} \
                        {input.reads:q} \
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


    if EVIDENCE_MIX_SAMPLE_IDS:

        rule oriongeno_evidence_rnaseq_mix_short_alignment:
            input:
                index=_hisat2_index_inputs,
                max_intron=EVIDENCE_MAX_INTRON_TXT,
                read1=_transcript_sample_file(0),
                read2=_transcript_sample_file(1),
            output:
                sorted_bam=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam.sorted.bam"),
            wildcard_constraints:
                sample=_wildcard_choices(EVIDENCE_MIX_SAMPLE_IDS),
            log:
                os.path.join(EVIDENCE_LOG_DIR, "01c_{sample}_mix_hisat2.log"),
            benchmark:
                _benchmark_file("01c_{sample}_mix_hisat2"),
            threads:
                EVIDENCE_SHORT_ALIGN_RULE_THREADS,
            resources:
                mem_mb=memory_request(EVIDENCE_SHORT_ALIGN_RULE_MEM_MB, workflow.global_resources.get("mem_mb")),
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
            shell:
                r"""
                mkdir -p "$(dirname {output.sorted_bam})" "$(dirname {log})"
                export PATH="{params.env_prefix}/bin:$PATH"
                {params.runner:q} {params.validator:q} {params.index_prefix:q} > {log:q} 2>&1
                MAX_INTRON=$(cat {input.max_intron:q})
                FIRSTCHAR=$(set +o pipefail; zcat -f {input.read1:q} | head -n 1 | cut -b 1)
                if [ "$FIRSTCHAR" != "@" ]; then
                    echo "Invalid mixed short-read FASTQ input for {wildcards.sample}: {input.read1}" > {log:q}
                    exit 1
                fi
                set -o pipefail
                hisat2 \
                    -x {params.index_prefix:q} \
                    -p {params.hisat2_threads} \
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


        rule oriongeno_evidence_rnaseq_mix_long_alignment:
            input:
                genome=config["genome"],
                max_intron=EVIDENCE_MAX_INTRON_TXT,
                reads=_transcript_sample_file(2),
            output:
                sorted_bam=os.path.join(EVIDENCE_WORK_DIR, "{sample}_lr.bam.sorted.bam"),
            wildcard_constraints:
                sample=_wildcard_choices(EVIDENCE_MIX_SAMPLE_IDS),
            log:
                os.path.join(EVIDENCE_LOG_DIR, "01c_{sample}_mix_minimap2.log"),
            benchmark:
                _benchmark_file("01c_{sample}_mix_minimap2"),
            threads:
                EVIDENCE_LONG_ALIGN_RULE_THREADS,
            resources:
                mem_mb=memory_request(EVIDENCE_LONG_ALIGN_RULE_MEM_MB, workflow.global_resources.get("mem_mb")),
            params:
                runner=RUNNER,
                env_prefix=ENV_PREFIX,
                minimap2_threads=_alignment_tool_threads(EVIDENCE_MINIMAP2_THREADS, "align"),
                samtools_sort_threads=_alignment_tool_threads(EVIDENCE_MINIMAP2_THREADS, "sort"),
                tmp_sorted=_transcript_sample_path("_lr.bam.sorted.tmp.bam"),
                sort_tmp=_transcript_sample_path("_lr.sort"),
                align_err=_transcript_sample_path("_lr.err"),
            shell:
                r"""
                mkdir -p "$(dirname {output.sorted_bam})" "$(dirname {log})"
                export PATH="{params.env_prefix}/bin:$PATH"
                MAX_INTRON=$(cat {input.max_intron:q})
                FIRSTCHAR=$(set +o pipefail; zcat -f {input.reads:q} | head -n 1 | cut -b 1)
                if [ "$FIRSTCHAR" != ">" ] && [ "$FIRSTCHAR" != "@" ]; then
                    echo "Invalid mixed long-read input for {wildcards.sample}: {input.reads}" > {log:q}
                    exit 1
                fi
                set -o pipefail
                minimap2 \
                        -a \
                        -u f \
                        -x splice \
                        -t {params.minimap2_threads} \
                        -G "$MAX_INTRON" \
                        {input.genome:q} \
                        {input.reads:q} \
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


    if EVIDENCE_BAM_MIX_SAMPLE_IDS:

        rule oriongeno_evidence_rnaseq_bam_mix_long_bam_preflight:
            input:
                bam=_transcript_sample_file(1),
                genome=config["genome"],
            output:
                report=EVIDENCE_LONG_BAM_PREFLIGHT,
            wildcard_constraints:
                sample=_wildcard_choices(EVIDENCE_BAM_MIX_SAMPLE_IDS),
            log:
                os.path.join(EVIDENCE_LOG_DIR, "01b_{sample}_bam_mix_long_preflight.log"),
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

        rule oriongeno_evidence_rnaseq_bam_mix_long_bam_sort:
            input:
                bam=_transcript_sample_file(1),
                preflight=EVIDENCE_LONG_BAM_PREFLIGHT,
            output:
                sorted_bam=os.path.join(EVIDENCE_WORK_DIR, "{sample}_lr.bam.sorted.bam"),
            wildcard_constraints:
                sample=_wildcard_choices(EVIDENCE_BAM_MIX_SAMPLE_IDS),
            log:
                os.path.join(EVIDENCE_LOG_DIR, "01c_{sample}_bam_mix_long_sort.log"),
            benchmark:
                _benchmark_file("01c_{sample}_bam_mix_long_sort"),
            threads:
                EVIDENCE_SAMTOOLS_SORT_THREADS,
            resources:
                mem_mb=memory_request(EVIDENCE_SAMTOOLS_SORT_MEM_MB, workflow.global_resources.get("mem_mb")),
            params:
                env_prefix=ENV_PREFIX,
                samtools_sort_threads=_sort_extra_threads,
                tmp_sorted=_transcript_sample_path("_lr.bam.sorted.tmp.bam"),
                sort_tmp=_transcript_sample_path("_lr.sort"),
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


    if EVIDENCE_EST_SAMPLE_IDS:

        rule oriongeno_evidence_est_alignment:
            input:
                genome=config["genome"],
                max_intron=EVIDENCE_MAX_INTRON_TXT,
                est=_transcript_sample_file(0),
            output:
                bam=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam"),
            wildcard_constraints:
                sample=_wildcard_choices(EVIDENCE_EST_SAMPLE_IDS),
            log:
                os.path.join(EVIDENCE_LOG_DIR, "01c_{sample}_est_minimap2.log"),
            benchmark:
                _benchmark_file("01c_{sample}_est_minimap2"),
            threads:
                EVIDENCE_MINIMAP2_THREADS,
            resources:
                mem_mb=memory_request(EVIDENCE_MINIMAP2_MEM_MB, workflow.global_resources.get("mem_mb")),
            params:
                runner=RUNNER,
                env_prefix=ENV_PREFIX,
                minimap2_threads=_scaled_tool_threads(EVIDENCE_MINIMAP2_THREADS),
                tmp_bam=_transcript_sample_path(".bam.tmp"),
                align_err=_transcript_sample_path(".err"),
            shell:
                r"""
                mkdir -p "$(dirname {output.bam})" "$(dirname {log})"
                export PATH="{params.env_prefix}/bin:$PATH"
                MAX_INTRON=$(cat {input.max_intron:q})
                set -o pipefail
                minimap2 \
                        -a \
                        -u f \
                        -x splice:hq \
                        -t {params.minimap2_threads} \
                        -G "$MAX_INTRON" \
                        {input.genome:q} \
                        {input.est:q} \
                        2> {params.align_err:q} \
                    | samtools view -bhS /dev/stdin > {params.tmp_bam:q}
                mv {params.tmp_bam:q} {output.bam:q}
                cat {params.align_err:q} > {log:q}
                test -s {output.bam:q}
                """


        rule oriongeno_evidence_est_filtered_bam:
            input:
                raw_bam=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam"),
                est=_transcript_sample_file(0),
            output:
                sorted_bam=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam.sorted.bam"),
            wildcard_constraints:
                sample=_wildcard_choices(EVIDENCE_EST_SAMPLE_IDS),
            log:
                os.path.join(EVIDENCE_LOG_DIR, "01c_{sample}_est_filter_fix.log"),
            benchmark:
                _benchmark_file("01c_{sample}_est_filter_fix"),
            threads:
                EVIDENCE_SAMTOOLS_SORT_THREADS,
            resources:
                mem_mb=memory_request(EVIDENCE_SAMTOOLS_SORT_MEM_MB, workflow.global_resources.get("mem_mb")),
            params:
                runner=RUNNER,
                env_prefix=ENV_PREFIX,
                samtools_sort_threads=_sort_extra_threads,
                header=_transcript_sample_path(".header"),
                filtered=_transcript_sample_path(".filter"),
                tmp_sorted=_transcript_sample_path(".bam.sorted.tmp.bam"),
                sort_tmp=_transcript_sample_path(".sort"),
            shell:
                r"""
                mkdir -p "$(dirname {output.sorted_bam})" "$(dirname {log})"
                export PATH="{params.env_prefix}/bin:$PATH"
                set -o pipefail
                samtools view -h {input.raw_bam:q} \
                    | tee >(grep '^@' > {params.header:q}) \
                    | grep -v '^@' \
                    | sort -S 50% -nrk5,5 \
                    | {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline filter-alt-est-sam \
                    > {params.filtered:q}
                cat {params.header:q} {params.filtered:q} \
                    | samtools view -bhS /dev/stdin \
                    | samtools sort -@ {params.samtools_sort_threads} -m 1G /dev/stdin -T {params.sort_tmp:q} -O bam \
                    | samtools view -h /dev/stdin \
                    | {params.runner:q} -m oriongeno.evidence_tools.cli fix-splice-junctions {input.est:q} \
                    | {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline duplicate-alt-est-sam \
                    | samtools view -bhS /dev/stdin > {params.tmp_sorted:q}
                mv {params.tmp_sorted:q} {output.sorted_bam:q}
                rm -f {output.sorted_bam:q}.bak
                test -s {output.sorted_bam:q}
                echo "Filtered and splice-corrected EST alignments for {wildcards.sample}" > {log:q}
                """


        rule oriongeno_evidence_est_stringtie:
            input:
                sorted_bam=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam.sorted.bam"),
            output:
                gtf=os.path.join(EVIDENCE_WORK_DIR, "{sample}.bam.sorted.bam.gtf"),
            wildcard_constraints:
                sample=_wildcard_choices(EVIDENCE_EST_SAMPLE_IDS),
            log:
                os.path.join(EVIDENCE_LOG_DIR, "01d_{sample}_est_stringtie.log"),
            benchmark:
                _benchmark_file("01d_{sample}_est_stringtie"),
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
                    -g 1 \
                    -m 100 \
                    -t \
                    -j 1 \
                    -l REFSTRG \
                    -f 0.01 \
                    -c 1 \
                    -p {params.stringtie_threads} \
                    {input.sorted_bam:q} \
                    -o {params.tmp_gtf:q} \
                    > {log:q} 2>&1
                mv {params.tmp_gtf:q} {output.gtf:q}
                test -s {output.gtf:q}
                """
