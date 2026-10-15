if RUN_JUNCTION_READ_STATS and EVIDENCE_SHORT_JUNCTION_SAMPLE_IDS:

    rule oriongeno_evidence_short_junction_read_stats:
        input:
            bam=_primary_sorted_bam,
        output:
            stats=_work_file("{sample}.short.junction_read_stats.tsv"),
            summary=_work_file("{sample}.short.junction_read_stats.summary.json"),
        log:
            os.path.join(EVIDENCE_LOG_DIR, "01d_{sample}_primary_junction_stats.log"),
        threads:
            int(EVIDENCE_JUNCTION_READ_STATS_CONFIG.get("samtools_threads", JUNCTION_READ_DEFAULTS["samtools_threads"]))
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            unique_mapq=EVIDENCE_JUNCTION_READ_STATS_CONFIG.get(
                "unique_mapq_threshold", JUNCTION_READ_DEFAULTS["unique_mapq_threshold"]
            ),
            high_mapq=EVIDENCE_JUNCTION_READ_STATS_CONFIG.get(
                "high_mapq_threshold", JUNCTION_READ_DEFAULTS["high_mapq_threshold"]
            ),
            duplicate_arg=_boolean_optional_cli(
                "--exclude-duplicates",
                EVIDENCE_JUNCTION_READ_STATS_CONFIG.get("exclude_duplicates", JUNCTION_READ_DEFAULTS["exclude_duplicates"]),
            ),
            secondary_arg=_flag_cli(
                "--include-secondary",
                EVIDENCE_JUNCTION_READ_STATS_CONFIG.get("include_secondary", JUNCTION_READ_DEFAULTS["include_secondary"]),
            ),
            supplementary_arg=_flag_cli(
                "--include-supplementary",
                EVIDENCE_JUNCTION_READ_STATS_CONFIG.get("include_supplementary", JUNCTION_READ_DEFAULTS["include_supplementary"]),
            ),
        wildcard_constraints:
            sample=_wildcard_choices(EVIDENCE_SHORT_JUNCTION_SAMPLE_IDS),
        shell:
            r"""
            mkdir -p "$(dirname {output.stats})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            {params.runner:q} -m oriongeno.evidence_tools.cli junction-read-stats \
                --bam {input.bam:q} \
                --output {output.stats:q} \
                --summary {output.summary:q} \
                --sample-label {wildcards.sample:q} \
                --library-type short \
                --threads {threads} \
                --unique-mapq-threshold {params.unique_mapq} \
                --high-mapq-threshold {params.high_mapq} \
                {params.duplicate_arg} \
                {params.secondary_arg} \
                {params.supplementary_arg} \
                > {log:q} 2>&1
            test -s {output.stats:q}
            """


if RUN_JUNCTION_READ_STATS and EVIDENCE_LONG_JUNCTION_SAMPLE_IDS:

    rule oriongeno_evidence_long_junction_read_stats:
        input:
            bam=_junction_long_bam,
        output:
            stats=_work_file("{sample}.long.junction_read_stats.tsv"),
            summary=_work_file("{sample}.long.junction_read_stats.summary.json"),
        log:
            os.path.join(EVIDENCE_LOG_DIR, "01d_{sample}_long_junction_stats.log"),
        threads:
            int(EVIDENCE_JUNCTION_READ_STATS_CONFIG.get("samtools_threads", JUNCTION_READ_DEFAULTS["samtools_threads"]))
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            unique_mapq=EVIDENCE_JUNCTION_READ_STATS_CONFIG.get(
                "unique_mapq_threshold", JUNCTION_READ_DEFAULTS["unique_mapq_threshold"]
            ),
            high_mapq=EVIDENCE_JUNCTION_READ_STATS_CONFIG.get(
                "high_mapq_threshold", JUNCTION_READ_DEFAULTS["high_mapq_threshold"]
            ),
            duplicate_arg=_boolean_optional_cli(
                "--exclude-duplicates",
                EVIDENCE_JUNCTION_READ_STATS_CONFIG.get("exclude_duplicates", JUNCTION_READ_DEFAULTS["exclude_duplicates"]),
            ),
            secondary_arg=_flag_cli(
                "--include-secondary",
                EVIDENCE_JUNCTION_READ_STATS_CONFIG.get("include_secondary", JUNCTION_READ_DEFAULTS["include_secondary"]),
            ),
            supplementary_arg=_flag_cli(
                "--include-supplementary",
                EVIDENCE_JUNCTION_READ_STATS_CONFIG.get("include_supplementary", JUNCTION_READ_DEFAULTS["include_supplementary"]),
            ),
        wildcard_constraints:
            sample=_wildcard_choices(EVIDENCE_LONG_JUNCTION_SAMPLE_IDS),
        shell:
            r"""
            mkdir -p "$(dirname {output.stats})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            {params.runner:q} -m oriongeno.evidence_tools.cli junction-read-stats \
                --bam {input.bam:q} \
                --output {output.stats:q} \
                --summary {output.summary:q} \
                --sample-label {wildcards.sample:q} \
                --library-type long \
                --threads {threads} \
                --unique-mapq-threshold {params.unique_mapq} \
                --high-mapq-threshold {params.high_mapq} \
                {params.duplicate_arg} \
                {params.secondary_arg} \
                {params.supplementary_arg} \
                > {log:q} 2>&1
            test -s {output.stats:q}
            """
