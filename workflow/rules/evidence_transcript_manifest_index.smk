rule oriongeno_evidence_rnaseq_manifest:
    input:
        evidence=EVIDENCE_TRANSCRIPT_INPUT_FILES,
    output:
        manifest=EVIDENCE_RNASEQ_MANIFEST,
    log:
        os.path.join(EVIDENCE_LOG_DIR, "00_rnaseq_manifest.log"),
    params:
        runner=RUNNER,
        rnaseq=_abs_optional_cli("--rnaseq-list", EVIDENCE_CONFIG.get("rnaseq_list", "")),
        est=_abs_optional_cli("--est", EVIDENCE_CONFIG.get("est", "")),
    shell:
        r"""
        mkdir -p "$(dirname {output.manifest})" "$(dirname {log})"
        {params.runner:q} -m oriongeno.evidence_tools.cli rnaseq-manifest \
            {params.rnaseq} \
            {params.est} \
            > {output.manifest:q} 2> {log:q}
        test -s {output.manifest:q}
        """


if RUN_DIRECT_TRANSCRIPT_ASSEMBLY:

    rule oriongeno_evidence_max_intron:
        input:
            genome=config["genome"],
        output:
            max_intron=EVIDENCE_MAX_INTRON_TXT,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "01a_max_intron.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            configured_max_intron=EVIDENCE_CONFIG.get("max_intron", "") or "",
            ploidy=EVIDENCE_CONFIG.get("ploidy", "") or "2",
            tmp_max_intron=f"{EVIDENCE_MAX_INTRON_TXT}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.max_intron})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            MAX_INTRON={params.configured_max_intron:q}
            if [ -z "$MAX_INTRON" ] || ! [ "$MAX_INTRON" -gt 1 ] 2>/dev/null; then
                MAX_INTRON=$(
                    {params.runner:q} -m oriongeno.evidence_tools.cli fasta-tool n50 {input.genome:q} \
                        | {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline auto-max-intron {params.ploidy:q}
                )
            fi
            printf '%s\n' "$MAX_INTRON" > {params.tmp_max_intron:q}
            mv {params.tmp_max_intron:q} {output.max_intron:q}
            echo "Maximum intron size: $MAX_INTRON" > {log:q}
            """


    checkpoint oriongeno_evidence_hisat2_index_format:
        input:
            genome=config["genome"],
        output:
            format=EVIDENCE_HISAT2_INDEX_FORMAT,
        run:
            Path(output.format).parent.mkdir(parents=True, exist_ok=True)
            Path(output.format).write_text(hisat2_index_extension(input.genome) + "\n", encoding="utf-8")


    rule oriongeno_evidence_hisat2_index:
        input:
            genome=config["genome"],
            format=EVIDENCE_HISAT2_INDEX_FORMAT,
        output:
            components=expand(EVIDENCE_HISAT2_INDEX_PREFIX + ".{part}.{index_ext}",
                              part=range(1, 9), allow_missing=True),
        wildcard_constraints:
            index_ext="ht2|ht2l",
        log:
            os.path.join(EVIDENCE_LOG_DIR, "01b_hisat2_index_{index_ext}.log"),
        benchmark:
            _benchmark_file("01b_hisat2_index_{index_ext}"),
        threads:
            EVIDENCE_HISAT2_BUILD_THREADS,
        resources:
            mem_mb=memory_request(EVIDENCE_HISAT2_BUILD_MEM_MB, workflow.global_resources.get("mem_mb")),
        params:
            env_prefix=ENV_PREFIX,
            index_prefix=EVIDENCE_HISAT2_INDEX_PREFIX,
            runner=RUNNER,
            validator=os.fspath(WORKFLOW_DIR / "lib" / "runtime_resources.py"),
            format_flag=lambda wildcards: "--large-index" if wildcards.index_ext == "ht2l" else "",
        shell:
            r"""
            mkdir -p "$(dirname {params.index_prefix:q})" "$(dirname {log:q})"
            export PATH="{params.env_prefix}/bin:$PATH"
            test "$(cat {input.format:q})" = {wildcards.index_ext:q}
            INDEX_TMP=$(mktemp -d {params.index_prefix:q}.build.XXXXXX)
            trap 'rm -rf "$INDEX_TMP"' EXIT
            hisat2-build -p {threads} {params.format_flag} {input.genome:q} "$INDEX_TMP/index" > {log:q} 2>&1
            {params.runner:q} {params.validator:q} "$INDEX_TMP/index" >> {log:q} 2>&1
            for part in 1 2 3 4 5 6 7 8; do
                test -s "$INDEX_TMP/index.$part".{wildcards.index_ext:q}
            done
            # Publish only a complete successful build; stale components from a
            # previous build must not make a partial rebuild pass validation.
            for suffix in ht2 ht2l; do
                for part in 1 2 3 4 5 6 7 8; do
                    rm -f {params.index_prefix:q}."$part"."$suffix"
                done
            done
            for component in "$INDEX_TMP"/index.*; do
                suffix=${{component##*/index.}}
                mv "$component" {params.index_prefix:q}."$suffix"
            done
            """
