rule oriongeno_evidence_transcript_merge:
    input:
        genome=config["genome"],
        assembly=EVIDENCE_MARKER_TRANSCRIPT_ASSEMBLY,
        evidence=EVIDENCE_INPUT_FILES,
        gtfs=EVIDENCE_TRANSCRIPT_SAMPLE_GTFS,
    output:
        merged_gtf=EVIDENCE_MERGED_TRANSCRIPTS_GTF,
        global_gtf=EVIDENCE_GLOBAL_GTF or [],
        support=EVIDENCE_TISSUE_SUPPORT or [],
        global_support=EVIDENCE_GLOBAL_GTF + ".tissue.tsv" if EVIDENCE_GLOBAL_GTF else [],
    log:
        os.path.join(EVIDENCE_LOG_DIR, "02_transcript_merge.log"),
    benchmark:
        _benchmark_file("02_transcript_merge"),
    threads:
        EVIDENCE_GFFCOMPARE_THREADS,
    resources:
        mem_mb=memory_request(EVIDENCE_GFFCOMPARE_MEM_MB, workflow.global_resources.get("mem_mb")),
    params:
        runner=RUNNER,
        env_prefix=ENV_PREFIX,
        work_dir=EVIDENCE_WORK_DIR,
        global_gtf=os.path.abspath(EVIDENCE_GLOBAL_GTF) if EVIDENCE_GLOBAL_GTF else "",
        merged_name=f"{EVIDENCE_GENOME_PREFIX}.merged.gtf",
        tmp_merged=f"{EVIDENCE_GENOME_PREFIX}.merged.gtf.tmp",
        tmp_prefix=f"{EVIDENCE_GENOME_PREFIX}.tmp",
        tmp2_combined=f"{EVIDENCE_GENOME_PREFIX}.tmp2.combined.gtf",
        max_tpm_tmp=f"{EVIDENCE_GENOME_PREFIX}.max_tpm.samples.tmp",
        max_tpm=f"{EVIDENCE_GENOME_PREFIX}.max_tpm.samples.txt",
        gtf_names=[os.path.basename(path) for path in EVIDENCE_TRANSCRIPT_SAMPLE_GTFS],
        tissue_labels=json.dumps([sample.get("tissue", "") for sample in EVIDENCE_TRANSCRIPT_SAMPLES]),
    shell:
        r"""
        mkdir -p {params.work_dir:q} "$(dirname {output.merged_gtf})" "$(dirname {log})"
        REPO_DIR="$PWD"
        LOG_PATH={log:q}
        case "$LOG_PATH" in /*) ;; *) LOG_PATH="$REPO_DIR/$LOG_PATH" ;; esac
        export PATH="{params.env_prefix}/bin:$PATH"
        export PYTHONPATH="$REPO_DIR${{PYTHONPATH:+:$PYTHONPATH}}"
        GLOBAL_GTF={params.global_gtf:q}
        support_args=()
        if [ -n "$GLOBAL_GTF" ]; then
            mkdir -p "$(dirname "$GLOBAL_GTF")"
            support_args=(--tissue-support-out {params.merged_name:q}.tissue.tsv)
        fi
        cd {params.work_dir:q}
        gtfs=({params.gtf_names:q})
        OUTCOUNT=${{#gtfs[@]}}
        if [ "$OUTCOUNT" -eq 0 ]; then
            echo "No declared transcript GTF input files found after transcript assembly." > "$LOG_PATH"
            exit 1
        fi
        for gtf in "${{gtfs[@]}}"; do
            if [ ! -s "$gtf" ]; then
                echo "Declared transcript GTF is missing or empty: $gtf" > "$LOG_PATH"
                exit 1
            fi
        done
        NUM_TISSUES=$(printf '%s\n' "${{gtfs[@]}}" | awk '$0 !~ /_lr\.bam\.sorted\.bam\.gtf$/ {{n++}} END {{print n+0}}')
        if printf '%s\n' "${{gtfs[@]}}" | grep -qx 'tissue0\.bam\.sorted\.bam\.gtf'; then
            NUM_TISSUES=$((NUM_TISSUES - 1))
        fi
        if [ "$OUTCOUNT" -eq 1 ]; then
            echo "Merging a single transcript assembly" > "$LOG_PATH"
            cat "${{gtfs[@]}}" \
                | grep -v '^#' \
                | {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline single-tissue-merge-gtf \
                    --tissue-labels {params.tissue_labels:q} "${{support_args[@]}}" \
                > {params.tmp_merged:q} 2>> "$LOG_PATH"
            mv {params.tmp_merged:q} {params.merged_name:q}
            if [ -n "$GLOBAL_GTF" ]; then
                cp {params.merged_name:q} "$GLOBAL_GTF"
                cp {params.merged_name:q}.tissue.tsv "$GLOBAL_GTF.tissue.tsv"
            fi
        elif [ "$OUTCOUNT" -ge "$NUM_TISSUES" ]; then
            echo "Merging transcript assemblies" > "$LOG_PATH"
            gffcompare -ST "${{gtfs[@]}}" \
                -o {params.tmp_prefix:q} \
                -p MSTRG \
                > gffcompare.out 2>&1
            cat gffcompare.out >> "$LOG_PATH"
            test -s {params.tmp_prefix:q}.combined.gtf
            test -s {params.tmp_prefix:q}.tracking
            awk '{{
                split($1, id, "|")
                tpm = num_samples = 0
                queries = ""
                for (i = 5; i <= NF; i++) {{
                    if ($i !~ /^q/) continue
                    num_samples++
                    split($i, a, "|")
                    if (a[5] > tpm) tpm = a[5]
                    queries = queries " " substr($i, 1, index($i, ":") - 1)
                }}
                print id[1] " " tpm " " num_samples queries
            }}' \
                {params.tmp_prefix:q}.tracking \
                > {params.max_tpm_tmp:q}
            test -s {params.max_tpm_tmp:q}
            mv {params.max_tpm_tmp:q} {params.max_tpm:q}
            {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline multi-tissue-merge-gtf \
                {params.max_tpm:q} \
                "$NUM_TISSUES" \
                --tissue-labels {params.tissue_labels:q} "${{support_args[@]}}" \
                < {params.tmp_prefix:q}.combined.gtf \
                > {params.tmp2_combined:q} 2>> "$LOG_PATH"
            test -s {params.tmp2_combined:q}
            mv {params.tmp2_combined:q} {params.merged_name:q}
            if [ -n "$GLOBAL_GTF" ]; then
                {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline multi-tissue-merge-gtf \
                    {params.max_tpm:q} "$NUM_TISSUES" --global-only \
                    --tissue-labels {params.tissue_labels:q} --tissue-support-out "$GLOBAL_GTF.tissue.tsv" \
                    < {params.tmp_prefix:q}.combined.gtf \
                    > "$GLOBAL_GTF.tmp" 2>> "$LOG_PATH"
                if [ ! -s "$GLOBAL_GTF.tmp" ]; then
                    echo "No transcripts passed global support or TPM filtering." >> "$LOG_PATH"
                    exit 1
                fi
                mv "$GLOBAL_GTF.tmp" "$GLOBAL_GTF"
            fi
            rm -f {params.tmp_prefix:q}.combined.gtf {params.tmp_prefix:q}.tracking \
                {params.tmp_prefix:q}.loci {params.tmp_prefix:q}.redundant.gtf \
                {params.tmp_prefix:q} {params.max_tpm:q}
        else
            echo "One or more StringTie jobs failed to run properly." > "$LOG_PATH"
            exit 1
        fi
        test -s {params.merged_name:q}
        """
