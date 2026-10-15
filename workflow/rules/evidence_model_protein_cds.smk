if RUN_PROTEIN_DEDUPLICATE:

    rule oriongeno_evidence_protein_deduplicate:
        input:
            proteins=EVIDENCE_PROTEIN_SOURCE_FASTA,
        output:
            deduplicated=EVIDENCE_DEDUPLICATED_PROTEINS,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "03_protein_deduplicate.log"),
        params:
            runner=RUNNER,
            tmp_deduplicated=f"{EVIDENCE_DEDUPLICATED_PROTEINS}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.deduplicated})" "$(dirname {log})"
            {params.runner} -m oriongeno.evidence_tools.cli deduplicate-proteins \
                {input.proteins:q} \
                > {params.tmp_deduplicated:q} 2> {log:q}
            mv {params.tmp_deduplicated:q} {output.deduplicated:q}
            test -s {output.deduplicated:q}
            grep -q '^>' {output.deduplicated:q}
            """


if RUN_PROTEIN_DEDUPLICATE:

    rule oriongeno_evidence_protein_alignment:
        input:
            genome=config["genome"],
            transcripts=EVIDENCE_MERGED_TRANSCRIPTS_GTF,
            deduplicated=EVIDENCE_DEDUPLICATED_PROTEINS,
        output:
            alignment_gff=EVIDENCE_PROTEIN_ALIGNMENT_GFF,
            raw_alignment=EVIDENCE_RAW_PROTEIN_ALIGNMENT,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "04_protein_alignment.log"),
        benchmark:
            _benchmark_file("04_protein_alignment"),
        threads:
            EVIDENCE_MINIPROT_THREADS,
        resources:
            mem_mb=EVIDENCE_MINIPROT_MEM_MB,
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            miniprot_threads=_scaled_tool_threads(EVIDENCE_MINIPROT_THREADS),
            max_intron=EVIDENCE_CONFIG.get("max_intron", "") or "",
            ploidy=EVIDENCE_CONFIG.get("ploidy", "") or "2",
            tmp_alignment=f"{EVIDENCE_PROTEIN_ALIGNMENT_GFF}.tmp",
            tmp_raw=f"{EVIDENCE_RAW_PROTEIN_ALIGNMENT}.tmp",
            query_fasta=f"{EVIDENCE_PROTEIN_ALIGNMENT_GFF}.query.faa",
            miniprot_log=os.path.join(EVIDENCE_LOG_DIR, "04_miniprot.err"),
        shell:
            r"""
            mkdir -p "$(dirname {output.alignment_gff})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            MAX_INTRON={params.max_intron:q}
            if [ -z "$MAX_INTRON" ] || ! [ "$MAX_INTRON" -gt 1 ] 2>/dev/null; then
                MAX_INTRON=$(
                    {params.runner} -m oriongeno.evidence_tools.cli fasta-tool n50 {input.genome:q} \
                        | {params.runner} -m oriongeno.evidence_tools.cli evidence-inline auto-max-intron {params.ploidy:q}
                )
            fi
            KMERVALUE=$(
                {params.runner} -m oriongeno.evidence_tools.cli evidence-inline kmer-value {input.genome:q}
            )
            echo "Aligning proteins to the genome with miniprot" > {log:q}
            echo "Maximum intron size: $MAX_INTRON" >> {log:q}
            echo "miniprot k-mer value: $KMERVALUE" >> {log:q}
            rm -f {params.query_fasta:q}
            cp {input.deduplicated:q} {params.query_fasta:q}
            test -s {params.query_fasta:q}
            grep -q '^>' {params.query_fasta:q}
            set -o pipefail
            miniprot -p 0.95 \
                -N 20 \
                -k "$KMERVALUE" \
                -t {params.miniprot_threads} \
                -G "$MAX_INTRON" \
                --gff \
                {input.genome:q} \
                {params.query_fasta:q} \
                2> {params.miniprot_log:q} \
                | tee {params.tmp_raw:q} \
                | {params.runner} -m oriongeno.evidence_tools.cli convert-miniprot-gff \
                > {params.tmp_alignment:q} 2>> {log:q}
            cat {params.miniprot_log:q} >> {log:q}
            rm -f {params.query_fasta:q}
            mv {params.tmp_alignment:q} {output.alignment_gff:q}
            mv {params.tmp_raw:q} {output.raw_alignment:q}
            """

elif RUN_DIRECT_EMPTY_PROTEIN_ALIGNMENT:

    rule oriongeno_evidence_protein_alignment:
        input:
            genome=config["genome"],
            transcripts=EVIDENCE_MERGED_TRANSCRIPTS_GTF,
            cds=EVIDENCE_CONFIG.get("cds", ""),
        output:
            alignment_gff=EVIDENCE_PROTEIN_ALIGNMENT_GFF,
            raw_alignment=EVIDENCE_RAW_PROTEIN_ALIGNMENT,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "04_protein_alignment.log"),
        shell:
            r"""
            mkdir -p "$(dirname {output.alignment_gff})" "$(dirname {log})"
            echo "No protein FASTA configured; using CDS-only alignment placeholder." > {log:q}
            : > {output.alignment_gff:q}
            : > {output.raw_alignment:q}
            """


if RUN_DIRECT_FIXED_ALIGNMENT:

    if RUN_CDS_EVIDENCE:

        rule oriongeno_evidence_external_cds_alignment:
            input:
                cds=EVIDENCE_CONFIG.get("cds", ""),
            output:
                external_cds=EVIDENCE_EXTERNAL_CDS_GFF,
            log:
                os.path.join(EVIDENCE_LOG_DIR, "05a_external_cds_alignment.log"),
            params:
                runner=RUNNER,
                env_prefix=ENV_PREFIX,
                tmp_external_cds=f"{EVIDENCE_EXTERNAL_CDS_GFF}.tmp",
            shell:
                r"""
                mkdir -p "$(dirname {output.external_cds})" "$(dirname {log})"
                export PATH="{params.env_prefix}/bin:$PATH"
                set -o pipefail
                {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline ensure-gff-strand \
                    < {input.cds:q} \
                    | gffread -C -F \
                    | {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline external-cds-parent-features \
                    | gffread -F \
                    | {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline external-transcripts-to-genes \
                    > {params.tmp_external_cds:q} 2> {log:q}
                mv {params.tmp_external_cds:q} {output.external_cds:q}
                test -s {output.external_cds:q}
                """


        rule oriongeno_evidence_cds_proteins:
            input:
                genome=config["genome"],
                cds=EVIDENCE_CONFIG.get("cds", ""),
            output:
                proteins=EVIDENCE_CDS_PROTEINS,
            log:
                os.path.join(EVIDENCE_LOG_DIR, "05b_external_cds_proteins.log"),
            params:
                runner=RUNNER,
                env_prefix=ENV_PREFIX,
                tmp_proteins=f"{EVIDENCE_CDS_PROTEINS}.tmp",
            shell:
                r"""
                mkdir -p "$(dirname {output.proteins})" "$(dirname {log})"
                export PATH="{params.env_prefix}/bin:$PATH"
                set -o pipefail
                {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline ensure-gff-strand \
                    < {input.cds:q} \
                    | gffread -y {params.tmp_proteins:q} -g {input.genome:q} \
                    > {log:q} 2>&1
                mv {params.tmp_proteins:q} {output.proteins:q}
                test -s {output.proteins:q}
                """


        if RUN_PROTEIN_DEDUPLICATE:

            rule oriongeno_evidence_protein_source_with_external_cds:
                input:
                    deduplicated=EVIDENCE_DEDUPLICATED_PROTEINS,
                    cds_proteins=EVIDENCE_CDS_PROTEINS,
                output:
                    proteins=EVIDENCE_COMBINED_PROTEINS,
                log:
                    os.path.join(EVIDENCE_LOG_DIR, "05c_protein_source_with_external_cds.log"),
                params:
                    tmp_proteins=f"{EVIDENCE_COMBINED_PROTEINS}.tmp",
                shell:
                    r"""
                    mkdir -p "$(dirname {output.proteins})" "$(dirname {log})"
                    cat {input.deduplicated:q} {input.cds_proteins:q} \
                        > {params.tmp_proteins:q} 2> {log:q}
                    mv {params.tmp_proteins:q} {output.proteins:q}
                    test -s {output.proteins:q}
                    """


    if RUN_CDS_EVIDENCE and RUN_PROTEIN_DEDUPLICATE:

        rule oriongeno_evidence_fixed_alignment:
            input:
                transcripts=EVIDENCE_MERGED_TRANSCRIPTS_GTF,
                protein_alignment=EVIDENCE_PROTEIN_ALIGNMENT_GFF,
                external_cds=EVIDENCE_EXTERNAL_CDS_GFF,
                combined_proteins=EVIDENCE_COMBINED_PROTEINS,
            output:
                fixed_alignment=EVIDENCE_FIXED_ALIGNMENT_GFF,
            log:
                os.path.join(EVIDENCE_LOG_DIR, "05_fixed_alignment.log"),
            params:
                runner=RUNNER,
                env_prefix=ENV_PREFIX,
                tmp_fixed=f"{EVIDENCE_FIXED_ALIGNMENT_GFF}.tmp",
                tmp_fixed_protein=f"{EVIDENCE_FIXED_ALIGNMENT_GFF}.protein.tmp",
            shell:
                r"""
                mkdir -p "$(dirname {output.fixed_alignment})" "$(dirname {log})"
                export PATH="{params.env_prefix}/bin:$PATH"
                set -o pipefail
                gffread -F \
                    <({params.runner:q} -m oriongeno.evidence_tools.cli fix-suspect-introns \
                        {input.transcripts:q} \
                        < {input.protein_alignment:q}) \
                    > {params.tmp_fixed_protein:q} 2> {log:q}
                cat {input.external_cds:q} {params.tmp_fixed_protein:q} \
                    > {params.tmp_fixed:q} 2>> {log:q}
                mv {params.tmp_fixed:q} {output.fixed_alignment:q}
                rm -f {params.tmp_fixed_protein:q}
                test -s {output.fixed_alignment:q}
                """

    elif RUN_CDS_EVIDENCE:

        rule oriongeno_evidence_fixed_alignment:
            input:
                protein_alignment=EVIDENCE_PROTEIN_ALIGNMENT_GFF,
                external_cds=EVIDENCE_EXTERNAL_CDS_GFF,
                cds_proteins=EVIDENCE_CDS_PROTEINS,
            output:
                fixed_alignment=EVIDENCE_FIXED_ALIGNMENT_GFF,
            log:
                os.path.join(EVIDENCE_LOG_DIR, "05_fixed_alignment.log"),
            params:
                tmp_fixed=f"{EVIDENCE_FIXED_ALIGNMENT_GFF}.tmp",
            shell:
                r"""
                mkdir -p "$(dirname {output.fixed_alignment})" "$(dirname {log})"
                cp {input.external_cds:q} {params.tmp_fixed:q} 2> {log:q}
                mv {params.tmp_fixed:q} {output.fixed_alignment:q}
                test -s {output.fixed_alignment:q}
                """

    else:

        rule oriongeno_evidence_fixed_alignment:
            input:
                transcripts=EVIDENCE_MERGED_TRANSCRIPTS_GTF,
                protein_alignment=EVIDENCE_PROTEIN_ALIGNMENT_GFF,
            output:
                fixed_alignment=EVIDENCE_FIXED_ALIGNMENT_GFF,
            log:
                os.path.join(EVIDENCE_LOG_DIR, "05_fixed_alignment.log"),
            params:
                runner=RUNNER,
                env_prefix=ENV_PREFIX,
                tmp_fixed=f"{EVIDENCE_FIXED_ALIGNMENT_GFF}.tmp",
            shell:
                r"""
                mkdir -p "$(dirname {output.fixed_alignment})" "$(dirname {log})"
                export PATH="{params.env_prefix}/bin:$PATH"
                if [ -s {input.protein_alignment:q} ]; then
                    set -o pipefail
                    gffread -F {input.protein_alignment:q} \
                        > {params.tmp_fixed:q} 2> {log:q}
                else
                    echo "Protein alignment is empty; cannot derive fixed protein alignment." > {log:q}
                    exit 1
                fi
                mv {params.tmp_fixed:q} {output.fixed_alignment:q}
                test -s {output.fixed_alignment:q}
                """
