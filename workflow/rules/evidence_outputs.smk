if RUN_SWISSPROT_DOWNLOAD:

    rule oriongeno_evidence_swissprot:
        output:
            uniprot=EVIDENCE_FUNCTIONAL_UNIPROT,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "14_swissprot.log"),
        params:
            gz=f"{EVIDENCE_FUNCTIONAL_UNIPROT}.gz",
        shell:
            r"""
            mkdir -p "$(dirname {output.uniprot})" "$(dirname {log})"
            wget \
                https://ftp.uniprot.org/pub/databases/uniprot/knowledgebase/complete/uniprot_sprot.fasta.gz \
                -O {params.gz:q} \
                > {log:q} 2>&1
            gunzip -f {params.gz:q} >> {log:q} 2>&1
            test -s {output.uniprot:q}
            """


if RUN_FUNCTIONAL_EVIDENCE:


    rule oriongeno_evidence_functional_diamond_db:
        input:
            uniprot=EVIDENCE_FUNCTIONAL_UNIPROT,
        output:
            dmnd=EVIDENCE_FUNCTIONAL_DIAMOND_DB,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "15_functional_diamond_db.log"),
        resources:
            mem_mb=memory_request(EVIDENCE_DIAMOND_MEM_MB, workflow.global_resources.get("mem_mb")),
        params:
            db_prefix=EVIDENCE_FUNCTIONAL_DB_PREFIX,
            env_prefix=ENV_PREFIX,
        shell:
            r"""
            mkdir -p "$(dirname {output.dmnd})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            diamond makedb \
                --in {input.uniprot:q} \
                --db {params.db_prefix:q} \
                > {log:q} 2>&1
            """


    rule oriongeno_evidence_functional_diamond:
        input:
            proteins=EVIDENCE_STAGE_PROTEINS,
            db_dmnd=EVIDENCE_FUNCTIONAL_DIAMOND_DB,
        output:
            blastp=EVIDENCE_FUNCTIONAL_BLASTP,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "16_functional_diamond.log"),
        benchmark:
            _benchmark_file("16_functional_diamond"),
        threads:
            EVIDENCE_DIAMOND_THREADS,
        resources:
            mem_mb=memory_request(EVIDENCE_DIAMOND_MEM_MB, workflow.global_resources.get("mem_mb")),
        params:
            db_prefix=EVIDENCE_FUNCTIONAL_DB_PREFIX,
            env_prefix=ENV_PREFIX,
            diamond_threads=_scaled_tool_threads(EVIDENCE_DIAMOND_THREADS),
            tmp_blastp=f"{EVIDENCE_FUNCTIONAL_BLASTP}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.blastp})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            diamond blastp \
                --db {params.db_prefix:q} \
                --query {input.proteins:q} \
                --out {params.tmp_blastp:q} \
                --evalue 0.000001 \
                --outfmt 6 \
                --max-target-seqs 1 \
                --max-hsps 1 \
                --threads {params.diamond_threads} \
                > {log:q} 2>&1
            mv {params.tmp_blastp:q} {output.blastp:q}
            """


    rule oriongeno_evidence_functional_annotation:
        input:
            uniprot=EVIDENCE_FUNCTIONAL_UNIPROT,
            blastp=EVIDENCE_FUNCTIONAL_BLASTP,
            pseudogenes=EVIDENCE_INTEGRATED_PSEUDOGENE_GFF,
            stage_proteins=EVIDENCE_STAGE_PROTEINS,
            stage_transcripts=EVIDENCE_STAGE_TRANSCRIPTS,
        output:
            functional_gff=EVIDENCE_FUNCTIONAL_GFF,
            proteins=EVIDENCE_FUNCTIONAL_PROTEINS,
            transcripts=EVIDENCE_FUNCTIONAL_TRANSCRIPTS,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "17_functional_annotation.log"),
        params:
            runner=RUNNER,
            tmp_gff=f"{EVIDENCE_FUNCTIONAL_GFF}.tmp",
            tmp_proteins=f"{EVIDENCE_FUNCTIONAL_PROTEINS}.tmp",
            tmp_transcripts=f"{EVIDENCE_FUNCTIONAL_TRANSCRIPTS}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.functional_gff})" \
                "$(dirname {output.proteins})" "$(dirname {output.transcripts})" "$(dirname {log})"
            echo "Writing functional annotation products" > {log:q}
            {params.runner} -m oriongeno.evidence_tools.cli functional-annotation-gff \
                {input.uniprot:q} \
                {input.blastp:q} \
                {input.pseudogenes:q} \
                > {params.tmp_gff:q} 2>> {log:q}
            mv {params.tmp_gff:q} {output.functional_gff:q}
            {params.runner} -m oriongeno.evidence_tools.cli functional-annotation-fasta \
                {input.uniprot:q} \
                {input.blastp:q} \
                {input.stage_proteins:q} \
                > {params.tmp_proteins:q} 2>> {log:q}
            mv {params.tmp_proteins:q} {output.proteins:q}
            {params.runner} -m oriongeno.evidence_tools.cli functional-annotation-fasta \
                {input.uniprot:q} \
                {input.blastp:q} \
                {input.stage_transcripts:q} \
                > {params.tmp_transcripts:q} 2>> {log:q}
            mv {params.tmp_transcripts:q} {output.transcripts:q}
            test -s {output.functional_gff:q}
            test -s {output.proteins:q}
            test -s {output.transcripts:q}
            """


if RUN_EXTRA_FEATURES:

    rule oriongeno_evidence_extra_features:
        input:
            base_gff=EVIDENCE_EXTRA_BASE_GFF,
            extra_gff=EVIDENCE_CONFIG.get("extra_gff", ""),
        output:
            extra_gff=EVIDENCE_EXTRA_GFF,
        log:
            EVIDENCE_EXTRA_LOG,
        params:
            runner=RUNNER,
            tmp_gff=f"{EVIDENCE_EXTRA_GFF}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.extra_gff})" "$(dirname {log})"
            echo "Adding extra features from {input.extra_gff}" > {log:q}
            {params.runner} -m oriongeno.evidence_tools.cli add-features \
                {input.base_gff:q} \
                {input.extra_gff:q} \
                > {params.tmp_gff:q} 2>> {log:q}
            mv {params.tmp_gff:q} {output.extra_gff:q}
            test -s {output.extra_gff:q}
            """


rule oriongeno_external_evidence:
    input:
        gff=EVIDENCE_FINAL_GFF,
        proteins=EVIDENCE_FINAL_PROTEINS,
        transcripts=EVIDENCE_FINAL_TRANSCRIPTS,
    output:
        gff=EVIDENCE_GFF,
        proteins=EVIDENCE_PROTEINS,
        transcripts=EVIDENCE_TRANSCRIPTS,
        summary=EVIDENCE_SUMMARY,
    log:
        EVIDENCE_CONFIG.get("log", "logs/oriongeno_evidence.log"),
    benchmark:
        _benchmark_file("99_external_evidence_export"),
    threads:
        EVIDENCE_EXPORT_THREADS,
    resources:
        mem_mb=memory_request(EVIDENCE_EXPORT_MEM_MB, workflow.global_resources.get("mem_mb")),
    params:
        runner=RUNNER,
    shell:
        r"""
        mkdir -p "$(dirname {output.gff})" "$(dirname {output.proteins})" \
            "$(dirname {output.transcripts})" "$(dirname {output.summary})" "$(dirname {log})"
        {params.runner} -m oriongeno evidence-export \
            --gff {input.gff:q} \
            --proteins {input.proteins:q} \
            --transcripts {input.transcripts:q} \
            --output-gff {output.gff:q} \
            --output-proteins {output.proteins:q} \
            --output-transcripts {output.transcripts:q} \
            --summary {output.summary:q} \
            > {log:q} 2>&1
        """
