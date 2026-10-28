rule oriongeno_evidence_locus_transcript_map:
    input:
        kept_models=EVIDENCE_KEPT_GFF,
    output:
        standard_kept=EVIDENCE_STANDARD_KEPT_GFF,
        locus_transcripts=EVIDENCE_LOCUS_TRANSCRIPTS,
    log:
        os.path.join(EVIDENCE_LOG_DIR, "06_locus_transcript_map.log"),
    params:
        runner=RUNNER,
        env_prefix=ENV_PREFIX,
    shell:
        r"""
        mkdir -p "$(dirname {output.standard_kept})" "$(dirname {output.locus_transcripts})" "$(dirname {log})"
        export PATH="{params.env_prefix}/bin:$PATH"
        set -o pipefail
        {{
            gffread -F {input.kept_models:q} \
                | tee {output.standard_kept:q} \
                | {params.runner} -m oriongeno.evidence_tools.cli evidence-inline k-std-locus-input \
                | gffread --cluster-only \
                | awk -F '\t' '{{if($3=="locus"){{split($9,a,";");print substr(a[1],5)" "substr(a[2],13)}}}}'
        }} > {output.locus_transcripts:q} 2> {log:q}
        """


rule oriongeno_evidence_loci:
    input:
        standard_kept=EVIDENCE_STANDARD_KEPT_GFF,
        unused_models=EVIDENCE_UNUSED_GFF,
        locus_transcripts=EVIDENCE_LOCUS_TRANSCRIPTS,
    output:
        locus_gff=EVIDENCE_LOCUS_GFF,
    log:
        os.path.join(EVIDENCE_LOG_DIR, "07_loci.log"),
    params:
        runner=RUNNER,
        env_prefix=ENV_PREFIX,
        tmp_gff=f"{EVIDENCE_LOCUS_GFF}.tmp",
    shell:
        r"""
        mkdir -p "$(dirname {output.locus_gff})" "$(dirname {log})"
        export PATH="{params.env_prefix}/bin:$PATH"
        set -o pipefail
        gffread -F \
            --keep-exon-attrs \
            --keep-genes \
            --sort-alpha \
            <(sed 's/Class=.;//' {input.standard_kept:q} \
                | {params.runner} -m oriongeno.evidence_tools.cli reassign-transcripts {input.locus_transcripts:q}) \
            {input.unused_models:q} \
            | awk -F '\t' '{{if($0 ~ /^# gffread/){{print "# Evidence automated annotation"}}else{{if($3!=prev){{counter=1}}if($9 ~ /^Parent=/){{print $0";ID="substr($9,8)":"$3":"counter;counter++;}}else{{print $0}}prev=$3;}}}}' \
            > {params.tmp_gff:q} 2> {log:q}
        mv {params.tmp_gff:q} {output.locus_gff:q}
        test -s {output.locus_gff:q}
        """


rule oriongeno_evidence_pseudogene_proteins:
    input:
        genome=config["genome"],
        loci=EVIDENCE_LOCUS_GFF,
    output:
        proteins=EVIDENCE_PSEUDOGENE_CHECK_PROTEINS,
    log:
        os.path.join(EVIDENCE_LOG_DIR, "08_pseudogene_proteins.log"),
    params:
        env_prefix=ENV_PREFIX,
    shell:
        r"""
        mkdir -p "$(dirname {output.proteins})" "$(dirname {log})"
        export PATH="{params.env_prefix}/bin:$PATH"
        gffread -S -g {input.genome:q} \
            -y {output.proteins:q} \
            {input.loci:q} \
            > {log:q} 2>&1
        """


rule oriongeno_evidence_pseudogene_transcript_sets:
    input:
        loci=EVIDENCE_LOCUS_GFF,
    output:
        multi_exon_ids=EVIDENCE_MULTI_EXON_TRANSCRIPT_IDS,
        single_exon_ids=EVIDENCE_SINGLE_EXON_TRANSCRIPT_IDS,
    log:
        os.path.join(EVIDENCE_LOG_DIR, "09_pseudogene_transcript_sets.log"),
    params:
        runner=RUNNER,
    shell:
        r"""
        mkdir -p "$(dirname {output.multi_exon_ids})" "$(dirname {output.single_exon_ids})" "$(dirname {log})"
        awk -F '\t' '{{if($3=="exon"){{split($9,a,";");print substr(a[1],8);}}}}' \
            {input.loci:q} \
            | uniq -d \
            > {output.multi_exon_ids:q} 2> {log:q}
        awk -F '\t' '{{if($3=="exon"){{split($9,a,";");print substr(a[1],8);}}}}' \
            {input.loci:q} \
            | uniq -c \
            | {params.runner} -m oriongeno.evidence_tools.cli evidence-inline single-copy-transcript-ids \
            > {output.single_exon_ids:q} 2>> {log:q}
        """


rule oriongeno_evidence_pseudogene_protein_sets:
    input:
        proteins=EVIDENCE_PSEUDOGENE_CHECK_PROTEINS,
        multi_exon_ids=EVIDENCE_MULTI_EXON_TRANSCRIPT_IDS,
        single_exon_ids=EVIDENCE_SINGLE_EXON_TRANSCRIPT_IDS,
    output:
        multi_exon_proteins=EVIDENCE_MULTI_EXON_PROTEINS,
        single_exon_proteins=EVIDENCE_SINGLE_EXON_PROTEINS,
    log:
        os.path.join(EVIDENCE_LOG_DIR, "10_pseudogene_protein_sets.log"),
    params:
        runner=RUNNER,
    shell:
        r"""
        mkdir -p "$(dirname {output.multi_exon_proteins})" \
            "$(dirname {output.single_exon_proteins})" "$(dirname {log})"
        {params.runner} -m oriongeno.evidence_tools.cli fasta-tool extract \
            -f {input.multi_exon_ids:q} \
            {input.proteins:q} \
            > {output.multi_exon_proteins:q} 2> {log:q}
        {params.runner} -m oriongeno.evidence_tools.cli fasta-tool extract \
            -f {input.single_exon_ids:q} \
            {input.proteins:q} \
            > {output.single_exon_proteins:q} 2>> {log:q}
        """


rule oriongeno_evidence_pseudogene_blastp:
    input:
        multi_exon_proteins=EVIDENCE_MULTI_EXON_PROTEINS,
        single_exon_proteins=EVIDENCE_SINGLE_EXON_PROTEINS,
    output:
        blastp=EVIDENCE_PSEUDOGENE_BLASTP,
    log:
        os.path.join(EVIDENCE_LOG_DIR, "11_pseudogene_blastp.log"),
    benchmark:
        _benchmark_file("11_pseudogene_blastp"),
    threads:
        EVIDENCE_DIAMOND_THREADS,
    resources:
        mem_mb=EVIDENCE_DIAMOND_MEM_MB,
    params:
        db_prefix=EVIDENCE_PSEUDOGENE_DB_PREFIX,
        env_prefix=ENV_PREFIX,
        diamond_threads=_scaled_tool_threads(EVIDENCE_DIAMOND_THREADS),
        tmp_blastp=f"{EVIDENCE_PSEUDOGENE_BLASTP}.tmp",
    shell:
        r"""
        mkdir -p "$(dirname {output.blastp})" "$(dirname {log})"
        if [ -s {input.multi_exon_proteins:q} ] && [ -s {input.single_exon_proteins:q} ]; then
            export PATH="{params.env_prefix}/bin:$PATH"
            makeblastdb \
                -dbtype prot \
                -input_type fasta \
                -in {input.multi_exon_proteins:q} \
                -out {params.db_prefix:q} \
                > {log:q} 2>&1
            blastp \
                -db {params.db_prefix:q} \
                -query {input.single_exon_proteins:q} \
                -out {params.tmp_blastp:q} \
                -evalue 0.000001 \
                -outfmt "6 qseqid qlen length pident bitscore sseqid" \
                -num_alignments 5 \
                -seg yes \
                -soft_masking true \
                -lcase_masking \
                -max_hsps 1 \
                -num_threads {params.diamond_threads} \
                >> {log:q} 2>&1
            mv {params.tmp_blastp:q} {output.blastp:q}
        else
            echo "Skipping pseudogene BLASTP because multi-exon or single-exon protein set is empty." > {log:q}
            : > {output.blastp:q}
        fi
        """


rule oriongeno_evidence_pseudogene_candidates:
    input:
        blastp=EVIDENCE_PSEUDOGENE_BLASTP,
        code=os.fspath(REPO_ROOT / "oriongeno/evidence_tools/streams/pseudogene.py"),
    output:
        candidates=EVIDENCE_PSEUDOGENE_CANDIDATES,
    log:
        os.path.join(EVIDENCE_LOG_DIR, "12a_pseudogene_candidates.log"),
    params:
        runner=RUNNER,
        tmp_candidates=f"{EVIDENCE_PSEUDOGENE_CANDIDATES}.tmp",
        min_identity=globals().get("PSEUDOGENE_OPTIONS", {}).get("min_identity", 80.0),
        min_coverage=globals().get("PSEUDOGENE_OPTIONS", {}).get("min_query_coverage", 0.8),
    shell:
        r"""
        mkdir -p "$(dirname {output.candidates:q})" "$(dirname {log:q})"
        {params.runner} -m oriongeno.evidence_tools.cli evidence-inline pseudogene-candidates \
            --min-identity {params.min_identity} --min-query-coverage {params.min_coverage} \
            < {input.blastp:q} \
            > {params.tmp_candidates:q} 2> {log:q}
        mv {params.tmp_candidates:q} {output.candidates:q}
        test -s {output.candidates:q}
        """


rule oriongeno_evidence_pseudogene_defects:
    input:
        loci=EVIDENCE_LOCUS_GFF,
        genome=config["genome"],
        candidates=EVIDENCE_PSEUDOGENE_CANDIDATES,
        protein_alignments=EVIDENCE_RAW_PROTEIN_ALIGNMENT,
        code=[os.fspath(REPO_ROOT / "oriongeno" / name) for name in
              ("pseudogene_evidence.py", "protein_genome_audit.py", "evidence_tools/streams/pseudogene.py")],
    output:
        report=f"{EVIDENCE_PSEUDOGENE_CANDIDATES}.defects.tsv",
        alignments=f"{EVIDENCE_PSEUDOGENE_CANDIDATES}.defects.tsv.alignments.tsv",
        coding=f"{EVIDENCE_PSEUDOGENE_CANDIDATES}.defects.tsv.coding.tsv",
    log:
        os.path.join(EVIDENCE_LOG_DIR, "12b_pseudogene_defects.log"),
    benchmark:
        _benchmark_file("12b_pseudogene_defects"),
    params:
        runner=RUNNER,
    shell:
        r"""
        mkdir -p "$(dirname {output.report:q})" "$(dirname {log:q})"
        {params.runner:q} -m oriongeno.pseudogene_evidence \
            --gff {input.loci:q} --genome {input.genome:q} \
            --candidates {input.candidates:q} --output {output.report:q} \
            --protein-alignments {input.protein_alignments:q} > {log:q} 2>&1
        """


rule oriongeno_evidence_pseudogenes:
    input:
        loci=EVIDENCE_LOCUS_GFF,
        blastp=EVIDENCE_PSEUDOGENE_BLASTP,
        defects=f"{EVIDENCE_PSEUDOGENE_CANDIDATES}.defects.tsv",
        code=os.fspath(REPO_ROOT / "oriongeno/evidence_tools/streams/pseudogene.py"),
    output:
        pseudogene_gff=EVIDENCE_PSEUDOGENE_GFF,
    log:
        os.path.join(EVIDENCE_LOG_DIR, "12_pseudogenes.log"),
    params:
        runner=RUNNER,
        tmp_gff=f"{EVIDENCE_PSEUDOGENE_GFF}.tmp",
        min_identity=globals().get("PSEUDOGENE_OPTIONS", {}).get("min_identity", 80.0),
        min_coverage=globals().get("PSEUDOGENE_OPTIONS", {}).get("min_query_coverage", 0.8),
    shell:
        r"""
        mkdir -p "$(dirname {output.pseudogene_gff:q})" "$(dirname {log:q})"
        {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline label-pseudogenes \
            {input.loci:q} --defects {input.defects:q} \
            --min-identity {params.min_identity} --min-query-coverage {params.min_coverage} < {input.blastp:q} \
            > {params.tmp_gff:q} 2> {log:q}
        mv {params.tmp_gff:q} {output.pseudogene_gff:q}
        test -s {output.pseudogene_gff:q}
        """


rule oriongeno_evidence_sequence_export:
    input:
        genome=config["genome"],
        pseudogenes=EVIDENCE_INTEGRATED_PSEUDOGENE_GFF,
        pseudogene_defects=f"{EVIDENCE_PSEUDOGENE_CANDIDATES}.defects.tsv",
    output:
        proteins=EVIDENCE_STAGE_PROTEINS,
        transcripts=EVIDENCE_STAGE_TRANSCRIPTS,
    log:
        os.path.join(EVIDENCE_LOG_DIR, "13_sequence_export.log"),
    params:
        env_prefix=ENV_PREFIX,
    shell:
        r"""
        mkdir -p "$(dirname {output.proteins})" "$(dirname {output.transcripts})" "$(dirname {log})"
        export PATH="{params.env_prefix}/bin:$PATH"
        gffread -S -g {input.genome:q} \
            -y {output.proteins:q} \
            -w {output.transcripts:q} \
            {input.pseudogenes:q} \
            > {log:q} 2>&1
        """
