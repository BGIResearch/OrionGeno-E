if RUN_DIRECT_FIXED_ALIGNMENT:

    rule oriongeno_evidence_junction_proteins:
        input:
            fixed_alignment=EVIDENCE_FIXED_ALIGNMENT_GFF,
            annotated=EVIDENCE_PROTREF_SPLICE_FILTERED_ANNOTATED_GTF,
            best_unused_proteins=EVIDENCE_BEST_UNUSED_PROTEINS_GFF,
        output:
            junction_proteins=EVIDENCE_JUNCTION_PROTEINS_GTF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "11f_junction_proteins.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            tmp_junction_proteins=f"{EVIDENCE_JUNCTION_PROTEINS_GTF}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.junction_proteins})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            gffread -T \
                --ids <({params.runner:q} -m oriongeno.evidence_tools.cli \
                    evidence-inline junction-protein-ids < {input.annotated:q}) \
                {input.fixed_alignment:q} \
                | gffread -T \
                    --nids <({params.runner:q} -m oriongeno.evidence_tools.cli \
                        evidence-inline gff3-gene-ids < {input.best_unused_proteins:q}) \
                | {params.runner:q} -m oriongeno.evidence_tools.cli \
                    evidence-inline set-feature-source OrionGenoP \
                > {params.tmp_junction_proteins:q} 2> {log:q}
            mv {params.tmp_junction_proteins:q} {output.junction_proteins:q}
            test -e {output.junction_proteins:q}
            """

    rule oriongeno_evidence_final_transcript_set:
        input:
            abundance_filtered=EVIDENCE_ABUNDANCE_FILTERED_SPLICE_FILTERED_GTF,
            best_unused_proteins=EVIDENCE_BEST_UNUSED_PROTEINS_GFF,
            junction_proteins=EVIDENCE_JUNCTION_PROTEINS_GTF,
        output:
            all_combined=EVIDENCE_ALL_COMBINED_GTF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "12_final_transcript_set.log"),
        params:
            env_prefix=ENV_PREFIX,
            tmp_all_combined=f"{EVIDENCE_ALL_COMBINED_GTF}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.all_combined})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            if [ -s {input.best_unused_proteins:q} ]; then
                gffread -T \
                    {input.best_unused_proteins:q} \
                    {input.junction_proteins:q} \
                    {input.abundance_filtered:q} \
                    > {params.tmp_all_combined:q} 2> {log:q}
            else
                gffread -T {input.abundance_filtered:q} {input.junction_proteins:q} \
                    > {params.tmp_all_combined:q} 2> {log:q}
                echo "No best unused protein loci to add to final transcript set." > {log:q}
            fi
            mv {params.tmp_all_combined:q} {output.all_combined:q}
            test -e {output.all_combined:q}
            """


    rule oriongeno_evidence_final_alignment_set:
        input:
            fixed_alignment=EVIDENCE_FIXED_ALIGNMENT_GFF,
            unused_transcript_cds=EVIDENCE_UNUSED_TRANSCRIPT_CDS_GFF,
        output:
            all_alignment=EVIDENCE_ALL_ALIGNMENT_GFF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "13_final_alignment_set.log"),
        params:
            env_prefix=ENV_PREFIX,
            tmp_all_alignment=f"{EVIDENCE_ALL_ALIGNMENT_GFF}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.all_alignment})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            if [ -s {input.unused_transcript_cds:q} ]; then
                gffread -F \
                    {input.fixed_alignment:q} \
                    {input.unused_transcript_cds:q} \
                    > {params.tmp_all_alignment:q} 2> {log:q}
            else
                gffread -F {input.fixed_alignment:q} \
                    > {params.tmp_all_alignment:q} 2> {log:q}
            fi
            mv {params.tmp_all_alignment:q} {output.all_alignment:q}
            test -s {output.all_alignment:q}
            """


    rule oriongeno_evidence_final_protref_annotation:
        input:
            all_alignment=EVIDENCE_ALL_ALIGNMENT_GFF,
            all_combined=EVIDENCE_ALL_COMBINED_GTF,
        output:
            annotated=EVIDENCE_PROTREF_ALL_ANNOTATED_GTF,
            annotated_class=EVIDENCE_PROTREF_ALL_ANNOTATED_CLASS_GFF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "14_final_protref_annotation.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            prefix=_work_file(f"{EVIDENCE_GENOME_PREFIX}.protref.all"),
            tmp_annotated_class=f"{EVIDENCE_PROTREF_ALL_ANNOTATED_CLASS_GFF}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.annotated})" "$(dirname {output.annotated_class})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            gffcompare -T \
                -o {params.prefix:q} \
                -r {input.all_alignment:q} \
                {input.all_combined:q} \
                > {log:q} 2>&1
            cat {input.all_alignment:q} \
                | {params.runner:q} -m oriongeno.evidence_tools.cli filter-by-class-code {output.annotated:q} \
                | gffread -F \
                > {params.tmp_annotated_class:q} 2>> {log:q}
            mv {params.tmp_annotated_class:q} {output.annotated_class:q}
            test -s {output.annotated:q}
            test -s {output.annotated_class:q}
            """


    rule oriongeno_evidence_cds_check:
        input:
            genome=config["genome"],
            all_alignment=EVIDENCE_ALL_ALIGNMENT_GFF,
            annotated_class=EVIDENCE_PROTREF_ALL_ANNOTATED_CLASS_GFF,
        output:
            good_cds=EVIDENCE_GOOD_CDS_FASTA,
            broken_cds=EVIDENCE_BROKEN_CDS_FASTA,
            broken_ref_ids=EVIDENCE_BROKEN_REF_IDS,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "15_check_cds.log"),
        params:
            runner=RUNNER,
            prefix=_work_file(EVIDENCE_GENOME_PREFIX),
            mito=EVIDENCE_CONFIG.get("mito_contigs", "") or "na",
            tmp_good_cds=f"{EVIDENCE_GOOD_CDS_FASTA}.tmp",
            tmp_broken_cds=f"{EVIDENCE_BROKEN_CDS_FASTA}.tmp",
            tmp_broken_ref_ids=f"{EVIDENCE_BROKEN_REF_IDS}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.good_cds})" "$(dirname {log})"
            set -o pipefail
            cat {input.all_alignment:q} \
                | {params.runner:q} -m oriongeno.evidence_tools.cli check-cds \
                    {params.prefix:q} \
                    {input.annotated_class:q} \
                    {input.genome:q} \
                    {params.mito:q} \
                > {log:q} 2>&1
            mv {params.tmp_good_cds:q} {output.good_cds:q}
            mv {params.tmp_broken_cds:q} {output.broken_cds:q}
            mv {params.tmp_broken_ref_ids:q} {output.broken_ref_ids:q}
            test -e {output.good_cds:q}
            test -e {output.broken_cds:q}
            test -e {output.broken_ref_ids:q}
            """


    rule oriongeno_evidence_broken_ref_proteins:
        input:
            genome=config["genome"],
            proteins=EVIDENCE_EFFECTIVE_PROTEIN_SOURCE_FASTA,
            unused_transcript_cds=EVIDENCE_UNUSED_TRANSCRIPT_CDS_GFF,
            broken_ref_ids=EVIDENCE_BROKEN_REF_IDS,
        output:
            broken_ref_proteins=EVIDENCE_BROKEN_REF_FASTA,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "16_broken_ref_proteins.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            tmp_broken_ref_proteins=f"{EVIDENCE_BROKEN_REF_FASTA}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.broken_ref_proteins})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            if [ -s {input.unused_transcript_cds:q} ]; then
                cat \
                    <(zcat -f {input.proteins:q}) \
                    <(gffread -y /dev/stdout -g {input.genome:q} {input.unused_transcript_cds:q}) \
                    | {params.runner:q} -m oriongeno.evidence_tools.cli fasta-tool extract \
                        -f {input.broken_ref_ids:q} \
                    > {params.tmp_broken_ref_proteins:q} 2> {log:q}
            else
                {params.runner:q} -m oriongeno.evidence_tools.cli fasta-tool extract \
                    -f {input.broken_ref_ids:q} \
                    {input.proteins:q} \
                    > {params.tmp_broken_ref_proteins:q} 2> {log:q}
            fi
            mv {params.tmp_broken_ref_proteins:q} {output.broken_ref_proteins:q}
            test -e {output.broken_ref_proteins:q}
            """


    rule oriongeno_evidence_broken_cds_repair:
        input:
            broken_cds=EVIDENCE_BROKEN_CDS_FASTA,
            broken_ref_proteins=EVIDENCE_BROKEN_REF_FASTA,
        output:
            broken_cds_blastp=EVIDENCE_BROKEN_CDS_BLASTP,
            broken_cds_bed=EVIDENCE_BROKEN_CDS_BED,
            fixed_cds=EVIDENCE_FIXED_CDS_TXT,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "17_broken_cds_repair.log"),
        benchmark:
            _benchmark_file("17_broken_cds_repair"),
        threads:
            EVIDENCE_DIAMOND_THREADS,
        resources:
            mem_mb=memory_request(EVIDENCE_DIAMOND_MEM_MB, workflow.global_resources.get("mem_mb")),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            diamond_threads=_scaled_tool_threads(EVIDENCE_DIAMOND_THREADS),
            db_prefix=_work_file("broken_ref"),
            tmp_blastp=f"{EVIDENCE_BROKEN_CDS_BLASTP}.tmp",
            tmp_fixed_cds=f"{EVIDENCE_FIXED_CDS_TXT}.tmp",
            long_orfs_log=os.path.join(EVIDENCE_LOG_DIR, "17_broken_cds_long_orfs.log"),
            makeblastdb_log=os.path.join(EVIDENCE_LOG_DIR, "17_broken_ref_makeblastdb.log"),
            blastp_log=os.path.join(EVIDENCE_LOG_DIR, "17_broken_cds_blastp.log"),
            predict_log=os.path.join(EVIDENCE_LOG_DIR, "17_broken_cds_predict.log"),
            min_protein_length=EVIDENCE_MIN_PROTEIN_LENGTH,
        shell:
            r"""
            mkdir -p "$(dirname {output.fixed_cds})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            LONGEST_ORFS={input.broken_cds:q}.transdecoder_dir/longest_orfs.pep
            rm -rf {input.broken_cds:q}.transdecoder*
            rm -f {params.tmp_blastp:q} {params.tmp_fixed_cds:q}
            rm -f {params.long_orfs_log:q} {params.makeblastdb_log:q} \
                {params.blastp_log:q} {params.predict_log:q}
            if [ -s {input.broken_cds:q} ] && [ -s {input.broken_ref_proteins:q} ]; then
                echo "Repairing broken CDS records" > {log:q}
                {params.runner:q} -m oriongeno.evidence_tools.cli orf-long \
                    -t {input.broken_cds:q} \
                    -m {params.min_protein_length} \
                    > {params.long_orfs_log:q} 2>&1
                cat {params.long_orfs_log:q} >> {log:q}
                if [ -s "$LONGEST_ORFS" ]; then
                    makeblastdb \
                        -in {input.broken_ref_proteins:q} \
                        -input_type fasta \
                        -dbtype prot \
                        -out {params.db_prefix:q} \
                        > {params.makeblastdb_log:q} 2>&1
                    cat {params.makeblastdb_log:q} >> {log:q}
                    blastp \
                        -query "$LONGEST_ORFS" \
                        -db {params.db_prefix:q} \
                        -max_target_seqs 1 \
                        -outfmt 6 \
                        -evalue 0.000001 \
                        -num_threads {params.diamond_threads} \
                        > {params.tmp_blastp:q} 2> {params.blastp_log:q}
                    cat {params.blastp_log:q} >> {log:q}
                    mv {params.tmp_blastp:q} {output.broken_cds_blastp:q}
                    {params.runner:q} -m oriongeno.evidence_tools.cli orf-predict \
                        -t {input.broken_cds:q} \
                        --single_best_only \
                        --retain_blastp_hits {output.broken_cds_blastp:q} \
                        > {params.predict_log:q} 2>&1
                    cat {params.predict_log:q} >> {log:q}
                else
                    echo "No long ORFs found in broken CDS records." >> {log:q}
                    : > {output.broken_cds_blastp:q}
                    : > {output.broken_cds_bed:q}
                fi
                test -e {output.broken_cds_bed:q} || : > {output.broken_cds_bed:q}
                if [ -s {output.broken_cds_bed:q} ]; then
                    {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline fixed-cds-from-bed \
                        {output.broken_cds_blastp:q} \
                        < {output.broken_cds_bed:q} \
                        > {params.tmp_fixed_cds:q} 2>> {log:q}
                else
                    : > {params.tmp_fixed_cds:q}
                fi
                mv {params.tmp_fixed_cds:q} {output.fixed_cds:q}
            else
                echo "No broken CDS records to repair." > {log:q}
                : > {output.broken_cds_blastp:q}
                : > {output.broken_cds_bed:q}
                : > {output.fixed_cds:q}
            fi
            test -e {output.broken_cds_blastp:q}
            test -e {output.broken_cds_bed:q}
            test -e {output.fixed_cds:q}
            """


    rule oriongeno_evidence_gene_models:
        input:
            genome=config["genome"],
            all_alignment=EVIDENCE_ALL_ALIGNMENT_GFF,
            raw_alignment=EVIDENCE_RAW_PROTEIN_ALIGNMENT,
            protein_domains=lambda wildcards: [EVIDENCE_CONFIG["protein_domain_evidence"]] if EVIDENCE_CONFIG.get("protein_domain_evidence") else [],
            annotated_class=EVIDENCE_PROTREF_ALL_ANNOTATED_CLASS_GFF,
            fixed_cds=EVIDENCE_FIXED_CDS_TXT,
            pwm=EVIDENCE_PWM,
            all_combined=EVIDENCE_ALL_COMBINED_GTF,
            proteins=EVIDENCE_EFFECTIVE_PROTEIN_SOURCE_FASTA,
        output:
            kept_models=EVIDENCE_PRE_SNAP_KEPT_GFF,
            unused_models=EVIDENCE_PRE_SNAP_UNUSED_GFF,
            lncrna_candidates=_work_file(f"{EVIDENCE_GENOME_PREFIX}.pre_snap.lncrna_candidates.gff"),
            lncrna_decisions=_work_file(f"{EVIDENCE_GENOME_PREFIX}.pre_snap.lncrna_decisions.tsv"),
            coding_retries=_work_file(f"{EVIDENCE_GENOME_PREFIX}.pre_snap.coding_retries.jsonl"),
        log:
            os.path.join(EVIDENCE_LOG_DIR, "18_gene_models.log"),
        params:
            runner=RUNNER,
            mito=EVIDENCE_CONFIG.get("mito_contigs", "") or "na",
            output_prefix=_work_file(EVIDENCE_GENOME_PREFIX),
            partial=1 if _as_bool(EVIDENCE_CONFIG.get("partial", False)) else 0,
            lncrna=EVIDENCE_LNCRNA_MIN_TPM,
            generated_kept=_work_file(f"{EVIDENCE_GENOME_PREFIX}.k.gff.tmp"),
            generated_unused=_work_file(f"{EVIDENCE_GENOME_PREFIX}.u.gff.tmp"),
            generated_candidates=_work_file(f"{EVIDENCE_GENOME_PREFIX}.lncrna_candidates.gff"),
            generated_decisions=_work_file(f"{EVIDENCE_GENOME_PREFIX}.lncrna_decisions.tsv"),
            generated_retries=_work_file(f"{EVIDENCE_GENOME_PREFIX}.coding_retries.jsonl"),
            unused_proteins_tmp=_work_file(f"{EVIDENCE_GENOME_PREFIX}.unused_proteins.gff.tmp"),
        shell:
            r"""
            mkdir -p "$(dirname {output.kept_models})" "$(dirname {log})"
            set -o pipefail
            domain_args=()
            for domain in {input.protein_domains:q}; do
                domain_args+=(--protein-domain-evidence "$domain")
            done
            cat {input.all_alignment:q} \
                | {params.runner:q} -m oriongeno.evidence_tools.cli combine-gene-protein-gff \
                    --prefix {params.output_prefix:q} \
                    --annotated {input.annotated_class:q} \
                    --raw-protein-alignments {input.raw_alignment:q} \
                    "${{domain_args[@]}}" \
                    --genome {input.genome:q} \
                    --transdecoder {input.fixed_cds:q} \
                    --pwms {input.pwm:q} \
                    --names <({params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline names-from-gtf \
                        < {input.all_combined:q}) \
                    --mito {params.mito:q} \
                    --final_pass \
                    --proteins {input.proteins:q} \
                    --output_partial {params.partial:q} \
                    --lncrnamintpm {params.lncrna:q} \
                > {log:q} 2>&1
            mv {params.generated_kept:q} {output.kept_models:q}
            mv {params.generated_unused:q} {output.unused_models:q}
            mv {params.generated_candidates:q} {output.lncrna_candidates:q}
            mv {params.generated_decisions:q} {output.lncrna_decisions:q}
            mv {params.generated_retries:q} {output.coding_retries:q}
            rm -f {params.unused_proteins_tmp:q}
            test -s {output.kept_models:q}
            test -e {output.unused_models:q}
            """
