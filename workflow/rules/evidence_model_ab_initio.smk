if RUN_SNAP_EVIDENCE:

    rule oriongeno_evidence_snap_training_inputs:
        input:
            genome=config["genome"],
            kept_models=EVIDENCE_PRE_SNAP_KEPT_GFF,
            splice_filtered=EVIDENCE_SPLICE_FILTERED_GTF,
        output:
            training_fasta=EVIDENCE_SNAP_TRAINING_FASTA,
            training_gff=EVIDENCE_SNAP_TRAINING_GFF,
            training_zff=EVIDENCE_SNAP_TRAINING_ZFF,
            unmatched_gtf=EVIDENCE_SPLICE_FILTERED_NOMATCH_GTF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "19a_snap_training_inputs.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            ids=_work_file(f"{EVIDENCE_GENOME_PREFIX}.represented_transcripts.txt"),
            tmp_unmatched=f"{EVIDENCE_SPLICE_FILTERED_NOMATCH_GTF}.tmp",
        shell:
            r"""
            mkdir -p {EVIDENCE_SNAP_DIR:q} "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            awk '{{print $1}}' {input.genome:q} > {output.training_fasta:q}
            {params.runner:q} -m oriongeno.evidence_tools.cli snap-tools training-gff \
                < {input.kept_models:q} > {output.training_gff:q} 2> {log:q}
            {params.runner:q} -m oriongeno.evidence_tools.cli snap-tools gff3-to-zff \
                {output.training_fasta:q} {output.training_gff:q} \
                > {output.training_zff:q} 2>> {log:q}
            {params.runner:q} -m oriongeno.evidence_tools.cli snap-tools \
                evidence-transcript-ids < {input.kept_models:q} \
                > {params.ids:q} 2>> {log:q}
            gffread --nids {params.ids:q} {input.splice_filtered:q} \
                > {params.tmp_unmatched:q} 2>> {log:q}
            mv {params.tmp_unmatched:q} {output.unmatched_gtf:q}
            test -s {output.training_fasta:q}
            test -s {output.training_zff:q}
            test -e {output.unmatched_gtf:q}
            """


    rule oriongeno_evidence_snap_train_hmm:
        input:
            training_fasta=EVIDENCE_SNAP_TRAINING_FASTA,
            training_zff=EVIDENCE_SNAP_TRAINING_ZFF,
        output:
            hmm=EVIDENCE_SNAP_HMM,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "19b_snap_train_hmm.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
        shell:
            r"""
            mkdir -p {EVIDENCE_SNAP_DIR:q} "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            cd {EVIDENCE_SNAP_DIR:q}
            rm -f alt.ann alt.dna err.ann err.dna export.ann export.dna \
                olp.ann olp.dna uni.ann uni.dna wrn.ann wrn.dna \
                donor* acceptor* exon* intron* length* transition* duration* \
                {output.hmm:q}
            fathom -categorize 400 {input.training_zff:q} {input.training_fasta:q} \
                > {log:q} 2>&1
            fathom -export 400 -plus uni.ann uni.dna >> {log:q} 2>&1
            forge export.ann export.dna >> {log:q} 2>&1
            hmm-assembler.pl -A 2:30 -D 2:15 -M 2:15 -S 0:9 \
                -C 4 -I 4 -N 4 Org . > {output.hmm:q} 2>> {log:q}
            test -s {output.hmm:q}
            """


    rule oriongeno_evidence_snap_predict:
        input:
            hmm=EVIDENCE_SNAP_HMM,
            training_fasta=EVIDENCE_SNAP_TRAINING_FASTA,
            unmatched_gtf=EVIDENCE_SPLICE_FILTERED_NOMATCH_GTF,
        output:
            masked_fasta=EVIDENCE_SNAP_MASKED_FASTA,
            combined_gtf=EVIDENCE_SNAP_COMBINED_GTF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "19c_snap_predict.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            loci=os.path.join(EVIDENCE_SNAP_DIR, f"{EVIDENCE_GENOME_PREFIX}.unmatched.loci.gff"),
            plus=os.path.join(EVIDENCE_SNAP_DIR, f"{EVIDENCE_GENOME_PREFIX}.plus.gff"),
            minus=os.path.join(EVIDENCE_SNAP_DIR, f"{EVIDENCE_GENOME_PREFIX}.minus.gff"),
            tmp_combined=f"{EVIDENCE_SNAP_COMBINED_GTF}.tmp",
        shell:
            r"""
            mkdir -p {EVIDENCE_SNAP_DIR:q} "$(dirname {output.combined_gtf})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            gffread -M {input.unmatched_gtf:q} > {params.loci:q} 2> {log:q}
            {params.runner:q} -m oriongeno.evidence_tools.cli snap-tools mask-fasta \
                {input.training_fasta:q} {params.loci:q} \
                > {output.masked_fasta:q} 2>> {log:q}
            snap -lcmask -min-score 0 -plus -gff -quiet \
                {input.hmm:q} {output.masked_fasta:q} \
                > {params.plus:q} 2>> {log:q}
            snap -lcmask -min-score 0 -minus -gff -quiet \
                {input.hmm:q} {output.masked_fasta:q} \
                > {params.minus:q} 2>> {log:q}
            gffread -T \
                <({params.runner:q} -m oriongeno.evidence_tools.cli snap-tools \
                    prediction-gtf f < {params.plus:q}) \
                <({params.runner:q} -m oriongeno.evidence_tools.cli snap-tools \
                    prediction-gtf r < {params.minus:q}) \
                2>> {log:q} \
                | {params.runner:q} -m oriongeno.evidence_tools.cli snap-tools \
                    renumber-gtf > {params.tmp_combined:q} 2>> {log:q}
            mv {params.tmp_combined:q} {output.combined_gtf:q}
            test -s {output.masked_fasta:q}
            test -e {output.combined_gtf:q}
            """


    rule oriongeno_evidence_snap_filter:
        input:
            fixed_alignment=EVIDENCE_FIXED_ALIGNMENT_GFF,
            splice_filtered=EVIDENCE_SPLICE_FILTERED_GTF,
            combined_gtf=EVIDENCE_SNAP_COMBINED_GTF,
        output:
            filtered_gff=EVIDENCE_SNAP_FILTERED_GFF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "19d_snap_filter.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            ids=_work_file(f"{EVIDENCE_GENOME_PREFIX}.snap.supported_ids.txt"),
            span_qc=_work_file(f"{EVIDENCE_GENOME_PREFIX}.snap.span_qc.gtf"),
            max_span=7_000_000,
            selected=_work_file(f"{EVIDENCE_GENOME_PREFIX}.snap.selected.gtf"),
            tmp_filtered=f"{EVIDENCE_SNAP_FILTERED_GFF}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.filtered_gff})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            {params.runner:q} -m oriongeno.evidence_tools.cli snap-tools \
                model-span-qc --max-span {params.max_span} \
                < {input.combined_gtf:q} > {params.span_qc:q} 2> {log:q}
            {{
                trmap -c '=' {input.fixed_alignment:q} {params.span_qc:q} \
                    | awk '{{if($1~/^>/) print substr($1,2)}}'
                trmap -c 'k=' {input.splice_filtered:q} {params.span_qc:q} \
                    | awk '{{if($1~/^>/) print substr($1,2)}}'
            }} | sort -u > {params.ids:q} 2>> {log:q}
            if [ -s {params.ids:q} ]; then
                gffread --ids {params.ids:q} {params.span_qc:q} \
                    > {params.selected:q} 2>> {log:q}
                {params.runner:q} -m oriongeno.evidence_tools.cli snap-tools filtered-gff \
                    < {params.selected:q} \
                    | {params.runner:q} -m oriongeno.evidence_tools.cli snap-tools \
                        validate-unique-gene-ids \
                    > {params.tmp_filtered:q} 2>> {log:q}
            else
                : > {params.tmp_filtered:q}
            fi
            mv {params.tmp_filtered:q} {output.filtered_gff:q}
            test -e {output.filtered_gff:q}
            """


    rule oriongeno_evidence_snap_annotation:
        input:
            filtered_gff=EVIDENCE_SNAP_FILTERED_GFF,
            unmatched_gtf=EVIDENCE_SPLICE_FILTERED_NOMATCH_GTF,
            base_annotated=EVIDENCE_PROTREF_ALL_ANNOTATED_CLASS_GFF,
        output:
            snapref_annotated=EVIDENCE_SNAPREF_ANNOTATED_GTF,
            combine_annotated=EVIDENCE_SNAP_COMBINE_ANNOTATED_GFF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "19e_snap_annotation.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            prefix=_work_file(f"{EVIDENCE_GENOME_PREFIX}.snapref"),
            matched_ids=_work_file(f"{EVIDENCE_GENOME_PREFIX}.snapref.matched_ids.txt"),
            tmp_combine=f"{EVIDENCE_SNAP_COMBINE_ANNOTATED_GFF}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.snapref_annotated})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            if [ -s {input.filtered_gff:q} ]; then
                gffcompare -T -o {params.prefix:q} \
                    -r {input.filtered_gff:q} {input.unmatched_gtf:q} \
                    > {log:q} 2>&1
                {params.runner:q} -m oriongeno.evidence_tools.cli snap-tools \
                    snapref-matched-ids < {output.snapref_annotated:q} \
                    > {params.matched_ids:q} 2>> {log:q}
                gffread -F --nids {params.matched_ids:q} {input.base_annotated:q} \
                    > {params.tmp_combine:q} 2>> {log:q}
                gffread -F {output.snapref_annotated:q} \
                    | {params.runner:q} -m oriongeno.evidence_tools.cli snap-tools \
                        snapref-supported-annotation \
                    >> {params.tmp_combine:q} 2>> {log:q}
            else
                : > {output.snapref_annotated:q}
                cp {input.base_annotated:q} {params.tmp_combine:q}
                echo "No SNAP models matched protein or transcript evidence." > {log:q}
            fi
            mv {params.tmp_combine:q} {output.combine_annotated:q}
            test -e {output.snapref_annotated:q}
            test -s {output.combine_annotated:q}
            """


    rule oriongeno_evidence_snap_gene_models:
        input:
            genome=config["genome"],
            pre_kept=EVIDENCE_PRE_SNAP_KEPT_GFF,
            pre_unused=EVIDENCE_PRE_SNAP_UNUSED_GFF,
            pre_candidates=_work_file(f"{EVIDENCE_GENOME_PREFIX}.pre_snap.lncrna_candidates.gff"),
            pre_decisions=_work_file(f"{EVIDENCE_GENOME_PREFIX}.pre_snap.lncrna_decisions.tsv"),
            pre_retries=_work_file(f"{EVIDENCE_GENOME_PREFIX}.pre_snap.coding_retries.jsonl"),
            all_alignment=EVIDENCE_ALL_ALIGNMENT_GFF,
            raw_alignment=EVIDENCE_RAW_PROTEIN_ALIGNMENT,
            protein_domains=lambda wildcards: [EVIDENCE_CONFIG["protein_domain_evidence"]] if EVIDENCE_CONFIG.get("protein_domain_evidence") else [],
            snap_filtered=EVIDENCE_SNAP_FILTERED_GFF,
            annotated=EVIDENCE_SNAP_COMBINE_ANNOTATED_GFF,
            fixed_cds=EVIDENCE_FIXED_CDS_TXT,
            pwm=EVIDENCE_PWM,
            all_combined=EVIDENCE_ALL_COMBINED_GTF,
            proteins=EVIDENCE_EFFECTIVE_PROTEIN_SOURCE_FASTA,
        output:
            kept_models=EVIDENCE_KEPT_GFF,
            unused_models=EVIDENCE_UNUSED_GFF,
            lncrna_candidates=_work_file(f"{EVIDENCE_GENOME_PREFIX}.lncrna_candidates.gff"),
            lncrna_decisions=_work_file(f"{EVIDENCE_GENOME_PREFIX}.lncrna_decisions.tsv"),
            coding_retries=_work_file(f"{EVIDENCE_GENOME_PREFIX}.coding_retries.jsonl"),
        log:
            os.path.join(EVIDENCE_LOG_DIR, "19f_snap_gene_models.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            mito=EVIDENCE_CONFIG.get("mito_contigs", "") or "na",
            output_prefix=_work_file(EVIDENCE_GENOME_PREFIX),
            partial=1 if _as_bool(EVIDENCE_CONFIG.get("partial", False)) else 0,
            lncrna=EVIDENCE_LNCRNA_MIN_TPM,
            generated_kept=_work_file(f"{EVIDENCE_GENOME_PREFIX}.k.gff.tmp"),
            generated_unused=_work_file(f"{EVIDENCE_GENOME_PREFIX}.u.gff.tmp"),
            unused_proteins_tmp=_work_file(f"{EVIDENCE_GENOME_PREFIX}.unused_proteins.gff.tmp"),
        shell:
            r"""
            mkdir -p "$(dirname {output.kept_models})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            if [ -s {input.snap_filtered:q} ]; then
                domain_args=()
                for domain in {input.protein_domains:q}; do
                    domain_args+=(--protein-domain-evidence "$domain")
                done
                cat {input.all_alignment:q} {input.snap_filtered:q} \
                    | {params.runner:q} -m oriongeno.evidence_tools.cli \
                        combine-gene-protein-gff \
                        --prefix {params.output_prefix:q} \
                        --annotated {input.annotated:q} \
                        --raw-protein-alignments {input.raw_alignment:q} \
                        "${{domain_args[@]}}" \
                        --genome {input.genome:q} \
                        --transdecoder {input.fixed_cds:q} \
                        --pwms {input.pwm:q} \
                        --names <({params.runner:q} -m oriongeno.evidence_tools.cli \
                            evidence-inline names-from-gtf < {input.all_combined:q}) \
                        --mito {params.mito:q} \
                        --final_pass \
                        --proteins <(cat {input.proteins:q} \
                            <(gffread -y /dev/stdout -g {input.genome:q} \
                                {input.snap_filtered:q})) \
                        --output_partial {params.partial:q} \
                        --lncrnamintpm {params.lncrna:q} \
                        > {log:q} 2>&1
                mv {params.generated_kept:q} {output.kept_models:q}
                mv {params.generated_unused:q} {output.unused_models:q}
                rm -f {params.unused_proteins_tmp:q}
            else
                cp {input.pre_kept:q} {output.kept_models:q}
                cp {input.pre_unused:q} {output.unused_models:q}
                cp {input.pre_candidates:q} {output.lncrna_candidates:q}
                cp {input.pre_decisions:q} {output.lncrna_decisions:q}
                cp {input.pre_retries:q} {output.coding_retries:q}
                echo "No supported SNAP model was available for the final combine." > {log:q}
            fi
            test -s {output.kept_models:q}
            test -e {output.unused_models:q}
            """

elif RUN_DIRECT_FIXED_ALIGNMENT:

    rule oriongeno_evidence_skip_snap:
        input:
            kept_models=EVIDENCE_PRE_SNAP_KEPT_GFF,
            unused_models=EVIDENCE_PRE_SNAP_UNUSED_GFF,
            lncrna_candidates=_work_file(f"{EVIDENCE_GENOME_PREFIX}.pre_snap.lncrna_candidates.gff"),
            lncrna_decisions=_work_file(f"{EVIDENCE_GENOME_PREFIX}.pre_snap.lncrna_decisions.tsv"),
            coding_retries=_work_file(f"{EVIDENCE_GENOME_PREFIX}.pre_snap.coding_retries.jsonl"),
        output:
            kept_models=EVIDENCE_KEPT_GFF,
            unused_models=EVIDENCE_UNUSED_GFF,
            lncrna_candidates=_work_file(f"{EVIDENCE_GENOME_PREFIX}.lncrna_candidates.gff"),
            lncrna_decisions=_work_file(f"{EVIDENCE_GENOME_PREFIX}.lncrna_decisions.tsv"),
            coding_retries=_work_file(f"{EVIDENCE_GENOME_PREFIX}.coding_retries.jsonl"),
        log:
            os.path.join(EVIDENCE_LOG_DIR, "19_skip_snap.log"),
        shell:
            r"""
            mkdir -p "$(dirname {output.kept_models})" "$(dirname {log})"
            cp {input.kept_models:q} {output.kept_models:q}
            cp {input.unused_models:q} {output.unused_models:q}
            cp {input.lncrna_candidates:q} {output.lncrna_candidates:q}
            cp {input.lncrna_decisions:q} {output.lncrna_decisions:q}
            cp {input.coding_retries:q} {output.coding_retries:q}
            echo "SNAP disabled; using pre-SNAP models." > {log:q}
            test -s {output.kept_models:q}
            test -e {output.unused_models:q}
            """
