if RUN_DIRECT_FIXED_ALIGNMENT:

    rule oriongeno_evidence_initial_gene_model_combine:
        input:
            genome=config["genome"],
            fixed_alignment=EVIDENCE_FIXED_ALIGNMENT_GFF,
            protref_annotated=EVIDENCE_PROTREF_ANNOTATED_GTF,
        output:
            initial_kept=EVIDENCE_INITIAL_KEPT_GFF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "07a_initial_gene_model_combine.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            mito=EVIDENCE_CONFIG.get("mito_contigs", "") or "na",
            output_prefix=_work_file(EVIDENCE_GENOME_PREFIX),
            kept_tmp=f"{EVIDENCE_KEPT_GFF}.tmp",
            unused_tmp=f"{EVIDENCE_UNUSED_GFF}.tmp",
            unused_proteins_tmp=_work_file(f"{EVIDENCE_GENOME_PREFIX}.unused_proteins.gff.tmp"),
        shell:
            r"""
            mkdir -p "$(dirname {output.initial_kept})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            cat {input.fixed_alignment:q} \
                | {params.runner:q} -m oriongeno.evidence_tools.cli combine-gene-protein-gff \
                    --prefix {params.output_prefix:q} \
                    --annotated <(cat {input.fixed_alignment:q} \
                        | {params.runner:q} -m oriongeno.evidence_tools.cli filter-by-class-code {input.protref_annotated:q} \
                        | gffread -F) \
                    --genome {input.genome:q} \
                    --mito {params.mito:q} \
                    --pwms <(echo "") \
                    --transdecoder <(echo "") \
                > {log:q} 2>&1
            mv {params.kept_tmp:q} {output.initial_kept:q}
            rm -f {params.unused_tmp:q} {params.unused_proteins_tmp:q}
            test -s {output.initial_kept:q}
            """


    rule oriongeno_evidence_initial_utr_cds_export:
        input:
            initial_kept=EVIDENCE_INITIAL_KEPT_GFF,
        output:
            utrs=EVIDENCE_UTRS_GFF,
            cds=EVIDENCE_CDS_GFF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "07b_initial_utr_cds_export.log"),
        params:
            runner=RUNNER,
            tmp_utrs=f"{EVIDENCE_UTRS_GFF}.tmp",
            tmp_cds=f"{EVIDENCE_CDS_GFF}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.utrs})" "$(dirname {output.cds})" "$(dirname {log})"
            {params.runner:q} -m oriongeno.evidence_tools.cli extract-utr-transcripts 0 \
                < {input.initial_kept:q} \
                > {params.tmp_utrs:q} 2> {log:q}
            mv {params.tmp_utrs:q} {output.utrs:q}
            {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline k-gff-to-cds-gff \
                < {input.initial_kept:q} \
                > {params.tmp_cds:q} 2>> {log:q}
            mv {params.tmp_cds:q} {output.cds:q}
            test -e {output.utrs:q}
            test -e {output.cds:q}
            """


    rule oriongeno_evidence_initial_splice_pwm:
        input:
            genome=config["genome"],
            initial_kept=EVIDENCE_INITIAL_KEPT_GFF,
            oriented_gtf=EVIDENCE_ORIENTED_TRANSCRIPTS_GTF,
            junctions=EVIDENCE_JUNCTION_BED if RUN_NEGATIVE_WAM else [],
        output:
            num_introns=EVIDENCE_NUM_INTRONS,
            positive_sites=EVIDENCE_POSITIVE_WAM_SITES,
            negative_sites=EVIDENCE_NEGATIVE_WAM_SITES,
            pwm=EVIDENCE_PWM,
            negative_pwm=EVIDENCE_NEGATIVE_PWM,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "07c_initial_splice_pwm.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            tmp_num_introns=f"{EVIDENCE_NUM_INTRONS}.tmp",
            tmp_positive_sites=f"{EVIDENCE_POSITIVE_WAM_SITES}.tmp",
            tmp_negative_sites=f"{EVIDENCE_NEGATIVE_WAM_SITES}.tmp",
            tmp_pwm=f"{EVIDENCE_PWM}.tmp",
            tmp_negative_pwm=f"{EVIDENCE_NEGATIVE_PWM}.tmp",
            pwm_err=f"{EVIDENCE_PWM}.err",
            negative_pwm_err=f"{EVIDENCE_NEGATIVE_PWM}.err",
            exon_bases=EVIDENCE_SPLICE_EXON_BASES,
            negative_wam=RUN_NEGATIVE_WAM,
        shell:
            r"""
            mkdir -p "$(dirname {output.num_introns})" "$(dirname {output.pwm})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            echo "Computing positive and negative Markov WAM splice models" > {log:q}
            set -o pipefail
            gffread -F --tlf {input.initial_kept:q} \
                | {params.runner:q} -m oriongeno.evidence_tools.cli splice-training \
                    positive-wam-sites \
                > {params.tmp_positive_sites:q} 2> {params.pwm_err:q}
            {params.runner:q} -m oriongeno.evidence_tools.cli splice-training \
                count-training-sites --all-sites < {params.tmp_positive_sites:q} > {params.tmp_num_introns:q}
            {params.runner:q} -m oriongeno.evidence_tools.cli compute-junction-scores-bed \
                {input.genome:q} {params.exon_bases} \
                < {params.tmp_positive_sites:q} \
                > {params.tmp_pwm:q} 2>> {params.pwm_err:q}
            if [ "{params.negative_wam}" = "True" ]; then
                gffread --tlf {input.oriented_gtf:q} \
                    | {params.runner:q} -m oriongeno.evidence_tools.cli splice-training \
                        negative-wam-sites {input.junctions:q} \
                    > {params.tmp_negative_sites:q} 2> {params.negative_pwm_err:q}
                {params.runner:q} -m oriongeno.evidence_tools.cli compute-junction-scores-bed \
                    {input.genome:q} {params.exon_bases} \
                    < {params.tmp_negative_sites:q} \
                    > {params.tmp_negative_pwm:q} 2>> {params.negative_pwm_err:q}
            else
                : > {params.tmp_negative_sites:q}
                : > {params.tmp_negative_pwm:q}
                : > {params.negative_pwm_err:q}
            fi
            cat {params.pwm_err:q} >> {log:q}
            cat {params.negative_pwm_err:q} >> {log:q}
            mv {params.tmp_num_introns:q} {output.num_introns:q}
            mv {params.tmp_positive_sites:q} {output.positive_sites:q}
            mv {params.tmp_negative_sites:q} {output.negative_sites:q}
            mv {params.tmp_pwm:q} {output.pwm:q}
            mv {params.tmp_negative_pwm:q} {output.negative_pwm:q}
            test -s {output.num_introns:q}
            test -s {output.pwm:q}
            """

    rule oriongeno_evidence_transcript_splice_scores:
        input:
            genome=config["genome"],
            oriented_gtf=EVIDENCE_ORIENTED_TRANSCRIPTS_GTF,
            fixed_alignment=EVIDENCE_FIXED_ALIGNMENT_GFF,
            pwm=EVIDENCE_PWM,
            negative_pwm=EVIDENCE_NEGATIVE_PWM,
        output:
            transcript_splice_scores=EVIDENCE_TRANSCRIPT_SPLICE_SCORES,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "07d_transcript_splice_scores.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            tmp_transcript_splice_scores=f"{EVIDENCE_TRANSCRIPT_SPLICE_SCORES}.tmp",
            exon_bases=EVIDENCE_SPLICE_EXON_BASES,
        shell:
            r"""
            mkdir -p "$(dirname {output.transcript_splice_scores})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            EXTRA_FLAGS=()
            if [ -s {input.negative_pwm:q} ]; then
                EXTRA_FLAGS+=(--negative-hmm {input.negative_pwm:q})
            fi
            {params.runner:q} -m oriongeno.evidence_tools.cli score-transcripts-with-hmms \
                <(gffread -F {input.oriented_gtf:q}) \
                {input.genome:q} \
                {input.pwm:q} \
                --exon-bases {params.exon_bases} "${{EXTRA_FLAGS[@]}}" \
                > {params.tmp_transcript_splice_scores:q} 2> {log:q}
            mv {params.tmp_transcript_splice_scores:q} {output.transcript_splice_scores:q}
            test -s {output.transcript_splice_scores:q}
            """


    rule oriongeno_evidence_reliable_transcripts_proteins:
        input:
            protref_annotated=EVIDENCE_PROTREF_ANNOTATED_GTF,
        output:
            reliable_transcripts_proteins=EVIDENCE_RELIABLE_TRANSCRIPTS_PROTEINS,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "07e_reliable_transcripts_proteins.log"),
        params:
            runner=RUNNER,
            tmp_reliable=f"{EVIDENCE_RELIABLE_TRANSCRIPTS_PROTEINS}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.reliable_transcripts_proteins})" "$(dirname {log})"
            {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline reliable-transcripts-proteins \
                < {input.protref_annotated:q} \
                > {params.tmp_reliable:q} 2> {log:q}
            mv {params.tmp_reliable:q} {output.reliable_transcripts_proteins:q}
            test -e {output.reliable_transcripts_proteins:q}
            """


    rule oriongeno_evidence_readthrough_fixed_compare:
        input:
            fixed_alignment=EVIDENCE_FIXED_ALIGNMENT_GFF,
            utrs=EVIDENCE_UTRS_GFF,
        output:
            annotated=EVIDENCE_READTHROUGH_FIXED_ANNOTATED_GTF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "08a_readthrough_fixed_compare.log"),
        params:
            env_prefix=ENV_PREFIX,
            readthrough1_prefix=_work_file(f"{EVIDENCE_GENOME_PREFIX}.readthrough1"),
        shell:
            r"""
            mkdir -p "$(dirname {output.annotated})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            gffcompare -T \
                -r {input.fixed_alignment:q} \
                {input.utrs:q} \
                -o {params.readthrough1_prefix:q} \
                > {log:q} 2>&1
            test -s {output.annotated:q}
            """


    rule oriongeno_evidence_readthrough_cds_compare:
        input:
            cds=EVIDENCE_CDS_GFF,
            utrs=EVIDENCE_UTRS_GFF,
        output:
            annotated=EVIDENCE_READTHROUGH_CDS_ANNOTATED_GTF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "08b_readthrough_cds_compare.log"),
        params:
            env_prefix=ENV_PREFIX,
            readthrough2_prefix=_work_file(f"{EVIDENCE_GENOME_PREFIX}.readthrough2"),
        shell:
            r"""
            mkdir -p "$(dirname {output.annotated})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            gffcompare -T \
                -r {input.cds:q} \
                {input.utrs:q} \
                -o {params.readthrough2_prefix:q} \
                > {log:q} 2>&1
            test -s {output.annotated:q}
            """


    rule oriongeno_evidence_readthrough_filter_input:
        input:
            fixed_alignment=EVIDENCE_FIXED_ALIGNMENT_GFF,
            cds=EVIDENCE_CDS_GFF,
            oriented_gtf=EVIDENCE_ORIENTED_TRANSCRIPTS_GTF,
            fixed_annotated=EVIDENCE_READTHROUGH_FIXED_ANNOTATED_GTF,
            cds_annotated=EVIDENCE_READTHROUGH_CDS_ANNOTATED_GTF,
        output:
            filter_input=EVIDENCE_READTHROUGH_FILTER_INPUT_TLF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "08c_readthrough_filter_input.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            tmp_filter_input=f"{EVIDENCE_READTHROUGH_FILTER_INPUT_TLF}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.filter_input})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            {{
                cat \
                    <({params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline readthrough-equal-transcripts \
                        < {input.fixed_annotated:q}) \
                    <(cat \
                        <({params.runner:q} -m oriongeno.evidence_tools.cli detect-readthrough-exons \
                            {input.fixed_alignment:q} \
                            < {input.fixed_annotated:q}) \
                        <({params.runner:q} -m oriongeno.evidence_tools.cli detect-readthrough-exons \
                            {input.cds:q} \
                            < {input.cds_annotated:q}) \
                        | sort -S 5% \
                        | uniq \
                        | {params.runner:q} -m oriongeno.evidence_tools.cli remove-readthrough-exons {input.oriented_gtf:q}) \
                    | gffread --tlf > {params.tmp_filter_input:q}
            }} 2> {log:q}
            mv {params.tmp_filter_input:q} {output.filter_input:q}
            test -s {output.filter_input:q}
            """


    rule oriongeno_evidence_splice_filtered_gtf:
        input:
            filter_input=EVIDENCE_READTHROUGH_FILTER_INPUT_TLF,
            num_introns=EVIDENCE_NUM_INTRONS,
            transcript_splice_scores=EVIDENCE_TRANSCRIPT_SPLICE_SCORES,
            reliable_transcripts_proteins=EVIDENCE_RELIABLE_TRANSCRIPTS_PROTEINS,
        output:
            splice_filtered_gtf=EVIDENCE_SPLICE_FILTERED_GTF,
            wam_threshold=EVIDENCE_WAM_THRESHOLD,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "08d_splice_filtered_gtf.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            junction_threshold=EVIDENCE_JUNCTION_THRESHOLD,
            tmp_splice_filtered=f"{EVIDENCE_SPLICE_FILTERED_GTF}.tmp",
            tmp_wam_threshold=f"{EVIDENCE_WAM_THRESHOLD}.tmp",
            fallback_threshold=EVIDENCE_WAM_FALLBACK_THRESHOLD,
        shell:
            r"""
            mkdir -p "$(dirname {output.splice_filtered_gtf})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            cat {input.filter_input:q} \
                | {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline filter-tlf-by-dynamic-splice-scores \
                    {input.num_introns:q} \
                    {input.transcript_splice_scores:q} \
                    {input.reliable_transcripts_proteins:q} \
                    {params.tmp_wam_threshold:q} \
                    --fallback-threshold {params.fallback_threshold} \
                | gffread -T > {params.tmp_splice_filtered:q} 2> {log:q}
            mv {params.tmp_wam_threshold:q} {output.wam_threshold:q}
            mv {params.tmp_splice_filtered:q} {output.splice_filtered_gtf:q}
            if [ "$(wc -l < {output.splice_filtered_gtf:q})" -eq 0 ]; then
                echo "Transcript file is empty, likely insufficient RNA-seq data." >> {log:q}
                exit 1
            fi
            """


    rule oriongeno_evidence_splice_filtered_protref_compare:
        input:
            fixed_alignment=EVIDENCE_FIXED_ALIGNMENT_GFF,
            splice_filtered_gtf=EVIDENCE_SPLICE_FILTERED_GTF,
        output:
            annotated=EVIDENCE_PROTREF_SPLICE_FILTERED_RAW_ANNOTATED_GTF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "08e_splice_filtered_protref_compare.log"),
        params:
            env_prefix=ENV_PREFIX,
            protref_splice_filtered_prefix=_work_file(f"{EVIDENCE_GENOME_PREFIX}.protref.spliceFiltered.raw"),
        shell:
            r"""
            mkdir -p "$(dirname {output.annotated})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            gffcompare -T \
                -o {params.protref_splice_filtered_prefix:q} \
                -r {input.fixed_alignment:q} \
                {input.splice_filtered_gtf:q} \
                > {log:q} 2>&1
            test -s {output.annotated:q}
            """


    rule oriongeno_evidence_transcripts_to_keep:
        input:
            fixed_alignment=EVIDENCE_FIXED_ALIGNMENT_GFF,
            initial_kept=EVIDENCE_INITIAL_KEPT_GFF,
            raw_annotated=EVIDENCE_PROTREF_SPLICE_FILTERED_RAW_ANNOTATED_GTF,
        output:
            transcripts_to_keep=EVIDENCE_TRANSCRIPTS_TO_KEEP,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "08f_transcripts_to_keep.log"),
        params:
            runner=RUNNER,
            tmp_transcripts_to_keep=f"{EVIDENCE_TRANSCRIPTS_TO_KEEP}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.transcripts_to_keep})" "$(dirname {log})"
            set -o pipefail
            cat {input.fixed_alignment:q} \
                | {params.runner:q} -m oriongeno.evidence_tools.cli filter-by-class-code \
                    {input.raw_annotated:q} \
                | {params.runner:q} -m oriongeno.evidence_tools.cli filter-by-local-abundance \
                    {input.initial_kept:q} \
                > {params.tmp_transcripts_to_keep:q} 2>> {log:q}
            mv {params.tmp_transcripts_to_keep:q} {output.transcripts_to_keep:q}
            test -s {output.transcripts_to_keep:q}
            """


    rule oriongeno_evidence_splice_filtered_annotation:
        input:
            transcripts_to_keep=EVIDENCE_TRANSCRIPTS_TO_KEEP,
            raw_annotated=EVIDENCE_PROTREF_SPLICE_FILTERED_RAW_ANNOTATED_GTF,
        output:
            protref_splice_filtered_annotated=EVIDENCE_PROTREF_SPLICE_FILTERED_ANNOTATED_GTF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "08g_splice_filtered_annotation.log"),
        params:
            runner=RUNNER,
            tmp_protref_splice_filtered=f"{EVIDENCE_PROTREF_SPLICE_FILTERED_ANNOTATED_GTF}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.protref_splice_filtered_annotated})" "$(dirname {log})"
            {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline filter-annotated-by-ids \
                {input.transcripts_to_keep:q} \
                < {input.raw_annotated:q} \
                > {params.tmp_protref_splice_filtered:q} 2> {log:q}
            mv {params.tmp_protref_splice_filtered:q} {output.protref_splice_filtered_annotated:q}
            test -s {output.protref_splice_filtered_annotated:q}
            """
