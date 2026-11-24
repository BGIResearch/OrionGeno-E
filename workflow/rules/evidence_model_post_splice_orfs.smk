if RUN_DIRECT_FIXED_ALIGNMENT:

    rule oriongeno_evidence_splice_filtered_gene_model_combine:
        input:
            genome=config["genome"],
            fixed_alignment=EVIDENCE_FIXED_ALIGNMENT_GFF,
            pwm=EVIDENCE_PWM,
            protref_splice_filtered_annotated=EVIDENCE_PROTREF_SPLICE_FILTERED_ANNOTATED_GTF,
        output:
            splice_combined_kept=EVIDENCE_SPLICE_COMBINED_KEPT_GFF,
            splice_combined_unused=EVIDENCE_SPLICE_COMBINED_UNUSED_GFF,
            splice_combined_unused_proteins=EVIDENCE_SPLICE_COMBINED_UNUSED_PROTEINS_GFF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "09a_splice_filtered_gene_model_combine.log"),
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
            mkdir -p "$(dirname {output.splice_combined_kept})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            cat {input.fixed_alignment:q} \
                | {params.runner:q} -m oriongeno.evidence_tools.cli combine-gene-protein-gff \
                    --prefix {params.output_prefix:q} \
                    --annotated <(gffread -F {input.protref_splice_filtered_annotated:q}) \
                    --genome {input.genome:q} \
                    --mito {params.mito:q} \
                    --transdecoder <(echo "") \
                    --pwms {input.pwm:q} \
                > {log:q} 2>&1
            mv {params.kept_tmp:q} {output.splice_combined_kept:q}
            mv {params.unused_tmp:q} {output.splice_combined_unused:q}
            mv {params.unused_proteins_tmp:q} {output.splice_combined_unused_proteins:q}
            test -s {output.splice_combined_kept:q}
            test -e {output.splice_combined_unused:q}
            test -e {output.splice_combined_unused_proteins:q}
            """


    rule oriongeno_evidence_splice_filtered_readthroughs:
        input:
            splice_combined_kept=EVIDENCE_SPLICE_COMBINED_KEPT_GFF,
        output:
            readthroughs=EVIDENCE_READTHROUGHS,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "09b_splice_filtered_readthroughs.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            tmp_readthroughs=f"{EVIDENCE_READTHROUGHS}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.readthroughs})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            {{
                {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline k-gff-readthrough-input \
                    < {input.splice_combined_kept:q} \
                    | gffread --cluster-only \
                    | {params.runner:q} -m oriongeno.evidence_tools.cli detect-readthroughs
            }} > {params.tmp_readthroughs:q} 2>> {log:q}
            mv {params.tmp_readthroughs:q} {output.readthroughs:q}
            echo -n "Found readthrough transcripts: " >> {log:q}
            wc -l {output.readthroughs:q} >> {log:q}
            test -e {output.readthroughs:q}
            """


    rule oriongeno_evidence_abundance_filtered_splice_filtered_transcripts:
        input:
            splice_filtered_gtf=EVIDENCE_SPLICE_FILTERED_GTF,
            transcripts_to_keep=EVIDENCE_TRANSCRIPTS_TO_KEEP,
            readthroughs=EVIDENCE_READTHROUGHS,
        output:
            abundance_filtered_splice_filtered_gtf=EVIDENCE_ABUNDANCE_FILTERED_SPLICE_FILTERED_GTF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "09c_abundance_filtered_splice_filtered_transcripts.log"),
        params:
            env_prefix=ENV_PREFIX,
            tmp_abundance_filtered=f"{EVIDENCE_ABUNDANCE_FILTERED_SPLICE_FILTERED_GTF}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.abundance_filtered_splice_filtered_gtf})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            gffread --ids {input.transcripts_to_keep:q} {input.splice_filtered_gtf:q} \
                | gffread -T --nids {input.readthroughs:q} \
                > {params.tmp_abundance_filtered:q} 2>> {log:q}
            mv {params.tmp_abundance_filtered:q} {output.abundance_filtered_splice_filtered_gtf:q}
            test -e {output.abundance_filtered_splice_filtered_gtf:q}
            """


    rule oriongeno_evidence_unused_protein_splice_scores:
        input:
            genome=config["genome"],
            pwm=EVIDENCE_PWM,
            negative_pwm=EVIDENCE_NEGATIVE_PWM,
            splice_combined_unused_proteins=EVIDENCE_SPLICE_COMBINED_UNUSED_PROTEINS_GFF,
        output:
            protein_splice_scores=EVIDENCE_PROTEIN_SPLICE_SCORES,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "10a_unused_protein_splice_scores.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            tmp_protein_splice_scores=f"{EVIDENCE_PROTEIN_SPLICE_SCORES}.tmp",
            exon_bases=EVIDENCE_SPLICE_EXON_BASES,
        shell:
            r"""
            mkdir -p "$(dirname {output.protein_splice_scores})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            if [ -s {input.splice_combined_unused_proteins:q} ]; then
                echo "Scoring unused protein-only loci by splice support." > {log:q}
                EXTRA_FLAGS=()
                if [ -s {input.negative_pwm:q} ]; then
                    EXTRA_FLAGS+=(--negative-hmm {input.negative_pwm:q})
                fi
                {params.runner:q} -m oriongeno.evidence_tools.cli score-transcripts-with-hmms \
                    <({params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline feature-type gene transcript \
                        < {input.splice_combined_unused_proteins:q}) \
                    {input.genome:q} \
                    {input.pwm:q} \
                    --exon-bases {params.exon_bases} "${{EXTRA_FLAGS[@]}}" \
                    > {params.tmp_protein_splice_scores:q} 2>> {log:q}
                mv {params.tmp_protein_splice_scores:q} {output.protein_splice_scores:q}
            else
                echo "No unused protein-only loci to score." > {log:q}
                : > {output.protein_splice_scores:q}
            fi
            test -e {output.protein_splice_scores:q}
            """


    rule oriongeno_evidence_unused_proteins_splice_filter:
        input:
            num_introns=EVIDENCE_NUM_INTRONS,
            splice_combined_unused_proteins=EVIDENCE_SPLICE_COMBINED_UNUSED_PROTEINS_GFF,
            protein_splice_scores=EVIDENCE_PROTEIN_SPLICE_SCORES,
            wam_threshold=EVIDENCE_WAM_THRESHOLD,
        output:
            unused_proteins_splice_filtered=EVIDENCE_UNUSED_PROTEINS_SPLICE_FILTERED_GFF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "10b_unused_proteins_splice_filter.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            tmp_unused_splice_filtered=f"{EVIDENCE_UNUSED_PROTEINS_SPLICE_FILTERED_GFF}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.unused_proteins_splice_filtered})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            if [ -s {input.splice_combined_unused_proteins:q} ]; then
                echo "Filtering unused protein-only loci by splice scores." > {log:q}
                {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline filter-unused-by-splice-scores \
                    {input.num_introns:q} \
                    {input.protein_splice_scores:q} \
                    "$(tr -d '\r\n' < {input.wam_threshold:q})" \
                    < {input.splice_combined_unused_proteins:q} \
                    > {params.tmp_unused_splice_filtered:q} 2>> {log:q}
                mv {params.tmp_unused_splice_filtered:q} {output.unused_proteins_splice_filtered:q}
            else
                echo "No unused protein-only loci to splice-filter." > {log:q}
                : > {output.unused_proteins_splice_filtered:q}
            fi
            test -e {output.unused_proteins_splice_filtered:q}
            """


    rule oriongeno_evidence_unused_protein_readthroughs:
        input:
            genome=config["genome"],
            unused_proteins_splice_filtered=EVIDENCE_UNUSED_PROTEINS_SPLICE_FILTERED_GFF,
        output:
            readthrough_proteins=EVIDENCE_READTHROUGH_PROTEINS,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "10c_unused_protein_readthroughs.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            tmp_readthrough_proteins=f"{EVIDENCE_READTHROUGH_PROTEINS}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.readthrough_proteins})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            if [ -s {input.unused_proteins_splice_filtered:q} ]; then
                echo "Detecting readthroughs in unused protein-only loci." > {log:q}
                gffread --cluster-only {input.unused_proteins_splice_filtered:q} \
                    -g {input.genome:q} \
                    -V \
                    | {params.runner:q} -m oriongeno.evidence_tools.cli detect-readthroughs \
                    > {params.tmp_readthrough_proteins:q} 2>> {log:q}
                mv {params.tmp_readthrough_proteins:q} {output.readthrough_proteins:q}
            else
                echo "No splice-filtered unused protein-only loci to check for readthroughs." > {log:q}
                : > {output.readthrough_proteins:q}
            fi
            test -e {output.readthrough_proteins:q}
            """


    rule oriongeno_evidence_best_unused_proteins:
        input:
            genome=config["genome"],
            splice_combined_kept=EVIDENCE_SPLICE_COMBINED_KEPT_GFF,
            unused_proteins_splice_filtered=EVIDENCE_UNUSED_PROTEINS_SPLICE_FILTERED_GFF,
            readthrough_proteins=EVIDENCE_READTHROUGH_PROTEINS,
        output:
            best_unused_proteins=EVIDENCE_BEST_UNUSED_PROTEINS_GFF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "10d_best_unused_proteins.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            mito=EVIDENCE_CONFIG.get("mito_contigs", "") or "na",
            tmp_best_unused_proteins=f"{EVIDENCE_BEST_UNUSED_PROTEINS_GFF}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.best_unused_proteins})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            if [ -s {input.unused_proteins_splice_filtered:q} ]; then
                echo "Selecting best unused protein-only candidate transcripts." > {log:q}
                gffread --nids {input.readthrough_proteins:q} \
                    --cluster-only \
                    --tlf \
                    -g {input.genome:q} \
                    -V \
                    {input.unused_proteins_splice_filtered:q} \
                    | {params.runner:q} -m oriongeno.evidence_tools.cli filter-unused-proteins \
                        {input.genome:q} \
                        {input.unused_proteins_splice_filtered:q} \
                        <(gffread -V -x /dev/stdout \
                            -g {input.genome:q} \
                            {input.unused_proteins_splice_filtered:q} \
                            | {params.runner:q} -m oriongeno.evidence_tools.cli fasta-tool one \
                            | awk '{{if($1 ~ /^>/){{name=substr($1,2)}}else{{if(length($1)%3 == 0) names[$1]=names[$1]" "name}}}}END{{for(a in names){{n=split(names[a],b," ");print b[1]" "n}}}}') \
                        {input.splice_combined_kept:q} \
                        {params.mito:q} \
                    > {params.tmp_best_unused_proteins:q} 2>> {log:q}
                mv {params.tmp_best_unused_proteins:q} {output.best_unused_proteins:q}
                echo -n "Candidate CDS-only transcripts: " >> {log:q}
                awk -F '\t' '{{if($3=="transcript") print;}}' {output.best_unused_proteins:q} \
                    | wc -l >> {log:q}
            else
                echo "No splice-filtered unused protein-only loci to select." > {log:q}
                : > {output.best_unused_proteins:q}
            fi
            test -e {output.best_unused_proteins:q}
            """


    rule oriongeno_evidence_unused_transcript_fasta:
        input:
            genome=config["genome"],
            unused_transcripts=EVIDENCE_SPLICE_COMBINED_UNUSED_GFF,
        output:
            lncrna_fasta=EVIDENCE_UNUSED_TRANSCRIPT_FASTA,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "11a_unused_transcript_fasta.log"),
        params:
            env_prefix=ENV_PREFIX,
            tmp_lncrna=f"{EVIDENCE_UNUSED_TRANSCRIPT_FASTA}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.lncrna_fasta})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            rm -f {params.tmp_lncrna:q}
            if [ -s {input.unused_transcripts:q} ]; then
                echo "Exporting unmatched transcript FASTA for ORF prediction." > {log:q}
                gffread -g {input.genome:q} \
                    -w {params.tmp_lncrna:q} \
                    {input.unused_transcripts:q} \
                    >> {log:q} 2>&1
                mv {params.tmp_lncrna:q} {output.lncrna_fasta:q}
            else
                echo "No unmatched transcripts to export for ORF prediction." > {log:q}
                : > {output.lncrna_fasta:q}
            fi
            test -e {output.lncrna_fasta:q}
            """


    rule oriongeno_evidence_unused_transcript_long_orfs:
        input:
            lncrna_fasta=EVIDENCE_UNUSED_TRANSCRIPT_FASTA,
        output:
            longest_orfs=EVIDENCE_UNUSED_TRANSCRIPT_LONGEST_ORFS,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "11b_unused_transcript_long_orfs.log"),
        params:
            runner=RUNNER,
            min_protein_length=EVIDENCE_MIN_PROTEIN_LENGTH,
        shell:
            r"""
            mkdir -p "$(dirname {log})"
            rm -rf {input.lncrna_fasta:q}.transdecoder*
            mkdir -p "$(dirname {output.longest_orfs})"
            if [ -s {input.lncrna_fasta:q} ]; then
                {params.runner:q} -m oriongeno.evidence_tools.cli orf-long \
                    -t {input.lncrna_fasta:q} \
                    -m {params.min_protein_length} \
                    > {log:q} 2>&1
            else
                echo "No unmatched transcript FASTA records to scan for ORFs." > {log:q}
                : > {output.longest_orfs:q}
            fi
            test -e {output.longest_orfs:q}
            """


    rule oriongeno_evidence_unused_transcript_orf_blastp:
        input:
            proteins=EVIDENCE_ORF_REFERENCE_PROTEINS,
            longest_orfs=EVIDENCE_UNUSED_TRANSCRIPT_LONGEST_ORFS,
        output:
            protein_blastp=EVIDENCE_UNUSED_TRANSCRIPT_PROTEIN_BLASTP,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "11c_unused_transcript_orf_blastp.log"),
        benchmark:
            _benchmark_file("11c_unused_transcript_orf_blastp"),
        threads:
            EVIDENCE_DIAMOND_THREADS,
        resources:
            mem_mb=memory_request(EVIDENCE_DIAMOND_MEM_MB, workflow.global_resources.get("mem_mb")),
        params:
            env_prefix=ENV_PREFIX,
            diamond_threads=_scaled_tool_threads(EVIDENCE_DIAMOND_THREADS),
            db_prefix=_work_file("unused_transcript_proteins"),
            tmp_blastp=f"{EVIDENCE_UNUSED_TRANSCRIPT_PROTEIN_BLASTP}.tmp",
            makeblastdb_log=os.path.join(EVIDENCE_LOG_DIR, "11c_unused_transcript_makeblastdb.log"),
            blastp_log=os.path.join(EVIDENCE_LOG_DIR, "11c_unused_transcript_blastp.log"),
        shell:
            r"""
            mkdir -p "$(dirname {output.protein_blastp})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            rm -f {params.tmp_blastp:q} {params.makeblastdb_log:q} {params.blastp_log:q}
            if [ -s {input.longest_orfs:q} ]; then
                echo "Running BLAST+ for unmatched transcript ORFs." > {log:q}
                test -s {input.proteins:q}
                grep -q '^>' {input.proteins:q}
                makeblastdb \
                    -in {input.proteins:q} \
                    -input_type fasta \
                    -dbtype prot \
                    -out {params.db_prefix:q} \
                    > {params.makeblastdb_log:q} 2>&1
                cat {params.makeblastdb_log:q} >> {log:q}
                blastp \
                    -query {input.longest_orfs:q} \
                    -db {params.db_prefix:q} \
                    -max_target_seqs 1 \
                    -outfmt 6 \
                    -evalue 0.000001 \
                    -num_threads {params.diamond_threads} \
                    > {params.tmp_blastp:q} 2> {params.blastp_log:q}
                cat {params.blastp_log:q} >> {log:q}
                mv {params.tmp_blastp:q} {output.protein_blastp:q}
            else
                echo "No long ORFs found in unmatched transcripts." > {log:q}
                : > {output.protein_blastp:q}
            fi
            test -e {output.protein_blastp:q}
            """


    rule oriongeno_evidence_unused_transcript_orf_prediction:
        input:
            lncrna_fasta=EVIDENCE_UNUSED_TRANSCRIPT_FASTA,
            longest_orfs=EVIDENCE_UNUSED_TRANSCRIPT_LONGEST_ORFS,
            protein_blastp=EVIDENCE_UNUSED_TRANSCRIPT_PROTEIN_BLASTP,
        output:
            transdecoder_gff3=EVIDENCE_UNUSED_TRANSCRIPT_ORF_GFF3,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "11d_unused_transcript_orf_prediction.log"),
        params:
            runner=RUNNER,
        shell:
            r"""
            mkdir -p "$(dirname {output.transdecoder_gff3})" "$(dirname {log})"
            if [ -s {input.longest_orfs:q} ]; then
                {params.runner:q} -m oriongeno.evidence_tools.cli orf-predict \
                    -t {input.lncrna_fasta:q} \
                    --single_best_only \
                    --retain_blastp_hits {input.protein_blastp:q} \
                    > {log:q} 2>&1
                test -e {output.transdecoder_gff3:q} || : > {output.transdecoder_gff3:q}
            else
                echo "No long ORFs found in unmatched transcripts." > {log:q}
                : > {output.transdecoder_gff3:q}
            fi
            test -e {output.transdecoder_gff3:q}
            """


    rule oriongeno_evidence_unused_transcript_cds_projection:
        input:
            unused_transcripts=EVIDENCE_SPLICE_COMBINED_UNUSED_GFF,
            transdecoder_gff3=EVIDENCE_UNUSED_TRANSCRIPT_ORF_GFF3,
        output:
            unused_transcript_cds=EVIDENCE_UNUSED_TRANSCRIPT_CDS_GFF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "11e_unused_transcript_cds_projection.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            tmp_unused_transcript_cds=f"{EVIDENCE_UNUSED_TRANSCRIPT_CDS_GFF}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.unused_transcript_cds})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            rm -f {params.tmp_unused_transcript_cds:q}
            if [ -s {input.transdecoder_gff3:q} ]; then
                {params.runner:q} -m oriongeno.evidence_tools.cli add-cds-to-gff \
                    <(awk -F '\t' 'BEGIN{{flag=0}}{{if($3=="gene"){{if($9!~/ORF type:internal/){{flag=1}}else{{flag=0}}}}if(flag){{print}}}}' {input.transdecoder_gff3:q}) \
                    {input.unused_transcripts:q} \
                    | gffread -C \
                    | sed 's/_lncRNA//g' \
                    | {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline feature-type mRNA gene \
                    > {params.tmp_unused_transcript_cds:q} 2> {log:q}
            else
                echo "No retained unmatched-transcript ORFs to project." > {log:q}
                : > {params.tmp_unused_transcript_cds:q}
            fi
            mv {params.tmp_unused_transcript_cds:q} {output.unused_transcript_cds:q}
            test -e {output.unused_transcript_cds:q}
            """
