if RUN_DIRECT_FIXED_ALIGNMENT:

    rule oriongeno_evidence_initial_protref_compare:
        input:
            transcripts=EVIDENCE_MERGED_TRANSCRIPTS_GTF,
            fixed_alignment=EVIDENCE_FIXED_ALIGNMENT_GFF,
        output:
            annotated=EVIDENCE_PROTREF_INITIAL_ANNOTATED_GTF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "06a_initial_protref_compare.log"),
        params:
            env_prefix=ENV_PREFIX,
            prefix=_work_file(f"{EVIDENCE_GENOME_PREFIX}.protref.initial"),
        shell:
            r"""
            mkdir -p "$(dirname {output.annotated})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            gffcompare -T \
                -o {params.prefix:q} \
                -r {input.fixed_alignment:q} \
                {input.transcripts:q} \
                > {log:q} 2>&1
            test -s {output.annotated:q}
            """


    rule oriongeno_evidence_reversed_single_exon_transcripts:
        input:
            transcripts=EVIDENCE_MERGED_TRANSCRIPTS_GTF,
        output:
            reversed_gtf=EVIDENCE_REVERSED_TRANSCRIPTS_GTF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "06b_reversed_single_exon_transcripts.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            tmp_tlf=f"{EVIDENCE_REVERSED_TRANSCRIPTS_GTF}.tlf.tmp",
            tmp_reversed=f"{EVIDENCE_REVERSED_TRANSCRIPTS_GTF}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.reversed_gtf})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            gffread --tlf {input.transcripts:q} \
                | {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline reverse-single-exon-tlf \
                > {params.tmp_tlf:q} 2> {log:q}
            if [ -s {params.tmp_tlf:q} ]; then
                gffread -T {params.tmp_tlf:q} > {params.tmp_reversed:q} 2>> {log:q}
            else
                : > {params.tmp_reversed:q}
                echo "No single-exon transcripts require reverse-orientation testing." >> {log:q}
            fi
            mv {params.tmp_reversed:q} {output.reversed_gtf:q}
            rm -f {params.tmp_tlf:q}
            test -e {output.reversed_gtf:q}
            """


    rule oriongeno_evidence_reversed_protref_compare:
        input:
            fixed_alignment=EVIDENCE_FIXED_ALIGNMENT_GFF,
            reversed_gtf=EVIDENCE_REVERSED_TRANSCRIPTS_GTF,
        output:
            annotated=EVIDENCE_PROTREF_REVERSED_ANNOTATED_GTF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "06c_reversed_protref_compare.log"),
        params:
            env_prefix=ENV_PREFIX,
            prefix=_work_file(f"{EVIDENCE_GENOME_PREFIX}.protref.rev"),
        shell:
            r"""
            mkdir -p "$(dirname {output.annotated})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            if [ -s {input.reversed_gtf:q} ]; then
                gffcompare -T \
                    -o {params.prefix:q} \
                    -r {input.fixed_alignment:q} \
                    {input.reversed_gtf:q} \
                    > {log:q} 2>&1
                test -s {output.annotated:q}
            else
                : > {output.annotated:q}
                echo "Skipped reverse-orientation comparison: no candidate transcripts." > {log:q}
            fi
            """


    rule oriongeno_evidence_misoriented_transcripts:
        input:
            reversed_annotated=EVIDENCE_PROTREF_REVERSED_ANNOTATED_GTF,
        output:
            misoriented_transcripts=EVIDENCE_MISORIENTED_TRANSCRIPTS,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "06d_misoriented_transcripts.log"),
        params:
            runner=RUNNER,
            tmp_misoriented=f"{EVIDENCE_MISORIENTED_TRANSCRIPTS}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.misoriented_transcripts})" "$(dirname {log})"
            {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline extract-misoriented-ids \
                < {input.reversed_annotated:q} \
                > {params.tmp_misoriented:q} 2> {log:q}
            mv {params.tmp_misoriented:q} {output.misoriented_transcripts:q}
            echo -n "Found misoriented transcripts: " >> {log:q}
            wc -l {output.misoriented_transcripts:q} >> {log:q}
            test -e {output.misoriented_transcripts:q}
            """


    rule oriongeno_evidence_oriented_transcripts:
        input:
            transcripts=EVIDENCE_MERGED_TRANSCRIPTS_GTF,
            initial_annotated=EVIDENCE_PROTREF_INITIAL_ANNOTATED_GTF,
            misoriented_transcripts=EVIDENCE_MISORIENTED_TRANSCRIPTS,
        output:
            oriented_gtf=EVIDENCE_ORIENTED_RAW_TRANSCRIPTS_GTF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "06e_oriented_transcripts.log"),
        params:
            runner=RUNNER,
            tmp_oriented=f"{EVIDENCE_ORIENTED_TRANSCRIPTS_GTF}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.oriented_gtf})" "$(dirname {log})"
            {params.runner:q} -m oriongeno.evidence_tools.cli evidence-inline apply-misoriented-orientations \
                {input.misoriented_transcripts:q} \
                {input.transcripts:q} \
                < {input.initial_annotated:q} \
                > {params.tmp_oriented:q} 2> {log:q}
            mv {params.tmp_oriented:q} {output.oriented_gtf:q}
            test -s {output.oriented_gtf:q}
            """


    rule oriongeno_evidence_single_exon_overlap_filter:
        input:
            oriented_gtf=EVIDENCE_ORIENTED_RAW_TRANSCRIPTS_GTF,
        output:
            filtered_gtf=EVIDENCE_ORIENTED_TRANSCRIPTS_GTF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "06f_single_exon_overlap_filter.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            single_exon=_work_file(f"{EVIDENCE_GENOME_PREFIX}.single_exon.gtf"),
            multi_exon=_work_file(f"{EVIDENCE_GENOME_PREFIX}.multi_exon.gtf"),
            prefix=_work_file(f"{EVIDENCE_GENOME_PREFIX}.single_vs_multi"),
            tmp_filtered=f"{EVIDENCE_ORIENTED_TRANSCRIPTS_GTF}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.filtered_gtf})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            gffread --tlf {input.oriented_gtf:q} \
                | grep 'exonCount=1;' \
                | gffread -T > {params.single_exon:q} 2> {log:q}
            gffread -U {input.oriented_gtf:q} > {params.multi_exon:q} 2>> {log:q}
            gffcompare -T \
                -r {params.multi_exon:q} \
                {params.single_exon:q} \
                -o {params.prefix:q} \
                >> {log:q} 2>&1
            gffread -T \
                {params.multi_exon:q} \
                <(gffread -T \
                    --ids <({params.runner:q} -m oriongeno.evidence_tools.cli \
                        evidence-inline compatible-single-exon-ids \
                        < {params.prefix:q}.annotated.gtf) \
                    {params.single_exon:q}) \
                > {params.tmp_filtered:q} 2>> {log:q}
            mv {params.tmp_filtered:q} {output.filtered_gtf:q}
            rm -f {params.single_exon:q} {params.multi_exon:q} \
                {params.prefix:q} {params.prefix:q}.loci {params.prefix:q}.stats \
                {params.prefix:q}.tracking {params.prefix:q}.annotated.gtf
            test -s {output.filtered_gtf:q}
            """


    rule oriongeno_evidence_transcript_orientation:
        input:
            fixed_alignment=EVIDENCE_FIXED_ALIGNMENT_GFF,
            oriented_gtf=EVIDENCE_ORIENTED_TRANSCRIPTS_GTF,
            reversed_gtf=EVIDENCE_REVERSED_TRANSCRIPTS_GTF,
            misoriented_transcripts=EVIDENCE_MISORIENTED_TRANSCRIPTS,
        output:
            protref_annotated=EVIDENCE_PROTREF_ANNOTATED_GTF,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "06g_transcript_orientation.log"),
        params:
            env_prefix=ENV_PREFIX,
            prefix=_work_file(f"{EVIDENCE_GENOME_PREFIX}.protref"),
        shell:
            r"""
            mkdir -p "$(dirname {output.protref_annotated})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            gffcompare -T \
                -o {params.prefix:q} \
                -r {input.fixed_alignment:q} \
                {input.oriented_gtf:q} \
                > {log:q} 2>&1
            test -s {output.protref_annotated:q}
            test -s {input.oriented_gtf:q}
            test -e {input.reversed_gtf:q}
            test -e {input.misoriented_transcripts:q}
            """
