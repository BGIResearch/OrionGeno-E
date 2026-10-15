if EVIDENCE_PRIMARY_JUNCTION_SAMPLE_IDS:

    rule oriongeno_evidence_splice_junction_counts:
        input:
            genome=config["genome"],
            bam=_primary_sorted_bam,
        output:
            junctions=_work_file("{sample}.bam.sorted.bam.junc.bed"),
        wildcard_constraints:
            sample=_wildcard_choices(EVIDENCE_PRIMARY_JUNCTION_SAMPLE_IDS),
        log:
            os.path.join(EVIDENCE_LOG_DIR, "01e_{sample}_splice_junction_counts.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            tmp_junctions=_work_file("{sample}.bam.sorted.bam.junc.bed.tmp"),
        shell:
            r"""
            mkdir -p "$(dirname {output.junctions})" "$(dirname {log})"
            export PATH="{params.env_prefix}/bin:$PATH"
            set -o pipefail
            samtools view {input.bam:q} \
                | {params.runner:q} -m oriongeno.evidence_tools.cli compute-junction-counts \
                    {input.genome:q} \
                > {params.tmp_junctions:q} 2> {log:q}
            mv {params.tmp_junctions:q} {output.junctions:q}
            test -e {output.junctions:q}
            """


    rule oriongeno_evidence_splice_junction_aggregate:
        input:
            junctions=EVIDENCE_JUNCTION_COUNT_SAMPLE_BEDS,
        output:
            junctions=EVIDENCE_JUNCTION_BED,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "02a_splice_junction_aggregate.log"),
        params:
            runner=RUNNER,
            tmp_junctions=f"{EVIDENCE_JUNCTION_BED}.tmp",
        shell:
            r"""
            mkdir -p "$(dirname {output.junctions})" "$(dirname {log})"
            set -o pipefail
            cat {input.junctions:q} \
                | {params.runner:q} -m oriongeno.evidence_tools.cli splice-training \
                    aggregate-junctions \
                > {params.tmp_junctions:q} 2> {log:q}
            mv {params.tmp_junctions:q} {output.junctions:q}
            test -s {output.junctions:q}
            """
