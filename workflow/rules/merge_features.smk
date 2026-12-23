if RUN_EVIDENCE and not GLOBAL_BRANCH and MERGE_MODE in LEARNED_MERGE_MODES:
    if EVIDENCE_EXTRA_LONG_JUNCTION_SAMPLE_IDS:
        rule oriongeno_merge_long_junction_counts:
            input:
                genome=config["genome"],
                bam=_long_sorted_bam,
            output:
                _work_file("{sample}.long.merge.junc.bed")
            wildcard_constraints:
                sample=_wildcard_choices(EVIDENCE_EXTRA_LONG_JUNCTION_SAMPLE_IDS)
            params:
                runner=RUNNER,
                env_prefix=ENV_PREFIX,
            shell:
                r"""
                export PATH="{params.env_prefix}/bin:$PATH"
                set -o pipefail
                samtools view {input.bam:q} \
                  | {params.runner:q} -m oriongeno.evidence_tools.cli compute-junction-counts {input.genome:q} \
                  > {output:q}
                """

if MERGE_MODE in LEARNED_MERGE_MODES and MERGE_CONFIG.get("_auto_merge_features"):
    from oriongeno.merge_features.prepare import input_paths as merge_feature_input_paths

    MERGE_FEATURE_SAMPLES = []
    for sample, gtf in zip(EVIDENCE_TRANSCRIPT_SAMPLES, EVIDENCE_TRANSCRIPT_SAMPLE_GTFS):
        beds = []
        if sample["sample_id"] in EVIDENCE_PRIMARY_JUNCTION_SAMPLE_IDS:
            beds.append(_shared_file(f"{sample['sample_id']}.bam.sorted.bam.junc.bed"))
        if sample["sample_id"] in EVIDENCE_EXTRA_LONG_JUNCTION_SAMPLE_IDS:
            beds.append(_shared_file(f"{sample['sample_id']}.long.merge.junc.bed"))
        MERGE_FEATURE_SAMPLES.append({"gtf": gtf, "junctions": beds})

    MERGE_FEATURE_SPEC = {
        "oriongeno": ORIONGENO_GFF,
        "evidence": EVIDENCE_GFF,
        "genome": config["genome"],
        "proteins": (
            EVIDENCE_CONFIG.get("proteins")
            or EVIDENCE_CONFIG.get("swissprot")
            or EVIDENCE_PROTEIN_SOURCE_FASTA
        ),
        "pwm": SPLICE_QC_HMM,
        "splice_qc_scores": MERGE_DECISION_SPLICE_QC_SCORES,
        "samples": MERGE_FEATURE_SAMPLES,
        "rna_transcripts": MERGE_DECISION_RNA_SPECS,
        "protein_alignments": MERGE_DECISION_PROTEIN_SPECS,
        "trusted_annotations": MERGE_TRUSTED_ANNOTATION_SPECS,
        "candidate_annotations": MERGE_CANDIDATE_ANNOTATION_SPECS,
        "utr_annotations": MERGE_UTR_ANNOTATION_SPECS,
        "policy": {key: value for key, value in MERGE_CONFIG.items() if key in resolve_merge_config({})},
        "coding_qc": MODEL_QC_CONFIG,
    }
    MERGE_FEATURE_SPEC_PATH = str(Path(MERGE_FEATURES).parent / "preparation.json")
    if MERGE_CONFIG.get("candidate_processing", "rules") == "full":
        MERGE_FEATURE_SPEC["prediction_splice_qc"] = {
            "training_introns": SPLICE_QC_TRAINING_INTRONS,
            "training_intron_count": SPLICE_QC_TRAINING_INTRON_COUNT,
            "junction_threshold": SPLICE_QC_CONFIG.get("junction_threshold", 4),
            "high_margin": SPLICE_QC_CONFIG.get("high_margin", 4),
        }

    rule oriongeno_merge_feature_config:
        output:
            MERGE_FEATURE_SPEC_PATH
        params:
            spec=MERGE_FEATURE_SPEC
        run:
            import json
            Path(output[0]).parent.mkdir(parents=True, exist_ok=True)
            Path(output[0]).write_text(json.dumps(params.spec, indent=2) + "\n")

    rule oriongeno_merge_features:
        input:
            spec=MERGE_FEATURE_SPEC_PATH,
            evidence=merge_feature_input_paths(MERGE_FEATURE_SPEC),
            code=sorted(str(p) for module in ("merge_features", "merge")
                        for p in (REPO_ROOT / "oriongeno" / module).glob("*.py")) +
                 [str(REPO_ROOT / "oriongeno" / "evidence_tools" / name)
                  for name in ("transcript_tools.py", "fasta_io.py", "sequence_utils.py")] +
                 [str(REPO_ROOT / "oriongeno" / "indexed_fasta.py")] +
                 ([str(REPO_ROOT / "oriongeno" / "evidence_tools" / "prediction_splice_qc.py"),
                   str(REPO_ROOT / "oriongeno" / "cds_conventions.py")]
                  if MERGE_CONFIG.get("candidate_processing") == "full" else []),
        output:
            features=MERGE_FEATURES,
            manifest=MERGE_FEATURES_MANIFEST,
        threads:
            EVIDENCE_CONFIG.get("tool_threads", {}).get("diamond", THREADS)
        resources:
            mem_mb=memory_request(EVIDENCE_CONFIG.get("tool_memory_mb", {}).get("diamond", 32000), workflow.global_resources.get("mem_mb")),
        log:
            str(Path(MERGE_FEATURES).parent / "preparation.log")
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
        shell:
            r"""
            export PATH="{params.env_prefix}/bin:$PATH"
            {params.runner:q} -m oriongeno.merge_features.prepare \
              --config {input.spec:q} --features {output.features:q} \
              --manifest {output.manifest:q} --threads {threads} > {log:q} 2>&1
            """
