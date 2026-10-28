"""Optional candidate-only search and ORF-independent raw discovery."""
import json

if PSEUDOGENE_OPTIONS["search_enabled"]:
    rule oriongeno_evidence_pseudogene_genome_search:
        input:
            genome=config["genome"],
            proteins=EVIDENCE_PSEUDOGENE_CHECK_PROTEINS,
            models=EVIDENCE_LOCUS_GFF,
            code=os.fspath(REPO_ROOT / "oriongeno/pseudogene_search.py"),
        output:
            raw=EVIDENCE_PSEUDOGENE_SEARCH_RAW,
            manifest=EVIDENCE_PSEUDOGENE_SEARCH_RAW + ".manifest.json",
            parents=EVIDENCE_PSEUDOGENE_SEARCH_RAW + ".parents.faa",
        threads:
            EVIDENCE_MINIPROT_THREADS,
        resources:
            mem_mb=EVIDENCE_MINIPROT_MEM_MB,
        log:
            os.path.join(EVIDENCE_LOG_DIR, "12c_pseudogene_search.log"),
        params:
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
            ratio=PSEUDOGENE_OPTIONS["search_secondary_ratio"],
            outs=PSEUDOGENE_OPTIONS["search_output_ratio"],
            maximum=PSEUDOGENE_OPTIONS["search_max_secondary"],
            max_intron=PSEUDOGENE_OPTIONS["search_max_intron"],
        shell:
            r"""
            mkdir -p "$(dirname {output.raw:q})" "$(dirname {log:q})"
            export PATH="{params.env_prefix}/bin:$PATH"
            {params.runner:q} -m oriongeno.pseudogene_search \
                --genome {input.genome:q} --proteins {input.proteins:q} --models {input.models:q} \
                --output {output.raw:q} --threads {threads} \
                --secondary-ratio {params.ratio} --output-ratio {params.outs} \
                --max-secondary {params.maximum} --max-intron {params.max_intron} > {log:q} 2>&1
            """


rule oriongeno_evidence_pseudogene_catalog:
    input:
        genome=config["genome"],
        models=EVIDENCE_LOCUS_GFF,
        annotation=EVIDENCE_PSEUDOGENE_GFF,
        candidates=EVIDENCE_PSEUDOGENE_CANDIDATES,
        audit=EVIDENCE_PSEUDOGENE_CANDIDATES + ".defects.tsv",
        raw=[EVIDENCE_RAW_PROTEIN_ALIGNMENT] if PSEUDOGENE_OPTIONS["raw_enabled"] else [],
        search=[EVIDENCE_PSEUDOGENE_SEARCH_RAW] if PSEUDOGENE_OPTIONS["search_enabled"] else [],
        code=[os.fspath(REPO_ROOT / "oriongeno" / name) for name in
              ("pseudogene_discovery.py", "pseudogene_config.py", "protein_genome_audit.py")],
    output:
        gff=EVIDENCE_INTEGRATED_PSEUDOGENE_GFF,
        catalog=PSEUDOGENE_CATALOG_PREFIX + ".candidates.tsv",
        selected=PSEUDOGENE_CATALOG_PREFIX + ".selected.tsv",
        raw=PSEUDOGENE_CATALOG_PREFIX + ".raw.tsv",
        events=PSEUDOGENE_CATALOG_PREFIX + ".events.tsv",
        models=PSEUDOGENE_CATALOG_PREFIX + ".models.gff3",
        manifest=PSEUDOGENE_CATALOG_PREFIX + ".manifest.json",
    resources:
        mem_mb=EVIDENCE_MINIPROT_MEM_MB,
    log:
        os.path.join(EVIDENCE_LOG_DIR, "12d_pseudogene_catalog.log"),
    params:
        runner=RUNNER,
        prefix=PSEUDOGENE_CATALOG_PREFIX,
        options=json.dumps(PSEUDOGENE_OPTIONS),
    shell:
        r"""
        mkdir -p "$(dirname {output.gff:q})" "$(dirname {log:q})"
        raw_args=()
        for raw in {input.raw:q}; do raw_args+=(--raw "$raw"); done
        for raw in {input.search:q}; do raw_args+=(--search-raw "$raw"); done
        {params.runner:q} -m oriongeno.pseudogene_discovery \
            --genome {input.genome:q} --models {input.models:q} --annotation {input.annotation:q} \
            --legacy-candidates {input.candidates:q} --legacy-audit {input.audit:q} \
            --output-prefix {params.prefix:q} --config-json {params.options:q} \
            "${{raw_args[@]}}" > {log:q} 2>&1
        """
