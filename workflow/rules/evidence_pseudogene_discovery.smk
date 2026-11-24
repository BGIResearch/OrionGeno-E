"""Optional candidate-only search and ORF-independent raw discovery."""
import json
from oriongeno.pseudogene_dna import dna_index_path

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
            mem_mb=memory_request(EVIDENCE_MINIPROT_MEM_MB, workflow.global_resources.get("mem_mb")),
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


PSEUDOGENE_DNA_BAM = EVIDENCE_CONFIG.get("pseudogene_dna_bam")
PSEUDOGENE_CODING_GFFS = list(dict.fromkeys(filter(None, (
    EVIDENCE_EXTERNAL_CDS_GFF if RUN_CDS_EVIDENCE else None,
    EVIDENCE_CONFIG.get("pseudogene_coding_gff"),
))))


rule oriongeno_evidence_pseudogene_catalog:
    input:
        genome=config["genome"],
        models=EVIDENCE_LOCUS_GFF,
        candidates=EVIDENCE_PSEUDOGENE_CANDIDATES,
        audit=EVIDENCE_PSEUDOGENE_CANDIDATES + ".defects.tsv",
        raw=[EVIDENCE_RAW_PROTEIN_ALIGNMENT] if PSEUDOGENE_OPTIONS["raw_enabled"] else [],
        search=[EVIDENCE_PSEUDOGENE_SEARCH_RAW] if PSEUDOGENE_OPTIONS["search_enabled"] else [],
        dna=[PSEUDOGENE_DNA_BAM] if PSEUDOGENE_DNA_BAM else [],
        dna_index=[os.fspath(dna_index_path(PSEUDOGENE_DNA_BAM))] if PSEUDOGENE_DNA_BAM else [],
        coding=PSEUDOGENE_CODING_GFFS,
        mito=[EVIDENCE_CONFIG["mito_contigs"]] if EVIDENCE_CONFIG.get("mito_contigs") else [],
        code=[os.fspath(REPO_ROOT / "oriongeno" / name) for name in
              ("pseudogene_discovery.py", "pseudogene_config.py", "pseudogene_dna.py",
               "protein_genome_audit.py", "evidence_tools/streams/pseudogene.py",
               "evidence_tools/bam_preflight.py", "fasta_io.py")],
    output:
        gff=EVIDENCE_INTEGRATED_PSEUDOGENE_GFF,
        catalog=PSEUDOGENE_CATALOG_PREFIX + ".candidates.tsv",
        selected=PSEUDOGENE_CATALOG_PREFIX + ".selected.tsv",
        raw=PSEUDOGENE_CATALOG_PREFIX + ".raw.tsv",
        events=PSEUDOGENE_CATALOG_PREFIX + ".events.tsv",
        models=PSEUDOGENE_CATALOG_PREFIX + ".models.gff3",
        manifest=PSEUDOGENE_CATALOG_PREFIX + ".manifest.json",
    resources:
        mem_mb=memory_request(EVIDENCE_MINIPROT_MEM_MB, workflow.global_resources.get("mem_mb")),
    log:
        os.path.join(EVIDENCE_LOG_DIR, "12d_pseudogene_catalog.log"),
    params:
        runner=RUNNER,
        env_prefix=ENV_PREFIX,
        prefix=PSEUDOGENE_CATALOG_PREFIX,
        options=json.dumps(PSEUDOGENE_OPTIONS),
    shell:
        r"""
        mkdir -p "$(dirname {output.gff:q})" "$(dirname {log:q})"
        export PATH="{params.env_prefix}/bin:$PATH"
        evidence_args=()
        for raw in {input.raw:q}; do evidence_args+=(--raw "$raw"); done
        for raw in {input.search:q}; do evidence_args+=(--search-raw "$raw"); done
        for bam in {input.dna:q}; do evidence_args+=(--dna-bam "$bam"); done
        for gff in {input.coding:q}; do evidence_args+=(--coding-gff "$gff"); done
        for list in {input.mito:q}; do evidence_args+=(--mito-contigs "$list"); done
        {params.runner:q} -m oriongeno.pseudogene_discovery \
            --genome {input.genome:q} --models {input.models:q} \
            --legacy-candidates {input.candidates:q} --legacy-audit {input.audit:q} \
            --output-prefix {params.prefix:q} --config-json {params.options:q} \
            "${{evidence_args[@]}}" > {log:q} 2>&1
        """
