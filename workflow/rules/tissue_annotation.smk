"""Quantify final gene models using tissue labels and existing RNA alignments."""

from oriongeno.tissue_samples import tissue_bam_rows, write_tissue_bam_sheet

TISSUE_BAM_ROWS = tissue_bam_rows(EVIDENCE_TRANSCRIPT_SAMPLES, EVIDENCE_WORK_DIR) if RUN_EVIDENCE else []

if TISSUE_BAM_ROWS:
    ALL_OUTPUTS.append(MERGED_OUTPUT + ".tissue/tissue_annotation.manifest.json")

    rule oriongeno_tissue_annotation:
        input:
            annotation="{annotation}",
            genome=config["genome"],
            manifest=EVIDENCE_RNASEQ_MANIFEST,
            bams=[row["sample_path"] for row in TISSUE_BAM_ROWS],
            code=[str(REPO_ROOT / "oriongeno" / name)
                  for name in ("tissue_annotation.py", "tissue_samples.py", "tissue_profiles.py")],
        output:
            samples="{annotation}.tissue.samples.tsv",
            sample_expression="{annotation}.tissue/gene_sample_expression.tsv",
            tissue_expression="{annotation}.tissue/gene_tissue_expression.tsv",
            summary="{annotation}.tissue/gene_tissue_summary.tsv",
            support="{annotation}.tissue/gene_long_read_support.tsv",
            resolved="{annotation}.tissue/samples.resolved.tsv",
            manifest="{annotation}.tissue/tissue_annotation.manifest.json",
        log:
            "{annotation}.tissue.log",
        benchmark:
            "{annotation}.tissue.benchmark.tsv",
        threads:
            EVIDENCE_STRINGTIE_THREADS,
        resources:
            mem_mb=memory_request(EVIDENCE_STRINGTIE_MEM_MB, workflow.global_resources.get("mem_mb")),
        params:
            rows=json.dumps(TISSUE_BAM_ROWS, sort_keys=True),
            runner=RUNNER,
            env_prefix=ENV_PREFIX,
        run:
            import subprocess

            write_tissue_bam_sheet(output.samples, json.loads(params.rows))
            command = [params.runner, "-m", "oriongeno", "tissue-annotate",
                       "--annotation", input.annotation, "--genome", input.genome,
                       "--samples", output.samples, "--output-dir", input.annotation + ".tissue",
                       "--threads", str(threads)]
            environment = os.environ.copy()
            if params.env_prefix:
                environment["PATH"] = os.path.join(params.env_prefix, "bin") + os.pathsep + environment.get("PATH", "")
            environment["PYTHONPATH"] = str(REPO_ROOT) + os.pathsep + environment.get("PYTHONPATH", "")
            Path(log[0]).parent.mkdir(parents=True, exist_ok=True)
            with open(log[0], "w", encoding="utf-8") as handle:
                subprocess.run(command, env=environment, stdout=handle, stderr=subprocess.STDOUT, check=True)
