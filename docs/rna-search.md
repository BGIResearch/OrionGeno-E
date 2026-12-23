# Find public RNA-seq for an assembly

Already have RNA reads? [Write the RNA list](input-formats.md#rna-manifest-modes)
and skip this page. Otherwise, preview public libraries, review which
tissues are represented and confirm the download. The result is a labelled
`rnaseq.list` for [the two-GFF workflow](tissue-annotation.md).

Run the commands after installing the [Python package](installation.md#two-file-merge).
The preview only retrieves metadata. Reads are downloaded in step 3.

## 1. Preview a species

Use a current scientific name or an exact NCBI TaxID and a new directory.
Keep spaces and commas out of the path because the
downstream RNA list and aligner use them as separators.

```bash
oriongeno rna-search --species "Pleurodeles waltl" --out-dir outputs/newt_rna
```

You can replace `--species "Pleurodeles waltl"` with `--taxid 8319`.
Supply only one of these options. Both RNA and protein searches look up
scientific names in [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/datasets/taxonomy/).
Only a unique, exact species match proceeds automatically. The lookup
ignores case and extra spaces. For ambiguous names or aliases, review the
species candidates and repeat the command with the appropriate `--taxid`.
The numeric option skips name lookup. Successful lookups follow the same
24-hour cache and refresh settings as other metadata.

This queries [ENA read-run metadata](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/advanced-search.html).
Species with hundreds of thousands of runs can require substantial metadata
traffic. The command writes a preview and stops before downloading any reads.

| File | What to review |
| --- | --- |
| `libraries.tsv` | One candidate per row, with selection, tissue, Run, BioSample, study, sample titles and FASTQ sizes |
| `tissues.tsv` | Selected and unselected counts by label, groups with 1–5 selected libraries, and estimated compressed GB |
| `summary.json` | Selected library and tissue totals, combined bytes and GB, and the fingerprint of the reviewed plan |
| `skipped.tsv` | Run accessions and reasons for invalid records, only when encountered. Ordinary filter exclusions are omitted |

The estimate sums both compressed mates for selected runs only. One GB is
1,000,000,000 bytes. It excludes alignments, indices and other working files.
It includes files already cached if you repeat a download.

### Repeating or resuming a search

`rna-search` caches ENA counts and compressed run metadata for 24 hours.
It reapplies the selection rules each time, so you can change `--per-tissue`
without repeating the ENA queries. Use a new output directory to keep your
previous edits. The cache contains no reads or download approvals.

The default cache directory is `oriongeno/rna-search` under the first available
location in `XDG_CACHE_HOME`, `LOCALAPPDATA` or `~/.cache`. Use `--cache-dir PATH`
to choose another location, `--refresh-cache` to fetch fresh metadata, or
`--no-cache` to bypass cache reads and writes. Expired or damaged entries
are fetched again. If writing fails, the search continues without caching.

Transient network errors, rate limits and temporary server errors get up to
three attempts. An interrupted query, unexpected header or record count
mismatch stops the search before it writes a plan. Rerun the command to
reuse complete batches. If ENA's counts changed, add `--refresh-cache`.
Individual records with missing identifiers, invalid counts or unverifiable
FASTQ pairs are skipped and listed in `skipped.tsv` alongside the preview.

## 2. Review selection

The default target is 10 libraries per tissue. Groups with 6–10 eligible
libraries keep all of them. Groups with fewer than six are retained and
flagged. Each label has up to 20 rows including reserves. There is no global
cap. Set `--per-tissue N` (1–20) to change the target, or restrict the search
to specific accessions with `--runs DRR119244 DRR119245`. The same filters
apply to those accessions.

- The search requires paired transcriptomic RNA-Seq from Illumina, BGISEQ
  or DNBSEQ, at least 2 billion sequenced bases per run, and exactly two
  FASTQ mates with known byte counts and MD5 checksums.
- Metadata filters exclude records marked as single-cell, single-nucleus,
  cell-line, technical replicate or certain specialized assays. The ranking
  favors controls, longer reads up to 100 bases and depth near 10 billion
  bases. It takes one run per BioSample and experiment and interleaves
  projects within a tissue.
- Labels come from `tissue_type` or `tissue_lib`, with case and punctuation
  normalized. Missing labels and flagged experimental conditions start
  unselected. The blank tissue row contains up to 20 unlabelled candidates.
- Check synonyms, spelling, experimental conditions and donor independence.
  Public records can miss technical replicates and single-cell protocols.
  The search does not infer tissue from titles or manually curate projects.

Edit only `selected` (1 to include, 0 to skip) and `tissue` in
`libraries.tsv`. Give each selected row a single tissue label such as
`spinal_cord`. Save the file as UTF-8 tab-separated text. After any edit,
refresh the preview locally to check the revised counts and size.

```bash
oriongeno rna-download --plan outputs/newt_rna/libraries.tsv
```

## 3. Confirm and download

Run this command only after reviewing the totals and available disk space.
It refuses a plan that has changed since the last preview.

```bash
oriongeno rna-download --plan outputs/newt_rna/libraries.tsv --confirm
```

Each mate is checked against ENA's file size and MD5. Repeat the command
after an interruption to reuse verified files under `fastq/`. An incomplete
mate restarts from the beginning. A mismatched existing file stops the
download so you can inspect it.

Once all pairs pass verification, set `external_evidence.rnaseq_list` to the
absolute path of `outputs/newt_rna/rnaseq.list`, or supply it to
`oriongeno evidence --rnaseq-list`. The list uses absolute paths and one
`R1 R2 fastq tissue` record per library. Discovery does not change the
[transcript support rules](tissue-annotation.md#transcript-support-by-tissue)
or start annotation. Use a fresh directory for a different selection after
the list has been published.
