# Pseudogene candidates and raw-alignment discovery

The evidence workflow nominates homologous copies before deciding whether a
transcript can receive a pseudogene label. Candidate recall and final-label
recall are separate outputs.

## Configure the candidate thresholds

The BLASTP branch compares proteins from single-exon genes with proteins from
multi-exon transcripts. A query gene enters this branch only when all of its
transcripts are single exon. The default thresholds are strictly greater than
80% identity and 80% query coverage. Coverage is calculated as
`alignment_length / (query_length + 1)`. A conservative configuration can use
`min_identity: 90.0` and `min_query_coverage: 0.9` with the same coverage definition.

```yaml
external_evidence:
  pseudogene_catalog_prefix: results/evidence/oriongeno_evidence.pseudogene_catalog
  pseudogene_dna_bam: /path/to/independent_genomic_dna.bam
  pseudogene_coding_gff: /path/to/trusted_cds.gff3
  pseudogene:
    min_identity: 80.0
    min_query_coverage: 0.8
    raw_enabled: true
    search_enabled: true
    alignment_min_identity: 0.8
    alignment_min_query_coverage: 0.9
    minimum_aligned_aa: 75
    minimum_protein_support: 2
    minimum_consensus: 0.8
    cluster_overlap: 0.8
    event_cluster_overlap: 0.5
    fragment_join_gap: 1000
    search_secondary_ratio: 0.5
    search_output_ratio: 0.5
    search_max_secondary: 100
    search_max_intron: 300000
    genetic_codes: {}  # example: {chrM: 2} for vertebrate mitochondrial DNA
    excluded_contigs: []
```

Raw discovery and the dedicated search are enabled by default. Each branch can
be disabled independently with its corresponding switch. Their candidate-only
search leaves the protein alignments used to build coding models unchanged.
Fill the input paths in
[`evidence_merge.minimal.yaml`](../workflow/config/evidence_merge.minimal.yaml),
save a local configuration, and launch from the repository root:

```bash
snakemake -s workflow/Snakefile \
  --configfile workflow/config/evidence_merge.local.yaml \
  --cores 32 -n

snakemake -s workflow/Snakefile \
  --configfile workflow/config/evidence_merge.local.yaml \
  --cores 32 --rerun-incomplete
```

The local configuration supplies the genome, RNA/protein inputs, prediction or
checkpoint, and output directory as described in the [workflow guide](../workflow/README.md).
Discovery and the legacy CDS audit use NCBI translation table 1 for ordinary
contigs. They skip mitochondrial contigs detected from FASTA IDs and
descriptions or listed in `external_evidence.mito_contigs` (one ID per line)
unless assigned a table in `external_evidence.pseudogene.genetic_codes`.
An entry in `excluded_contigs` always takes precedence. The standalone commands
accept `--genetic-code` as an explicit fallback table for the run. A per-contig
setting overrides it.

## Discover candidates independently of complete ORFs

`raw_enabled` reads the original miniprot `##PAF` records, before conversion and
CDS repair. CIGAR operations, query/target spans, genomic bases and the selected
translation table are checked. Internal stops and `F/G` frameshift events can
nominate a locus without a pre-existing gene or RNA expression requirement.
Normal terminal stops and ambiguous or inconsistent projections do not nominate
supported pseudogenes.

Clustering uses actual homologous blocks on the same sequence and strand.
Overlapping intron spans do not join unrelated loci. A representative prevents
transitive overlap bridges. Fragment joining is considered only after each
alignment passes the identity, query-coverage and aligned-length thresholds.
The default 90% per-alignment query coverage excludes complementary short
fragments before clustering, so they cannot be recovered by fragment joining
with the default settings. For alignments that pass the filters, nearby fragments
of the same protein may join when their query coordinates and genomic ordering
are compatible. Duplicate protein IDs and duplicate source records do not add support.
Projections sharing the same disabling coordinates may consolidate at 50%
reciprocal block overlap, accommodating different parent isoform lengths.
Substantial overlap without a shared event still uses the stricter 80% rule.

`minimum_protein_support` counts distinct protein IDs supporting the same genomic
event. `minimum_consensus` divides that event's supporting protein count by the
distinct proteins in the local defective and compatible intact projections.
An intact projection that covers the event can trigger review even when it has
different alignment boundaries or no corresponding coding annotation.

For admission, the same event must also have at least five distinct DNA read
templates supporting the assembly allele, with at least 90% agreement among
informative templates. The reads must span the event and three bases on each side,
with mapping quality at least 30 and base quality at least 20. A split codon thus
requires reads that span the intervening genomic sequence. Use a coordinate-sorted
BAM from independently sequenced genomic DNA mapped to the input assembly, with
a `.bai` or `.csi` sidecar. The workflow rejects reuse of a configured RNA BAM,
and the BAM preflight rejects recognized RNA aligners and checks that the
index can be queried. BAM and FASTA must share reference IDs, with equal lengths
and matching sequence MD5s wherever the BAM header provides them. Use the original
sequencing provenance to establish DNA origin.
The DNA reads corroborate the local assembly allele and the protein projections
support its interpretation as a disabling event. Review rows distinguish a BAM
that was not supplied, a missing contig, zero informative templates and
insufficient support among informative templates.

## Search beyond the alignments already emitted

`search_enabled` builds a parent library from the supplied pre-label proteins:
longest protein per gene, then identical-sequence deduplication with alias
provenance. Single-exon parent genes are retained. A separate miniprot run exposes
both the secondary-chain and output-score ratios explicitly. Its raw records join
the same event audit; a reference pseudogene annotation is never an input.

The standalone modules can also operate on an existing run:

```bash
python -m oriongeno.pseudogene_search \
  --genome genome.fa --proteins proteins.faa --models loci.gff \
  --output work/pseudogene_search.raw.gff --threads 16 \
  --secondary-ratio 0.5 --output-ratio 0.5 --max-secondary 100

python -m oriongeno.pseudogene_discovery \
  --genome genome.fa --models loci.gff \
  --raw original_miniprot.raw.gff --search-raw work/pseudogene_search.raw.gff \
  --legacy-candidates classic_candidates.tsv --legacy-audit classic_defects.tsv \
  --dna-bam independent_dna.bam --coding-gff trusted_cds.gff3 \
  --output-prefix results/pseudogene_catalog
```

In the workflow, `raw_enabled` and `search_enabled` select the input branches.
The standalone discovery command reads the paths supplied by `--raw` and
`--search-raw` directly; `--config-json` can override its discovery thresholds.
To re-evaluate a saved OrionGeno pseudogene annotation, pass it with `--annotation`
and supply the matching pre-label GFF with `--models`. Discovery rebuilds from that
pre-label GFF, restoring CDS removed by the older labeler. The legacy audit table
contributes source evidence and its cached decision fields are recomputed.
Use the catalog GFF as the primary evidence input to the final merge.

## Products and coding protection

`external_evidence.pseudogene_candidates` names the BLASTP candidate table.
`external_evidence.pseudogene_catalog_prefix` names the integrated products and
defaults to `results/evidence/oriongeno_evidence.pseudogene_catalog` beneath
`base_dir`. It produces:

- `.candidates.tsv`: unified BLASTP/raw/search catalog, deduplicating raw loci
  against substantially overlapping legacy candidates.
- `.selected.tsv`: all classical homology candidates plus raw/search loci that
  pass the event/consensus/conflict policy. Classical entries remain candidates,
  so this file does not imply that every entry is a confirmed pseudogene.
- `.raw.tsv`: all raw loci and review decisions.
- `.events.tsv`: genomic disabling events, protein consensus, and DNA template counts.
- `.models.gff3`: candidate structures and status, including review candidates.
- `.gff3`: pre-label annotation plus supported loci. Existing CDS features remain intact.
- `.manifest.json`: input fingerprints, thresholds, counts, BAM validation,
  translation tables and external CDS protection sources. The manifest records
  whether reference pseudogene labels were used separately from CDS protection.
  The workflow links the catalog manifest in the final merge run manifest.

`raw_projection_records` retains the parent coordinates, original genomic blocks,
alignment ID and disabling events. `post_repair_CDS` records overlapping coding
models so a shortened or repaired CDS does not erase the original evidence.
Same-strand overlap with a CDS block triggers review. The workflow also checks
the `external_evidence.cds` input and any `pseudogene_coding_gff`. Standalone
discovery accepts repeatable `--coding-gff` inputs in the same assembly coordinates.
The protection uses their CDS blocks even where the local gene model lacks a CDS.
Raw loci are labeled as generic pseudogenes when supported: processed versus
duplicated origin requires additional evidence. A raw hit linked to an existing
BLASTP candidate with evidence to retain coding remains in review.
Supported roots use `gene` with `gene_biotype=pseudogene;pseudo=true` so the
final locus merge rebuilds each root once and does not retain an orphan copy.

The workflow exports the integrated `.gff3` as
`results/evidence/oriongeno_evidence.gff` and uses it as the evidence annotation
for the final merge. Its supported labels therefore reach
`results/oriongeno_evidence.merged.gff` automatically. The final merge rebuilds
gene loci and source identifiers; use its provenance table to trace transcript
origins. Candidate tables retain their nomination and review scope.

Evaluate all candidates, supported candidates and coding conflicts separately.
Keep the reference denominator fixed and report both prediction-side precision
and reference-side recall; one prediction may overlap multiple reference loci.
