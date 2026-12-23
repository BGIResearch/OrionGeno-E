# Find related RefSeq proteins

Already have related protein sequences? Set `external_evidence.proteins`
to the path of your FASTA in [the workflow configuration](../workflow/README.md#2-set-five-paths).
Otherwise, use this guide to choose related species and build `proteins.faa`.

Install the [Python package](installation.md#two-file-merge) first. The search
previews species and file sizes. Step 3 downloads the sequences.
[SwissProt](input-formats.md#genome-and-annotations) is a separate option.

## 1. Set the search boundary and preview species

```bash
oriongeno protein-search --species "Pleurodeles waltl" --max-rank order --out-dir outputs/newt_proteins
```

Use either `--species "Pleurodeles waltl"` or `--taxid 8319`. The name must
match a single current NCBI species name, ignoring case and extra spaces.
If candidates are listed, check them and rerun with the appropriate `--taxid`.
Use `--taxid` directly for a subspecies or strain. Successful name lookups
use the same 24-hour metadata cache as the rest of the search.

Use a new or empty directory. The example limits the Iberian ribbed newt
to other species in its order. The default boundary is **class**. The
`--max-rank` option accepts either column below.

| Rank | Alias |
| --- | --- |
| `kingdom` | 界 |
| `phylum` | 门 |
| `class` | 纲 |
| `order` | 目 |
| `family` | 科 |
| `genus` | 属 |
| `species` | 种 |

The TaxID can identify a eukaryotic species, subspecies or strain. The search
excludes the target species, including its strains and subspecies. Therefore
`species` gives an empty preview. Choose `genus` for the closest other species.
Missing ranks are skipped without expanding beyond the boundary.

- OrionGeno searches [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/)
  for annotated RefSeq reference genomes, starting at the genus. At each step
  it ranks candidates by the closest shared node in NCBI Taxonomy. Candidates
  sharing a node are ranked by complete or chromosome-level assembly, NCBI
  RefSeq annotation provider, higher BUSCO completeness and lower duplication
  when available, then accession. One assembly is kept per species. Review
  the provider and quality information, especially when comparing distant taxa.
- The default `--protein-target 500000` counts protein IDs **before**
  sequence deduplication. Each whole proteome is added in order. Exactly
  500,000 IDs continues the search. The first total above 500,000 stops it.
  If the chosen range runs out, all eligible species are kept even below
  the target. A network failure is reported separately.
- The preview reads [NCBI assembly metadata](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/policies-annotation/genomeftp/).
  It counts unique IDs for CDS features with protein products, using the
  assembly-wide total or a single assembly unit. It requests only the headers
  of compressed FASTA files. Size estimates use decimal MB and exclude the
  space needed for the uncompressed FASTA, temporary files and alignments.

### Repeat a search

Each search builds a fresh plan. By default, OrionGeno reuses NCBI taxonomy,
reference assembly lists and verified file metadata for **24 hours** across
plan directories. It always reruns the ranking and stopping rules with the
requested TaxID, rank and protein target. The metadata cache contains no
protein sequences or download confirmations.

The cache lives under `oriongeno/protein-search` in `XDG_CACHE_HOME`,
`LOCALAPPDATA` or `~/.cache`, in that order. Use `--cache-dir PATH` to
choose a different location. The command reports cache hits and misses.
Expired or damaged entries are fetched again. If the cache cannot be
written, the search continues without it.

Use `--refresh-cache` to request current metadata and update the cache,
or `--no-cache` to bypass both reads and writes. For example, to check
for recent releases while keeping the earlier plan intact, use a new
output directory.

```bash
oriongeno protein-search --taxid 8319 --max-rank order --refresh-cache --out-dir outputs/newt_proteins_updated
```

### Missing assemblies and interrupted queries

If a candidate lacks a protein archive, a usable count, a checksum or a
valid file size, OrionGeno logs the accession, species and reason in
`summary.json` under `search.skipped_assemblies`. It continues in the original
rank order. Another eligible assembly of that species can still be selected.
Skipped assemblies contribute no proteins or bytes. If all candidates fail
these checks the stop reason is `no_usable_assemblies`.

Network and service failures that persist after retries, or incomplete
taxonomy or assembly queries, stop the search before a plan is written.
Rerunning the command can reuse completed metadata requests. A confirmed
download still stops on a failed transfer or checksum mismatch.

## 2. Check or edit the selection

`species.tsv` lists the species in search order, shared taxon, RefSeq
accession, annotation provider, BUSCO completeness as a fraction when
available, protein count, compressed size and MD5. Set `selected` to 0 to
exclude a species or 1 to include it. Preserve the other columns and row order.
Save as UTF-8 tab-separated text.

`summary.json` records the search boundary, stop reason, selected species count,
pre-deduplication protein total and estimated download size. After an edit,
run this offline preview to update the totals and review your selection.
Deselecting a species does not trigger a new search.

```bash
oriongeno protein-download --plan outputs/newt_proteins/species.tsv
```

## 3. Confirm and use the FASTA

Only after reviewing the plan, run the following command. An edited plan
requires a new preview before confirmation.

```bash
oriongeno protein-download --plan outputs/newt_proteins/species.tsv --confirm
```

The command checks each archive's byte count and MD5, reuses verified
files in `archives/`, and combines the proteins using the workflow's exact
sequence deduplication. No additional species are fetched after deduplication.
The final `proteins.faa` is published only after all selected archives pass
verification. For a different selection after publication, use a fresh plan
directory. If the archive has changed at NCBI, refresh the search in a new
directory and review it again.

Use the absolute path to `proteins.faa` as `external_evidence.proteins` in
the workflow configuration or pass it to `oriongeno evidence --proteins`.
This step does not launch annotation.
