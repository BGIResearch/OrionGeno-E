# OrionGeno command-line tools

For your first run, use the [project quick start](../README.md).
Use these commands for individual tasks. To produce both GFFs
from labelled RNA libraries, follow the [workflow guide](../workflow/README.md#tissue-labels-in-rna-evidence).

| Command | Purpose |
| --- | --- |
| `python -m oriongeno` | Single-process sequence prediction. |
| `python -m oriongeno multi` | Multi-GPU sequence prediction. |
| `python -m oriongeno external-evidence` | Run the Snakemake evidence branch. |
| `python -m oriongeno evidence-export` | Export evidence annotation and sequences. |
| `python -m oriongeno evidence-merge` | Merge annotations. |
| `python -m oriongeno dropped-transcripts` | Export rejected OrionGeno transcripts. |
| `python -m oriongeno tissue-annotate` | Quantify an existing annotation by tissue. |
| `python -m oriongeno rna-search` | Preview public RNA libraries. |
| `python -m oriongeno protein-search` | Preview related protein sets. |
| `python -m oriongeno project-train` | Train project-specific merge models. |
| `python -m oriongeno project-update` | Update an existing project model. |

Append `--help` for command options. See the
[parameter guide](../docs/oriongeno-parameter-guide.md),
[merge guide](../docs/evidence-merge-guide.md), and
[workflow guide](../workflow/README.md).
