# OrionGeno command-line tools

The Python package provides sequence prediction and annotation-processing commands.
For a complete run, follow the [project quick start](../README.md).

| Command | Purpose |
| --- | --- |
| `python -m oriongeno` | Single-process sequence prediction. |
| `python -m oriongeno multi` | Multi-GPU sequence prediction. |
| `python -m oriongeno external-evidence` | Run the Snakemake evidence branch. |
| `python -m oriongeno evidence-export` | Export evidence annotation and sequences. |
| `python -m oriongeno evidence-merge` | Merge annotations. |
| `python -m oriongeno dropped-transcripts` | Export rejected OrionGeno transcripts. |

Append `--help` for command options. See the
[parameter guide](../docs/oriongeno-parameter-guide.md),
[merge guide](../docs/evidence-merge-guide.md), and
[workflow guide](../workflow/README.md).
