# Model inputs

| What do you want to do? | What you need |
| --- | --- |
| Try the [CPU demo](../README.md#try-the-cpu-example) | Everything is included. |
| Predict genes directly from DNA | Supply an OrionGeno checkpoint directory and an NVIDIA GPU. |
| Reuse [existing predictions](../workflow/README.md#reuse-annotations) | Supply their GFF for the same assembly. You can skip the checkpoint. |
| Run the default merge | Snakemake selects the bundled merge model and builds its inputs. |

## Sequence prediction checkpoint

OrionGeno-E **v1.1.0** uses the [OrionGeno **v1.0.2** sequence prediction weights](https://huggingface.co/BGI-Research/OrionGeno/tree/main/checkpoints/v1.0.2).
The software and the weights have separate version numbers. Choose the
folder for the group that contains your target species.

| Target group | Folder under `checkpoints/v1.0.2/` |
| --- | --- |
| Flowering plants | `Angiosperm` |
| Green algae in Chlorophyta | `Chlorophyta` |
| Fungi | `Fungi` |
| Mammals | `Mammalia` |
| Birds | `Aves` |
| Ray-finned fishes | `Actinopterygii` |
| Other vertebrates | `Other_vertebrata` |
| Arthropods | `Arthopoda` |
| Other invertebrates | `Other_invertebrata` |
| Protozoa | `Protozoa` |

### Download a checkpoint

After [installing the GPU environment](installation.md#environment), run
the following from the repository root. Replace `Angiosperm` with the
folder for your group. Copy the printed `checkpoint` line into
[your configuration](../workflow/README.md#2-set-five-paths).

```bash
weights=checkpoints/v1.0.2/Angiosperm
hf download BGI-Research/OrionGeno --include "$weights/*" --local-dir .
printf 'checkpoint: "%s"\n' "$PWD/$weights"
```

Use the exact spelling and capitalization shown on Hugging Face, including
`Arthopoda` for arthropods. Set the workflow's top-level `checkpoint` to the
absolute path of the downloaded folder containing `config.json` and
`pytorch_model.bin`. For example, if the weights are under `/data/checkpoints`,
the setting for a flowering plant is

```yaml
checkpoint: /data/checkpoints/v1.0.2/Angiosperm
```

Use the same directory for `--checkpoint` when running prediction directly.
The packaged OrionGeno model loads the configuration and weights together
through `from_pretrained`.

The bundled CPU example skips sequence prediction. If you already have an
OrionGeno annotation, [disable prediction and set `oriongeno_gff`](../workflow/README.md#reuse-annotations)
to skip the checkpoint download.

## Optional species conditioning

Leave `prediction.species_name: null`, or omit `--species-name` for direct
prediction, to run without species conditioning.

Conditioning requires a compatible model and the optional lookup table at
`oriongeno/model_packages/species_embeddings_pca_formatted_numpy_float32.pkl`.
That asset is not bundled. A supplied species name must be an available lookup
key; it does not select or download a checkpoint.

## Merge model assets

Linear and Nonlinear use separate packaged assets by default. Snakemake selects
the matching asset and prepares the required intermediate files automatically.

| Mode | Packaged asset |
| --- | --- |
| Linear | `oriongeno/model_packages/merge_linear.pkl` |
| Nonlinear | `oriongeno/model_packages/merge_nonlinear.pkl` |

No additional merge-model download or manual feature preparation is needed for
the full workflow. These assets are separate from the sequence prediction
checkpoint. Original does not require a merge-model asset.

[Asset metadata](../oriongeno/model_packages/merge_models.json) provides the
required scikit-learn version and file checksums. Use compatible package versions
when loading the bundled files.

A compatible custom asset can be selected with `evidence_merge.merge_model`.
See the [merge guide](evidence-merge-guide.md) for direct commands and input
compatibility requirements.

To generate a compatible project asset from annotated assemblies, use the optional
[`project-train` and `project-update` commands](project-training.md). These train
only the Linear/Nonlinear CDS selectors. The DNA checkpoint and default annotation
workflow stay unchanged; target annotation needs no reference labels.
