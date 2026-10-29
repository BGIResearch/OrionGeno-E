# Model inputs

## Sequence prediction checkpoint

Provide an OrionGeno checkpoint directory through `--checkpoint` or the workflow's
`checkpoint` setting. It must contain the configuration and weights loadable by
the packaged OrionGeno model class through `from_pretrained`. An arbitrary DNA
language-model checkpoint is not interchangeable with it.

Sequence prediction weights are not bundled in this repository. Obtain a compatible checkpoint
separately before enabling prediction. If you have an OrionGeno annotation,
disable prediction and provide `oriongeno_gff` as described in the
[workflow guide](../workflow/README.md).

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
