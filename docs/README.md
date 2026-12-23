# OrionGeno-E guides

**New here?** [Run the CPU example](../README.md#try-the-cpu-example)
or follow the [中文入门指南](quickstart.zh-CN.md). You can finish the
example with the files in this repository.

## Use your own data

| Where are you starting? | What to do |
| --- | --- |
| I have a genome and want to predict genes | [Check the model files](model-inputs.md) → [Install the GPU environment](installation.md#environment) → [Run the workflow](../workflow/README.md#configure-and-launch) |
| I have predictions for this genome | [Use one BAM and proteins](../examples/bam_protein/README.md#test-your-own-bam-and-proteins) or [reuse predictions with several libraries](../workflow/README.md#reuse-annotations) |
| I have two annotation files | [Merge them on a CPU](../README.md#merge-existing-annotations) |
| I need RNA or protein data | [Find RNA reads](rna-search.md) · [Find related proteins](protein-search.md) |
| I have reads or alignments | [Write the RNA list](input-formats.md#rna-manifest-modes) · [Add tissue labels](tissue-annotation.md) |
| My run stopped | [Check the installation](installation.md#troubleshooting) · [Resume a run](../workflow/README.md#resume-and-inspect-failures) |

## Use your results

- [Find the final GFF and read a transcript](outputs.md)
- [Extract protein and transcript sequences](outputs.md#export-final-sequences)
- [Read tissue labels and support fractions in the GFF](tissue-annotation.md#read-column-9)
- [Review RNA filtering experiments in newt and human](tissue-support-experiments.md)
- [Check accuracy or completeness](assessment.md) · [View benchmark tables](benchmark.md)

## Go further

| Topic | Reference |
| --- | --- |
| How it works | [Pipeline overview](pipeline-overview.md) · [Merge rules](evidence-merge-guide.md) · [Pseudogenes](pseudogene-candidates.md) |
| Configuration | [Parameters](oriongeno-parameter-guide.md) · [CPU, memory and disk](../workflow/README.md#resources) · [Commands](../oriongeno/README.md) |
| Other predictions and models | [AUGUSTUS and BRAKER inputs](candidate-processing.md) · [Train a project model](project-training.md) |
| Development | [Run tests](../tests/README.md) · [Release notes](../CHANGELOG.md) |
