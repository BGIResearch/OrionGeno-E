# Optional project training

Replace the paths in [project.json](project.json), retaining one or more
assemblies, then run from a source checkout in the Linux workflow environment:

```bash
oriongeno project-train --manifest examples/project_training/project.json \
  --project /results/my_project --cores 16 --dry-run
oriongeno project-train --manifest examples/project_training/project.json \
  --project /results/my_project --cores 16 --devices 0
```

Both Linear and Nonlinear merge models are trained by default. The annotation
workflow uses them only when `evidence_merge.merge_model` explicitly selects a
versioned model. See the [project training guide](../../docs/project-training.md)
for input requirements, reference-label scope, data partitions, updating and
pangenome deployment. The DNA prediction checkpoint is kept fixed.

To train on external candidates as well, use the
[full-processing manifest](project.full.json) and the
[full candidate guide](../../docs/candidate-processing.md). Its explicit
`candidate_processing: full` option applies to both feature generation and labels.
