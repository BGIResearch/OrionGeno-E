# Changelog

## v1.0.2

- Retry compatible protein CDS candidates before restoring unresolved models to
  their original RNA exon structures, with repair coordinates isolated per attempt.
- Use one lncRNA admission decision for formal GFF output and candidate audits.
- Treat long ORFs and local coding overlaps as review warnings while retaining
  supported full and partial CDS conflict checks.
- Record protein alignment quality, optional domain evidence, and projected
  defect locations separately with their input provenance.
- Cap local-abundance thresholds at each group's highest weight so the leading
  model is not removed solely because its weight is below one.
- Skip optional start refinement when either class lacks training or validation
  features, preserving the selected ORF and protein hit.

## v1.0.1

- Baseline release of the genome annotation workflow combining DNA sequence
  prediction, RNA evidence, and homologous proteins, with Original, Linear, and
  Nonlinear merge modes.
