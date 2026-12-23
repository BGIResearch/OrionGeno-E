# Gene-level benchmark

Each panel shows one species. The horizontal axis gives gene-level precision
and the vertical axis gives sensitivity (recall). Both are percentages.
Axis ranges vary by species. Asterisks mark the six species used to train
the OrionGeno-E merge classifier.

![Gene-level precision and sensitivity for 19 species. Red triangles show OrionGeno-E and teal plus signs show EGAPx for 13 species.](figures/benchmark-gene-by-species.png)

[Full-size figure](figures/benchmark-gene-by-species.png) ·
[Per-species scores (CSV)](benchmark-data/benchmark.csv) ·
[Mean scores (CSV)](benchmark-data/benchmark-summary.csv)

## Comparing methods on the same species

Six methods have scores for all 19 species. For comparisons with EGAPx,
use the 13 species with results for all seven methods. Across those species,
mean gene-level F1 was **86.6% for OrionGeno-E** and **79.4% for EGAPx**.

| Method | Precision (%) | Sensitivity (%) | F1 (%) |
| --- | ---: | ---: | ---: |
| OrionGeno-E | 87.51 | 85.92 | 86.60 |
| EGAPx | 79.81 | 79.18 | 79.38 |
| EviAnn | 87.63 | 80.47 | 83.75 |
| BRAKER4 | 69.97 | 80.45 | 74.30 |
| OrionGeno | 71.09 | 79.72 | 74.74 |
| ANNEVO | 73.34 | 76.48 | 74.70 |
| Tiberius | 64.85 | 69.53 | 66.98 |

Each species has equal weight. We averaged the per-species F1 scores directly.
The mean scores CSV includes both comparisons, identified by `n_species`.

The figure and scores come from Figure 2 of the OrionGeno-E benchmark
(benchmark data release v1.0.1). The per-species CSV records the source of
each score in `score_source`. The [RNA support experiments](tissue-support-experiments.md)
evaluate the tissue filter separately.
