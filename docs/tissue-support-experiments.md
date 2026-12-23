# Why OrionGeno-E counts RNA support within tissues

The historical experiments below used 10% within each tissue. The current
[support rule](tissue-annotation.md#transcript-support-by-tissue) uses 20%
and the final merge retains [one representative per CDS chain](evidence-merge-guide.md#one-transcript-per-cds-chain).

In the Iberian ribbed newt (*Pleurodeles waltl*), increasing the RNA panel
from 8 to 64 libraries changed gene precision and recall by less than one
percentage point each. The larger panel provided thousands more RNA
structures before filtering, yet fewer survived the global support cutoff.
Counting support within tissues recovered many of these structures at
the cost of lower precision.

## 1. What changed when we added more libraries?

The original filter kept a transcript if at least 10% of all RNA libraries
supported it or its maximum expression reached 100 transcripts per million
(TPM). We compared the final protein-coding annotations against RefSeq
for newt (`GCF_031143425.1`) and human (`GCF_000001405.40`).

A gene counts as matched if at least one transcript or coding sequence
(CDS) matches. A CDS chain match requires the same sequence identifier,
strand and coordinates for every CDS segment. We count identical chains
once. Precision is the fraction of predictions that match the reference.
Recall is the fraction of the reference recovered.

| Species | RNA libraries | Gene precision | Gene recall | CDS chain precision | CDS chain recall |
| --- | ---: | ---: | ---: | ---: | ---: |
| Newt | 8 | 82.54% | 81.46% | 59.10% | 63.15% |
| Newt | 64 | 82.65% | 80.47% | 65.61% | 61.02% |
| Human | 5 | 84.58% | 92.40% | 52.92% | 42.20% |
| Human | 187 | 83.08% | 91.97% | 51.63% | 42.75% |

The larger newt run matched **800 fewer** reference CDS chains despite
higher precision. In human, adding 182 Oxford Nanopore libraries to five
short-read libraries recovered only **542 more** chains on balance.
These historical comparisons motivated the experiments below. The newt
runs used different revisions of the merge code, and the human comparison
also changed the mix of sequencing technologies.

## 2. Where did the extra RNA evidence go?

We took the original eight newt libraries (`DRR119244`–`DRR119251`) from
the same set of 64 short-read assemblies and repeated transcript merging.
For each of 34,531 multi-exon reference CDS chains, we asked whether a
single assembled transcript spanned both coding boundaries and matched all
internal splice junctions. Untranslated regions (UTRs) could differ.
This measures whether the
RNA structure is available before the workflow predicts translation starts
and stops.

| Reference CDS chains covered by an RNA structure | 8 libraries | 64 libraries |
| --- | ---: | ---: |
| In at least one individual assembly | 20,481 | 27,156 |
| After merging, before the support filter | 20,313 | 26,822 |
| After the global support filter | 20,313 | 18,253 |

**The gain of 6,509 structures before filtering became a loss of 2,060.**
For transcripts below 100 TPM, the global rule raised the minimum from
one supporting library to seven. Of the 56 added libraries, 24 came from
limb buds or regenerating limbs. The panel still contained just one
brain library.

Two newt transcripts illustrate how support was lost.

- **CNIH2** (`XM_069207924.1`). Only the brain library, `DRR119244`,
  yielded a compatible transcript. Its maximum TPM was 98.08. The same
  assembly passed at 1 of 8 libraries and failed at 1 of 64.
- **PAX6** (`XM_069223501.1`). Assemblies from 21 libraries supported
  the same coding structure, but they had 16 different 5′ UTR splice
  patterns. No single pattern had support in more than five libraries.
  The workflow counts support for each full transcript separately.

## 3. What happens if we change the filter?

Within each species, we held the per-library assemblies, genome predictions
and protein inputs fixed. We compared the global rule with a rule that
also accepts support in at least 10% of libraries in **any one labelled
group**. Both retain the maximum TPM exemption. We also ran the newt
workflow with this support filter removed. All runs used the Nonlinear
merge and retained the downstream checks.

The 64 newt libraries formed 14 groups. The 187 human libraries formed
28 groups, including tissues, tumour samples and cell types. For all three
newt runs we aligned `DRR152670` in chunks and combined the alignments.
This comparison has its own global baseline.

In newt, the tissue rule increased RNA coverage from 18,253 to **25,803**
multi-exon CDS structures. Of the 3,987 structures present in the original
eight-library merge that the global filter removed at 64 libraries, the
tissue rule retained 3,709. The final CDS scores below include single-exon
chains as well.

| Species | Filter | Transcripts retained | Final CDS chains | Exact RefSeq matches | Precision | Recall |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Newt | Global | 56,988 | 34,914 | 22,903 | 65.60% | 61.02% |
| Newt | Global or tissue | 938,333 | 52,307 | 26,283 | 50.25% | 70.02% |
| Newt | Filter removed | 1,388,750 | 58,689 | 26,778 | 45.63% | 71.34% |
| Human | Global | 72,375 | 82,108 | 42,392 | 51.63% | 42.75% |
| Human | Global or tissue | 1,108,304 | 105,782 | 48,990 | 46.31% | 49.40% |

The reference sets contained 37,535 newt and 99,162 human CDS chains.
Both *CNIH2* and *PAX6* matched the reference in the tissue run. Removing
the filter entirely in newt yielded a net gain of 495 more matches over
the tissue rule, while precision fell a further 4.62 percentage points.

### Why gene recall changed less than CDS chain recall

Switching from global to tissue support raised gene recall from 80.48% to
83.27% in newt and from 91.97% to 93.29% in human. Gene precision fell
from 82.65% to 82.20% and from 83.08% to 77.62%, respectively.

Most new CDS matches belonged to genes the global run already matched.
Finding another coding isoform of such a gene adds no further gene-level
match. Downstream selection also dropped some previously matched chains.

| Species | Newly matched CDS chains | Of these, on previously matched genes | Previously matched chains lost | Net gain |
| --- | ---: | ---: | ---: | ---: |
| Newt | 3,612 | 2,797 (77.4%) | 232 | 3,380 |
| Human | 9,254 | 8,770 (94.8%) | 2,656 | 6,598 |

## 4. How the v1.0.9 experiments selected transcripts

Use the same [tissue label](tissue-annotation.md#transcript-support-by-tissue)
for libraries from the same tissue. Each row in the RNA list counts once.
During transcript merging, the experimental filter kept a candidate if
**any** of the following conditions held.

- At least 10% of libraries in one labelled tissue support it.
- At least 10% of all libraries support it, including unlabelled libraries.
- Its maximum TPM across libraries is at least 100.

To use the global filter, omit the labels. If you still need expression
reports, run [`tissue-annotate`](tissue-annotation.md#reuse-an-existing-annotation-optional)
separately on the final annotation.

### Current limitations

**Small groups can admit weakly supported transcripts.** One library is
enough in a group of 1–10. Of the additional RNA transcripts passing the
filter, 577,583 of 881,345 in newt and 621,814 of 1,035,929 in human had
support from just one library. Both panels gained CDS recall and lost
precision. A RefSeq mismatch alone cannot distinguish an assembly error
from an unannotated isoform. Check independent RNA or protein evidence
before interpreting a new model.

**The filter can only select assembled transcripts.** In newt, 7,375 of
34,531 multi-exon reference CDS chains lacked a compatible transcript in
every individual assembly. Changing the support cutoff cannot restore
these structures at this step. Different UTRs can still split support
within a tissue, and later coding checks can still reject a candidate.

### Which results apply to v1.0.9?

We tested the filter changes in the v1.0.7 workflow. Repeating the final
merge in v1.0.8 preserved the CDS chains in both tissue runs. The v1.0.9
verification reproduced all four merged RNA GTF files byte for byte
(global and tissue filters in each species). We have yet to repeat the
full annotation and [RefSeq assessment](assessment.md#protein-coding-structure)
with v1.0.9.

## 5. Raising the threshold and selecting one coding representative

We replayed the support filters on a fixed pool of models from the 10% run.
Within each retained CDS chain, the library count had first priority. Ties
used complete long-read paths, the weakest junction and the remaining
[selection criteria](evidence-merge-guide.md#one-transcript-per-cds-chain).
Both rows per species include this deduplication. Values are precision / recall
in percent. The minimum within-tissue support was one library.

| Species | Within tissue | Coding transcripts | Gene | CDS chain | Transcript |
| --- | ---: | ---: | ---: | ---: | ---: |
| Human | 10% | 105,782 | 77.58 / 93.26 | 46.31 / 49.40 | 38.96 / 28.09 |
| Human | 20% | 89,720 | 78.82 / 92.18 | 50.23 / 45.45 | 42.76 / 26.13 |
| Newt | 10% | 52,307 | 82.18 / 83.25 | 50.25 / 70.02 | 48.25 / 54.53 |
| Newt | 20% | 44,528 | 82.25 / 82.01 | 56.31 / 66.80 | 54.28 / 52.20 |

At 20%, both panels retained about 15% fewer coding transcripts. Gene recall
fell by 1.08 percentage points in human and 1.24 in newt. Models without a
direct RNA match stayed in the pool. We did not repeat the full annotation,
so these numbers measure filtering and representative selection alone.
UTR isoforms lost during deduplication can lower transcript recall even
when the set of coding chains stays the same.
