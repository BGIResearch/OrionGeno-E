"""One existing coding transcript per exact genomic CDS chain."""

from collections import defaultdict
from math import isfinite

from .annotation import prefix_one_identifier
from .transcripts import (
    transcript_exon_intron_signature,
    transcript_orf_signature,
    transcript_ref_key,
)


def rna_signature(transcript):
    """Include UTR junctions. Unspliced RNA must match both endpoints."""
    if len(transcript.exon_segments) == 1:
        return transcript.exon_segments[0]
    return transcript_exon_intron_signature(transcript)


def index_library_support(index, transcript):
    # The merged RNA GTF encodes :supporting_libraries:maximum_TPM in each ID.
    parts = transcript.transcript_id.rsplit(":", 2)
    if len(parts) != 3 or not parts[1].isdecimal():
        return
    try:
        tpm = float(parts[2])
    except ValueError:
        return
    if not isfinite(tpm) or tpm < 0:
        return
    signature = rna_signature(transcript)
    if signature:
        # Multiple records can describe the same libraries. Never sum their counts.
        index[signature] = max(index.get(signature, (0, 0.0)), (int(parts[1]), tpm))


def weakest_junction(chain, stats):
    tier = 3
    for chrom, strand, start, end in chain:
        libraries = set()
        reads = 0
        for obs in stats.get((chrom, start, end), ()):
            if strand == "+":
                count = obs.qualified_plus_reads
                if count is None:
                    count = obs.plus_strand_alignment_count
            elif strand == "-":
                count = obs.qualified_minus_reads
                if count is None:
                    count = obs.minus_strand_alignment_count
            else:
                return 0
            if count:
                # Mixed libraries have separate short and long statistics files.
                label, _, sample = obs.sample_label.partition(":")
                libraries.add(
                    sample if label == f"{sample}.{obs.library_type}" else obs.sample_label
                )
                reads += count
        if not reads:
            return 0
        tier = min(tier, 3 if len(libraries) >= 2 else 2 if reads >= 2 else 1)
    return tier


def representative_rank(libraries, long_chain, splice, exact_rna, score, tpm, length, tid):
    return (-libraries, -long_chain, -splice, -exact_rna, -score, -tpm, -length, tid)


def cds_chain_replacements(refs, metrics, evidence):
    """Return removed -> retained source/ID pairs after all structural edits."""
    groups = defaultdict(list)
    for ref in refs:
        cds = transcript_orf_signature(ref.transcript)
        if cds:
            groups[cds].append(ref)

    replacements = {}
    for group in groups.values():
        if len(group) == 1:
            continue
        chains = {
            transcript_ref_key(r): transcript_exon_intron_signature(r.transcript) for r in group
        }
        compare_splice = all(chains.values()) and bool(evidence.rna_junction_stats)

        def rank(ref):
            t = ref.transcript
            key = transcript_ref_key(ref)
            row = metrics.get(key, {})
            chain = chains[key]
            libraries, tpm = evidence.rna_chain_support.get(chain or rna_signature(t), (0, 0.0))
            long_chain = bool(chain and evidence.long_chain_reads.get(chain, 0) >= 2)
            splice = weakest_junction(chain, evidence.rna_junction_stats) if compare_splice else 0
            return representative_rank(
                libraries,
                long_chain,
                splice,
                bool(row.get("rna_exact_chain_support")),
                float(row.get("decision_score", 0)),
                tpm,
                sum(end - start + 1 for _, _, start, end in t.exon_segments),
                prefix_one_identifier(t.transcript_id, ref.source.id_prefix),
            )

        winner = transcript_ref_key(min(group, key=rank))
        for key in chains:
            if key != winner:
                replacements[key] = winner
    return replacements
