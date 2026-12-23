"""Resource and file dependencies shared by workflow rules (no ML imports)."""

from pathlib import Path
# The standalone index validator must also run without the package on sys.path.
if __name__ != "__main__":
    from oriongeno.prediction_checkpoint import checkpoint_inputs as checkpoint_inputs


def alignment_threads(allocated, align_requested, sort_requested):
    """Split an allocated CPU budget between concurrent alignment and sorting.

    The returned sort count includes its main thread; samtools -@ receives one
    less. At one allocated CPU the two serial processes necessarily time-share.
    """
    allocated = max(1, int(allocated))
    align_requested = max(1, int(align_requested))
    sort_requested = max(1, int(sort_requested))
    total = min(allocated, align_requested + sort_requested)
    sort = min(sort_requested, max(1, total * sort_requested // (align_requested + sort_requested)))
    align = min(align_requested, max(1, total - sort))
    return align, sort


def memory_request(megabytes, budget):
    """Reject oversized jobs before Snakemake silently caps their declarations."""
    budget = getattr(budget, "value", budget)  # Snakemake 9 wraps budgets in Resource.

    def resolve(wildcards):
        requested = int(megabytes)
        if budget is not None and requested > int(budget):
            raise ValueError(
                f"Job requests {requested} MB but workflow budget is {budget} MB; "
                "use a larger-memory host or lower this job's configured request only after measuring it"
            )
        return requested
    return resolve


def validate_hisat2_index(prefix):
    """Return all eight components of a complete small or large HISAT2 index."""
    for suffix in ("ht2", "ht2l"):
        paths = [Path(f"{prefix}.{number}.{suffix}") for number in range(1, 9)]
        if all(path.is_file() and path.stat().st_size > 0 for path in paths):
            return [str(path) for path in paths]
    raise ValueError(f"Incomplete HISAT2 index: {prefix}; all eight nonempty .ht2 or .ht2l files are required")


def hisat2_index_extension(genome):
    """Use FASTA bytes as a conservative upper bound on the number of bases.

    Called after decompression. The small-index limit is 2**32 bases; headers
    and whitespace only increase the byte count, so this never selects a small
    index for an oversized reference and avoids scanning the whole genome.
    """
    return "ht2" if Path(genome).stat().st_size < 2**32 else "ht2l"


def hisat2_index_components(prefix, extension):
    if extension not in ("ht2", "ht2l"):
        raise ValueError(f"Invalid HISAT2 index extension: {extension!r}")
    return [f"{prefix}.{number}.{extension}" for number in range(1, 9)]


if __name__ == "__main__":
    import sys

    validate_hisat2_index(sys.argv[1])
