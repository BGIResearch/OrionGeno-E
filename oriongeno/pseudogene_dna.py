"""Check the assembly allele at projected disabling events using genomic reads."""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


MIN_READS = 5
MIN_FRACTION = 0.9
SAM_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def _allele(seq, quality, blocks, start, end):
    # Both flanks must be mapped. An insertion or deletion between them changes the allele.
    offsets = []
    for position in (start, end):
        for ref_start, ref_end, query_start in blocks:
            if ref_start <= position <= ref_end:
                offsets.append(query_start + position - ref_start)
                break
    if len(offsets) != 2:
        return None
    left, right = offsets
    bases, scores = seq[left : right + 1], quality[left : right + 1]
    if not scores or min(scores) < "5" or set(bases) - set("ACGT"):
        return None
    return bases


def dna_index_path(bam):
    bam = Path(bam)
    preferred = Path(str(bam) + ".bai")
    candidates = [Path(str(bam) + ".csi"), preferred, bam.with_suffix(".csi"), bam.with_suffix(".bai")]
    return next((path for path in candidates if path.is_file()), preferred)


def read_support(bam, index, genome, events):
    """Count distinct read templates supporting or contradicting each assembly allele."""
    windows = defaultdict(list)
    for seqid, positions in set(events):
        contig = genome[seqid]
        start, end = min(positions) - 3, max(positions) + 3
        if 1 <= start and end <= len(contig):
            reference = contig[start - 1 : end].upper()
            if not set(reference) - set("ACGT"):
                windows[seqid].append((start, end, positions, reference))
    if not windows:
        return {}
    starts = {}
    for seqid, rows in windows.items():
        rows.sort()
        starts[seqid] = [row[0] for row in rows]
    calls = defaultdict(dict)
    contig_lengths = {}
    with TemporaryDirectory() as temp:
        bed = Path(temp) / "events.bed"
        with bed.open("w", encoding="utf-8") as handle:
            for seqid in sorted(windows):
                for start, end, _, _ in windows[seqid]:
                    handle.write(f"{seqid}\t{start - 1}\t{end}\n")
        command = ["samtools", "view", "-h", "-M", "-L", str(bed), "-F", "3844", "-q", "30",
                   "-X", str(bam), str(index)]
        with subprocess.Popen(command, stdout=subprocess.PIPE, text=True, encoding="utf-8") as process:
            try:
                for line in process.stdout:
                    if line.startswith("@SQ\t"):
                        fields = dict(item.split(":", 1) for item in line.strip().split("\t")[1:])
                        contig_lengths[fields["SN"]] = int(fields["LN"])
                    if line.startswith("@"):
                        continue
                    name, _, seqid, pos, mapq, cigar, _, _, _, seq, quality, *_ = line.rstrip().split("\t")
                    if mapq == "255" or quality == "*" or "N" in cigar:
                        continue
                    ref_start, query_pos = int(pos), 0
                    ref_pos, blocks = ref_start, []
                    for size, op in SAM_CIGAR.findall(cigar):
                        size = int(size)
                        if op in "M=X":
                            blocks.append((ref_pos, ref_pos + size - 1, query_pos))
                        if op in "M=XD":
                            ref_pos += size
                        if op in "M=XIS":
                            query_pos += size
                    if seqid not in windows:
                        continue
                    left = bisect_left(starts[seqid], ref_start)
                    right = bisect_right(starts[seqid], ref_pos - 1)
                    for start, end, positions, reference in windows[seqid][left:right]:
                        if end >= ref_pos:
                            continue
                        allele = _allele(seq.upper(), quality, blocks, start, end)
                        if allele is not None:
                            templates = calls[seqid, positions]
                            templates[name] = templates.get(name, True) and allele == reference
            except BaseException:
                process.kill()
                raise
        if process.returncode:
            raise subprocess.CalledProcessError(process.returncode, command)
    for seqid in windows.keys() & contig_lengths.keys():
        if contig_lengths[seqid] != len(genome[seqid]):
            raise ValueError(f"DNA BAM and reference FASTA disagree on contig length: {seqid}")
    support = {}
    for event, templates in calls.items():
        matching = sum(templates.values())
        support[event] = (matching, len(templates))
    return support
