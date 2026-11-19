"""Check the assembly allele at projected disabling events using genomic reads."""

from bisect import bisect_left, bisect_right
from collections import defaultdict
import gzip
import hashlib
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from .evidence_tools.bam_preflight import parse_sam_header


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


def validate_dna_bam(bam, index, genome):
    """Check a coordinate-sorted genomic BAM and its explicitly selected index."""
    bam, index = Path(bam).resolve(), Path(index).resolve()
    for path in (bam, index):
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"Independent genomic DNA requires a BAM and its BAI/CSI index: {path}")

    def samtools(*args):
        result = subprocess.run(["samtools", *map(str, args)], capture_output=True, text=True)
        if result.returncode:
            raise ValueError(f"DNA BAM validation failed for {bam}: {result.stderr.strip()}")
        return result.stdout

    samtools("quickcheck", "-v", bam)
    try:
        with gzip.open(bam, "rb") as handle:
            is_bam = handle.read(4) == b"BAM\x01"
    except (OSError, EOFError):
        is_bam = False
    if not is_bam:
        raise ValueError(f"Independent genomic DNA input must be BAM format: {bam}")
    header = samtools("view", "-H", bam).splitlines()
    sizes, sort_order = parse_sam_header(header)
    if sort_order != "coordinate":
        raise ValueError(f"DNA BAM must be coordinate-sorted: {bam}")
    shared = sorted(sizes.keys() & genome.keys())
    if not shared:
        raise ValueError(f"DNA BAM and target FASTA share no reference sequence names: {bam}")
    for seqid in shared:
        if sizes[seqid] != len(genome[seqid]):
            raise ValueError(f"DNA BAM and reference FASTA disagree on contig length: {seqid}")
    checked_md5 = 0
    for line in header:
        tags = dict(field.split(":", 1) for field in line.split("\t")[1:] if ":" in field)
        if line.startswith("@PG\t"):
            programs = {Path(tags.get(key, "")).name.lower().split(".", 1)[0] for key in ("ID", "PN")}
            splice_preset = re.search(r"(?:^|\s)-[a-z]*x\s*splice(?:[^\s]*)?(?:\s|$)", tags.get("CL", ""))
            if programs & {"hisat", "hisat2", "star", "tophat", "tophat2", "gmap"} or (
                "minimap2" in programs and splice_preset
            ):
                raise ValueError(f"DNA BAM header indicates an RNA alignment: {bam}")
        elif line.startswith("@SQ\t"):
            seqid = tags["SN"]
            if "M5" in tags and seqid in genome:
                actual = hashlib.md5(genome[seqid].upper().encode("ascii")).hexdigest()
                if tags["M5"].lower() != actual:
                    raise ValueError(f"DNA BAM and reference FASTA disagree on contig MD5: {seqid}")
                checked_md5 += 1
    samtools("view", "-c", "-M", "-X", bam, index, f"{shared[0]}:1-1")
    return set(shared), {
        "sort_order": sort_order,
        "matched_reference_count": len(shared),
        "md5_verified_reference_count": checked_md5,
        "bam_only_reference_count": len(sizes) - len(shared),
        "fasta_only_reference_count": len(genome) - len(shared),
    }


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
    support = {}
    for event, templates in calls.items():
        matching = sum(templates.values())
        support[event] = (matching, len(templates))
    return support
