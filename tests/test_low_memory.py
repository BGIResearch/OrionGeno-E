import bz2
import gzip
from types import SimpleNamespace

import numpy as np
import pytest

from oriongeno.indexed_fasta import IndexedFasta
from oriongeno.data_processing.fasta_io import load_genome
from oriongeno.data_processing.genome_fasta import GenomeSequences
from oriongeno.data_processing.fasta_windows import FastaWindows
from oriongeno.evidence_tools.fasta_io import load_genome as evidence_genome
from oriongeno.evidence_tools.snap_tools import iter_masked_fasta
from oriongeno.inference_runtime import decoded_array, release_decoded_pages
from oriongeno.memory_budget import available_memory_bytes, workflow_memory_mb
from workflow.lib.runtime_resources import memory_request


@pytest.mark.parametrize("suffix", [".fa", ".fa.gz", ".fa.bz2"])
def test_fasta_intervals_and_closed_input(tmp_path, suffix):
    path = tmp_path / ("genome" + suffix)
    content = b">chr1 description\r\nacGTN\r\nTGCAA\r\nT\r\n\r\n>empty\n>chr2\nACG"
    (gzip.open if suffix.endswith("gz") else bz2.open if suffix.endswith("bz2") else open)(
        path, "wb").write(content)
    genome = IndexedFasta(path)
    assert list(genome) == ["chr1", "empty", "chr2"]
    expected = "acGTNTGCAAT"
    for a in range(-15, 15):
        for b in range(-15, 15):
            for step in [1, 2, -1, -3]:
                assert genome["chr1"][a:b:step] == expected[a:b:step]
    assert genome["chr1"].upper()[2:8] == expected.upper()[2:8]
    assert genome["empty"][:] == ""
    if suffix == ".fa":
        with path.open() as stream:
            evidence = evidence_genome(stream)
        assert evidence["chr1"][-4:] == expected[-4:]
        with path.open() as stream:
            next(stream)
            assert list(evidence_genome(stream)) == ["empty", "chr2"]
    records = load_genome(path)
    assert str(records["chr1"].seq[1:5].reverse_complement()) == "NACg"


def test_unwrapped_fasta_is_indexed_in_bounded_blocks(tmp_path):
    path = tmp_path / "large.fa"
    sequence = "aCGTN" * 500000
    path.write_text(">chr\n" + sequence)
    genome = IndexedFasta(path)
    assert genome["chr"][1048570:1048595] == sequence[1048570:1048595]
    assert len(genome["chr"].runs) <= 3


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("upper", [False, True])
def test_lazy_windows_match_eager_encoding(tmp_path, strand, upper):
    Bio = pytest.importorskip("Bio.SeqIO")
    path = tmp_path / "genome.fa"
    path.write_text(">c1\n" + "acGTN" * 81 + "\n>c2\n" + "TGCa" * 93 + "\n")
    with path.open() as stream:
        eager = Bio.to_dict(Bio.parse(stream, "fasta"))
    args = dict(chunksize=128, overlap=0, upper_only=upper)
    old, new = GenomeSequences(genome=eager, **args), GenomeSequences(genome=load_genome(path), **args)
    for fasta in [old, new]:
        fasta.encode_sequences()
    options = dict(coords=True, strand=strand, flank_size=16, adapt_chunksize=True, parallel_factor=1)
    expected, coords, size = old.get_flat_chunks(**options)
    windows, actual_coords, actual_size = new.get_flat_chunks(**options)
    assert isinstance(windows, FastaWindows)
    assert actual_coords == coords and actual_size == size
    np.testing.assert_array_equal(np.asarray(windows), expected)
    np.testing.assert_array_equal(np.asarray(windows[:, 16:-16]), expected[:, 16:-16])
    np.testing.assert_array_equal(np.asarray(windows[::-1]), expected[::-1])
    np.testing.assert_array_equal(windows[-1], expected[-1])


def test_masking_stream_preserves_loci(tmp_path):
    path = tmp_path / "genome.fa"
    path.write_text(">chr\n" + "ACGT" * 600000 + "\n")
    with path.open() as stream:
        rows = iter_masked_fasta(stream, ["chr\t.\tlocus\t1048570\t1048590\n"], 0)
        assert next(rows) == ">chr\n"
        sequence = "".join(rows).replace("\n", "")
    assert sequence[1048569:1048590] == ("ACGT" * 600000)[1048569:1048590]
    assert sequence[:1048569] == "N" * 1048569
    assert sequence[1048590:] == "N" * (2400000 - 1048590)


def test_large_decoded_labels_spill_and_remain_readable():
    labels = decoded_array((65, 1024 * 1024), np.uint8)
    assert isinstance(labels, np.memmap)
    labels[2, 10:20] = 19
    release_decoded_pages(labels)
    assert np.all(labels[2, 10:20] == 19)
    assert labels[3, 0] == 0


def test_memory_budget_respects_nested_container_headroom(tmp_path):
    meminfo = tmp_path / "meminfo"
    meminfo.write_text("MemAvailable: 64000000 kB\n")
    membership = tmp_path / "cgroup"
    membership.write_text("0::/parent/job\n")
    root = tmp_path / "limits"
    for name, limit, used in [("", "max", 0), ("parent", 6000, 4000), ("parent/job", 5000, 1000)]:
        path = root / name
        path.mkdir(parents=True, exist_ok=True)
        (path / "memory.max").write_text(str(limit))
        (path / "memory.current").write_text(str(used))
    assert available_memory_bytes(meminfo, root, membership) == 2000
    assert workflow_memory_mb(1024, available=8 * 1024**3) == 1024
    assert workflow_memory_mb("auto", available=1024**3) == 819
    assert memory_request(2048, 4096)(None) == 2048
    assert memory_request(2048, SimpleNamespace(value=None))(None) == 2048
    with pytest.raises(ValueError, match="Job requests"):
        memory_request(4096, SimpleNamespace(value=2048))(None)
    with pytest.raises(ValueError, match="Job requests"):
        memory_request(4096, 2048)(None)
    for invalid in [0, -1, True, 1.5]:
        with pytest.raises(ValueError):
            workflow_memory_mb(invalid, available=1024**3)


def test_utr_budget_checked_before_copying_entire_chromosome(monkeypatch):
    pytest.importorskip("torch")
    from oriongeno.data_processing.utr_repair import repair_conflicts

    monkeypatch.setenv("ORIONGENO_UTR_REPAIR_MAX_BASES", "32")
    row = np.full(1000, 19, dtype=np.int8)
    labels = [row] * 10000
    coords = [["chr", "+", i * 1000 + 1, (i + 1) * 1000] for i in range(len(labels))]
    checks = [dict(sequence="chr", left_end=5000000, status="utr_context_conflict")]
    concatenate = np.concatenate
    def reject_copy(parts, *args, **kwargs):
        assert sum(np.asarray(part).size for part in parts) < 100000, "Copied an entire chromosome"
        return concatenate(parts, *args, **kwargs)
    monkeypatch.setattr(np, "concatenate", reject_copy)
    result = repair_conflicts(labels, coords, [], "+", checks, None)
    assert result[0]["status"] == "fallback_split"
    assert "budget" in result[0]["reason"]
