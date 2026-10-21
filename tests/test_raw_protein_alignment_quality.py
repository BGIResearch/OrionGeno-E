import copy

import pytest

from oriongeno.evidence_tools.gff_annotation_tools import (
    iter_raw_protein_alignment_quality,
)
from oriongeno.evidence_tools.protein_evidence.loading import (
    load_protein_cds_into_state,
    load_raw_protein_alignment_quality,
)
from oriongeno.evidence_tools.protein_evidence.models import CombineState


def raw_alignment(
    *, target="XP_123.2", seqid="chr1", strand="+", identity="0.95",
    query_length=100, query_start=0, query_end=100, frameshifts="0", stops="0",
    include_paf=True, paf_target=None, paf_seqid=None, paf_strand=None,
    coords=((101, 249), (301, 451)), phases=("0", "1"), extra="",
):
    lines = []
    if include_paf:
        tags = []
        if frameshifts is not None:
            tags.append(f"fs:i:{frameshifts}")
        if stops is not None:
            tags.append(f"st:i:{stops}")
        lines.append("\t".join([
            "##PAF", paf_target or target, str(query_length), str(query_start),
            str(query_end), paf_strand or strand, paf_seqid or seqid, "1000",
            str(coords[0][0] - 1), str(coords[-1][1]), "280", "300", "0",
            *tags,
        ]) + "\n")
    lines.append(f"{seqid}\tminiprot\tmRNA\t{coords[0][0]}\t{coords[-1][1]}\t.\t{strand}\t.\tID=MP1;Rank=1;Identity={identity};Positive=0.99;Target={target} {query_start + 1} {query_end}{extra}\n")
    lines.extend(f"{seqid}\tminiprot\tCDS\t{start}\t{end}\t.\t{strand}\t{phase}\tParent=MP1\n" for (start, end), phase in zip(coords, phases))
    return lines


def catalog_state(
    *, target="XP_123.2", seqid="chr1", strand="+",
    coords=((101, 249), (301, 451)), phases=("0", "1"), protein_id=None,
):
    state = CombineState()
    protein_id = protein_id or f"{target}:{seqid}:276"
    lines = [f"{seqid}\tminiprot\tgene\t{coords[0][0]}\t{coords[-1][1]}\t.\t{strand}\t.\tID={protein_id}\n"]
    lines.extend(f"{seqid}\tminiprot\tCDS\t{start}\t{end}\t.\t{strand}\t{phase}\tParent={protein_id}\n" for (start, end), phase in zip(coords, phases))
    load_protein_cds_into_state(lines, state)
    return state, protein_id


def test_raw_paf_recovers_explicit_zero_quality_without_mutating_catalog():
    state, protein_id = catalog_state()
    original = copy.deepcopy((state.protein, state.protein_cds, state.protein_start, state.protein_end))
    load_raw_protein_alignment_quality(raw_alignment(), state, source="alignment.raw.gff")
    quality = state.protein_alignment_quality[protein_id]
    assert quality["quality_status"] == "strong"
    assert quality["eligibility"] == "eligible"
    assert quality["conservative_identity"] == 0.95
    assert quality["query_coverage"] == 1.0
    assert quality["frameshifts"] == quality["stops"] == 0
    assert quality["raw_identity"] == 0.95
    assert quality["raw_positive"] == 0.99
    assert quality["source"] == "alignment.raw.gff"
    assert quality["provenance"][0]["raw_alignment_id"] == "MP1"
    assert quality["match_status"] == "exact_target_seqid_strand_cds_chain"
    assert original == (state.protein, state.protein_cds, state.protein_start, state.protein_end)


@pytest.mark.parametrize(
    ("changes", "status"),
    [
        ({"identity": "0.79"}, "weak"),
        ({"query_end": 79}, "weak"),
        ({"frameshifts": "1"}, "defective"),
        ({"stops": "1"}, "defective"),
        ({"frameshifts": None}, "unknown"),
        ({"stops": None}, "unknown"),
        ({"identity": "nan"}, "unknown"),
        ({"include_paf": False}, "unknown"),
    ],
)
def test_missing_weak_and_defective_are_distinct(changes, status):
    result = next(iter_raw_protein_alignment_quality(raw_alignment(**changes)))
    assert result.metadata["quality_status"] == status
    if not changes.get("include_paf", True):
        assert result.metadata["frameshifts"] is None
        assert result.metadata["stops"] is None
        assert result.metadata["query_coverage"] is None


@pytest.mark.parametrize(
    "changes", [{"paf_target": "XP_123.1"}, {"paf_seqid": "chr2"}, {"paf_strand": "-"}]
)
def test_wrong_paf_never_supplies_coverage_or_zero_flags(changes):
    result = next(iter_raw_protein_alignment_quality(raw_alignment(**changes)))
    assert result.metadata["quality_status"] == "unknown"
    assert result.metadata["paf_status"] == "mismatch"
    assert result.metadata["query_coverage"] is None
    assert result.metadata["frameshifts"] is None
    assert result.metadata["stops"] is None


@pytest.mark.parametrize(
    "changes",
    [
        {"target": "XP_123.1"}, {"seqid": "chr2"}, {"strand": "-"},
        {"coords": ((101, 248), (301, 451))},
        {"coords": ((101, 451),), "phases": ("0",)},
    ],
)
def test_raw_quality_requires_exact_target_locus_strand_and_complete_chain(changes):
    state, _protein_id = catalog_state()
    load_raw_protein_alignment_quality(raw_alignment(**changes), state)
    assert state.protein_alignment_quality == {}


def test_same_accession_other_locus_cannot_lend_quality():
    state, protein_id = catalog_state()
    second = raw_alignment(coords=((501, 649), (701, 851)))
    load_raw_protein_alignment_quality(second, state)
    assert protein_id not in state.protein_alignment_quality


def test_raw_phase_normalization_is_recorded_not_mistaken_for_different_locus():
    state, protein_id = catalog_state(phases=("0", "2"))
    load_raw_protein_alignment_quality(raw_alignment(), state)
    quality = state.protein_alignment_quality[protein_id]
    assert quality["quality_status"] == "strong"
    assert quality["raw_cds_phases"] == ("0", "1")
    assert quality["catalog_cds_phases"] == ("0", "2")


def test_conflicting_duplicate_quality_is_not_optimistically_selected():
    state, protein_id = catalog_state()
    load_raw_protein_alignment_quality(raw_alignment(), state, source="first")
    load_raw_protein_alignment_quality(raw_alignment(identity="0.5"), state, source="second")
    quality = state.protein_alignment_quality[protein_id]
    assert quality["quality_status"] == "unknown"
    assert quality["conservative_identity"] is None
    assert quality["match_status"] == "conflicting_raw_quality"
    assert len(quality["provenance"]) == 2
    assert len(quality["raw_quality_alternatives"]) == 2
    load_raw_protein_alignment_quality(raw_alignment(frameshifts="1"), state, source="third")
    assert state.protein_alignment_quality[protein_id]["quality_status"] == "defective"


def test_multiple_streamed_alignments_do_not_share_previous_paf():
    records = list(iter_raw_protein_alignment_quality(raw_alignment() + raw_alignment(include_paf=False, target="XP_second")))
    assert len(records) == 2
    assert records[0].metadata["quality_status"] == "strong"
    assert records[1].metadata["quality_status"] == "unknown"
    assert records[1].metadata["paf_status"] == "absent"


def test_negative_strand_terminal_stop_offset_is_allowed_but_not_counted_internal():
    lines = raw_alignment(strand="-")
    lines[1] = lines[1].replace("mRNA\t101", "mRNA\t98")
    lines.append("chr1\tminiprot\tstop_codon\t98\t100\t.\t-\t0\tParent=MP1\n")
    result = next(iter_raw_protein_alignment_quality(lines))
    assert result.metadata["quality_status"] == "strong"
    assert result.metadata["stops"] == 0


def test_explicit_raw_defect_does_not_need_paf_and_wins_over_paf_zero():
    for include_paf in (True, False):
        result = next(iter_raw_protein_alignment_quality(raw_alignment(include_paf=include_paf, extra=";Frameshift=2")))
        assert result.metadata["quality_status"] == "defective"
        assert result.metadata["frameshifts"] == 2


def test_malformed_raw_child_cannot_turn_full_chain_into_matching_subchain():
    lines = raw_alignment()
    lines[-1] = lines[-1].replace("chr1", "chr2")
    state, _protein_id = catalog_state(coords=((101, 249),), phases=("0",))
    load_raw_protein_alignment_quality(lines, state)
    assert state.protein_alignment_quality == {}


def test_identical_duplicate_records_keep_eligible_quality_and_both_sources():
    state, protein_id = catalog_state()
    for source in ("first", "second"):
        load_raw_protein_alignment_quality(raw_alignment(), state, source=source)
    quality = state.protein_alignment_quality[protein_id]
    assert quality["quality_status"] == "strong"
    assert [item["source"] for item in quality["provenance"]] == ["first", "second"]


def test_raw_conflict_recomputes_defect_axis_and_invalidates_layer_cache():
    state, protein_id = catalog_state()
    load_raw_protein_alignment_quality(raw_alignment(frameshifts="1"), state)
    state.protein_alignment_layers[protein_id] = {"defect_status": "clear"}
    load_raw_protein_alignment_quality(raw_alignment(frameshifts="0"), state)
    quality = state.protein_alignment_quality[protein_id]
    assert quality["frameshifts"] == 1
    assert quality["quality_status"] == quality["defect_status"] == "defective"
    assert quality["global_quality_status"] == "unknown"
    assert protein_id not in state.protein_alignment_layers
