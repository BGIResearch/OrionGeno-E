import io
import math

from oriongeno.evidence_tools.gff_annotation_tools import filter_by_local_abundance_lines


def transcript_row(identifier, samples, tpm, class_code="u", protein="", locus="L1"):
    attributes = (
        f'transcript_id "{identifier}:{samples}:{tpm}"; gene_id "{locus}"; '
        f'class_code "{class_code}";'
    )
    if protein:
        attributes += f' cmp_ref "{protein}";'
    return f"chr\tStringTie\ttranscript\t1\t200\t.\t+\t.\t{attributes}\n"


def test_subunit_top_weight_retains_ties_and_filters_lower_models():
    for class_code, protein, top_tpm, lower_tpm, factor in (
        ("u", "", 0.5, 0.1, 0.5),
        ("j", "protein1", 0.1, 0.01, 3.0),
    ):
        messages = io.StringIO()
        lines = [
            transcript_row("MSTRG_top", 1, top_tpm, class_code, protein),
            transcript_row("STRG_tied", 1, top_tpm, class_code, protein),
            transcript_row("MSTRG_lower", 1, lower_tpm, class_code, protein),
        ]

        selected = filter_by_local_abundance_lines([], lines, messages)

        assert selected == [f"MSTRG_top:1:{top_tpm}\n", f"STRG_tied:1:{top_tpm}\n"]
        discarded = messages.getvalue().splitlines()
        assert len(discarded) == 1
        fields = discarded[0].split()
        assert fields[:2] == ["DISCARD", f"MSTRG_lower:1:{lower_tpm}"]
        assert math.isclose(float(fields[2]), factor * math.log(top_tpm + 1.0))
        assert math.isclose(float(fields[3]), factor * math.log(lower_tpm + 1.0))


def test_superunit_weights_preserve_existing_power_thresholds():
    for class_code, protein, samples, tpms, factor, power in (
        ("u", "", (5, 4, 3), (100.0, 30.0, 2.0), 0.5, 0.75),
        ("j", "protein1", (5, 2, 1), (10.0, 3.0, 1.0), 3.0, 0.5),
    ):
        messages = io.StringIO()
        lines = [
            transcript_row(identifier, sample_count, tpm, class_code, protein)
            for identifier, sample_count, tpm in zip(
                ("MSTRG_top", "MSTRG_middle", "MSTRG_lower"), samples, tpms
            )
        ]

        selected = filter_by_local_abundance_lines([], lines, messages)

        assert selected == [
            f"MSTRG_top:{samples[0]}:{tpms[0]}\n",
            f"MSTRG_middle:{samples[1]}:{tpms[1]}\n",
        ]
        discarded = messages.getvalue().split()
        assert discarded[:2] == ["DISCARD", f"MSTRG_lower:{samples[2]}:{tpms[2]}"]
        previous_threshold = (samples[0] * math.log(tpms[0] + 1.0) * factor) ** power
        assert math.isclose(float(discarded[2]), previous_threshold)


def test_zero_weight_behavior_is_preserved():
    messages = io.StringIO()
    lines = [transcript_row("MSTRG_zero", 1, 0.0), transcript_row("STRG_zero", 2, 0.0)]

    assert filter_by_local_abundance_lines([], lines, messages) == [
        "MSTRG_zero:1:0.0\n",
        "STRG_zero:2:0.0\n",
    ]
    assert messages.getvalue() == ""


def test_non_stringtie_sources_bypass_local_abundance_filter():
    messages = io.StringIO()

    assert filter_by_local_abundance_lines(
        [], [transcript_row("EST_transcript", 1, 0.0)], messages
    ) == ["EST_transcript:1:0.0\n"]
    assert messages.getvalue() == ""


def test_rna_and_protein_groups_remain_separate_at_same_locus():
    lines = [
        transcript_row("MSTRG_rna", 1, 0.5),
        transcript_row("MSTRG_protein", 10, 100.0, "=", "protein1"),
    ]

    assert filter_by_local_abundance_lines([], lines) == [
        "MSTRG_rna:1:0.5\n",
        "MSTRG_protein:10:100.0\n",
    ]
