"""Resume failed inference without stale inputs, partial arrays, or changed output."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from oriongeno.inference_runtime import predict_with_memory_backoff
from oriongeno.prediction_checkpoint import PredictionCheckpoint


def model_files(tmp_path):
    model = tmp_path / "model"
    model.mkdir(exist_ok=True)
    (model / "config.json").write_text("{}")
    (model / "model.safetensors").write_bytes(b"fixed test weights")
    return model


def checkpoint(tmp_path, model=None, parameters=None):
    return PredictionCheckpoint(tmp_path / "work", model or model_files(tmp_path),
                                parameters or {"length": 8})


def decode(chunks, **kwargs):
    return {"gene": chunks[:, :, 0].astype(np.int16),
            "repeat": (chunks[:, :, 0] % 2).astype(np.int8)}


def test_resume_only_computes_unfinished_or_changed_windows(tmp_path):
    model = model_files(tmp_path)
    chunks = np.arange(80, dtype=np.uint8).reshape(2, 8, 5)
    later = chunks + 1
    first = SimpleNamespace(window_checkpoint=checkpoint(tmp_path, model),
                            get_prediction_outputs=decode)
    expected = predict_with_memory_backoff(first, chunks, output_repeat=True)

    def fail(*args, **kwargs):
        raise RuntimeError("worker stopped")
    first.get_prediction_outputs = fail
    with pytest.raises(RuntimeError, match="worker stopped"):
        predict_with_memory_backoff(first, later, output_repeat=True)
    calls = []

    def count(data, **kwargs):
        calls.append(data.copy())
        return decode(data, **kwargs)
    resumed = SimpleNamespace(window_checkpoint=checkpoint(tmp_path, model),
                              get_prediction_outputs=count)
    actual = predict_with_memory_backoff(resumed, chunks, output_repeat=True)
    assert not calls
    for head in expected:
        np.testing.assert_array_equal(actual[head], expected[head])
    predict_with_memory_backoff(resumed, later, output_repeat=True)
    assert len(calls) == 1
    predict_with_memory_backoff(resumed, later, output_repeat=True)
    assert len(calls) == 1
    changed = later.copy()
    changed[0, 0, 0] += 1
    predict_with_memory_backoff(resumed, changed, output_repeat=True)
    assert len(calls) == 2


@pytest.mark.parametrize("change", ["model", "parameters", "environment"])
def test_model_settings_and_environment_changes_invalidate_windows(tmp_path, monkeypatch, change):
    model = model_files(tmp_path)
    first = checkpoint(tmp_path, model)
    chunks = np.zeros((1, 8, 5), dtype=np.uint8)
    key, _ = first.load(chunks, {"output_repeat": True})
    first.save(key, decode(chunks))
    params = {"length": 8}
    if change == "model":
        (model / "model.safetensors").write_bytes(b"new test weights")
    elif change == "parameters":
        params["length"] = 16
    else:
        monkeypatch.setenv("ORIONGENO_HMM_CPU_VITERBI", "changed")
    second = checkpoint(tmp_path, model, params)
    assert second.directory != first.directory
    assert second.load(chunks, {"output_repeat": True})[1] is None


@pytest.mark.parametrize("corruption", ["truncated", "shape", "object"])
def test_invalid_window_cache_is_ignored_without_unpickling(tmp_path, corruption):
    cache = checkpoint(tmp_path)
    chunks = np.zeros((1, 8, 5), dtype=np.uint8)
    key, _ = cache.load(chunks, {})
    path = cache.directory / (key + ".npz")
    if corruption == "truncated":
        path.write_bytes(b"PK partial checkpoint")
    else:
        values = np.zeros((2, 8), dtype=np.int16) if corruption == "shape" else np.array([object()], dtype=object)
        np.savez(path, gene=values)
    assert cache.load(chunks, {})[1] is None


def test_failed_checkpoint_write_leaves_no_reusable_file(tmp_path, monkeypatch):
    cache = checkpoint(tmp_path)

    def fail(handle, **arrays):
        handle.write(b"partial")
        raise OSError("disk full")
    monkeypatch.setattr(np, "savez_compressed", fail)
    with pytest.raises(OSError, match="disk full"):
        cache.save("window", {"gene": np.zeros((1, 8), dtype=np.int8)})
    assert list(cache.directory.iterdir()) == []


def test_resumed_runner_matches_uninterrupted_gene_repeat_and_audit_outputs(tmp_path, monkeypatch):
    pytest.importorskip("torch")
    from oriongeno import prediction_runner as runner
    from oriongeno.prediction_annotator import PredictionAnnotator

    model = model_files(tmp_path)
    genome = tmp_path / "genome.fa"
    gene = "ATG" + "CAA" * 48 + "TAA"
    genome.write_text("".join(f">chr{i}\n" + base * 64 + gene + base * 298 + "\n"
                              for i, base in enumerate("CGA", 1)))
    monkeypatch.setenv("ORIONGENO_SEQUENCE_GROUP_SIZE", "1024")
    monkeypatch.setenv("ORIONGENO_MAX_CHUNKS_PER_INFERENCE_GROUP", "2")
    monkeypatch.setattr(PredictionAnnotator, "load_model", lambda *a, **kw: None)
    state = {"calls": 0, "fail_at": None}

    def predict(self, chunks, **kwargs):
        state["calls"] += 1
        if state["calls"] == state["fail_at"]:
            raise RuntimeError("interrupted inference")
        labels = np.zeros(chunks.shape[:2], dtype=np.int16)
        labels[:, 80:230] = [7, 5, 6] + [4, 5, 6] * 48 + [4, 5, 14]
        return {"gene": labels, "repeat": (labels != 0).astype(np.int8)}
    monkeypatch.setattr(PredictionAnnotator, "get_prediction_outputs", predict)
    args = runner.build_predict_parser().parse_args([
        "--genome", str(genome), "--checkpoint", str(model), "--output", str(tmp_path / "baseline.gff3"),
        "--length", "512", "--flank", "16", "--hmm-parallel-factor", "1",
        "--batch-size", "1", "--output-repeat", "true", "--gene-filter-mode", "none",
    ])
    runner.run_prediction(args)
    total_calls = state["calls"]
    assert total_calls >= 3
    assert "\ttranscript\t" in Path(args.out).read_text() or "\tmRNA\t" in Path(args.out).read_text()
    args.out = str(tmp_path / "resumed.gff3")
    work = tmp_path / "resume"
    session = {"checkpoint_dir": str(work), "checkpoint_devices": []}
    state.update(calls=0, fail_at=2)
    with pytest.raises(RuntimeError, match="interrupted inference"):
        runner.run_prediction(args, session=session.copy())
    assert len(list(work.rglob("*.npz"))) == 1
    state.update(calls=0, fail_at=None)
    runner.run_prediction(args, session=session.copy())
    assert state["calls"] == total_calls - 1
    for suffix in (".gff3", ".repeat.gff3", ".gff3.hmm_boundaries.jsonl", ".gff3.utr_repairs.jsonl"):
        assert (tmp_path / ("resumed" + suffix)).read_bytes() == (tmp_path / ("baseline" + suffix)).read_bytes()


def test_checkpoint_cannot_be_relabelled_as_another_window(tmp_path):
    cache = checkpoint(tmp_path)
    chunks = np.zeros((1, 8, 5), dtype=np.uint8)
    first, _ = cache.load(chunks, {"output_repeat": True})
    cache.save(first, decode(chunks))
    second, _ = cache.load(chunks + 1, {"output_repeat": True})
    (cache.directory / (second + ".npz")).write_bytes((cache.directory / (first + ".npz")).read_bytes())
    assert cache.load(chunks + 1, {"output_repeat": True})[1] is None
