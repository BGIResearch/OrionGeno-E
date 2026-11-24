"""Protein predictors survive unrelated feature changes and reject stale caches."""

import json
from pathlib import Path

import pytest

from oriongeno.merge_features import protein
from test_merge_feature_preparation import fixture_inputs


@pytest.fixture
def fake_tools(tmp_path, monkeypatch):
    executable = tmp_path / "tool"
    executable.write_text("version one")
    monkeypatch.setattr(protein.shutil, "which", lambda name: str(executable))
    calls = []

    def execute(command, log):
        calls.append(command[0:2])
        if command[0] == "gffread":
            Path(command[-1]).write_text(">t\nMK*\n")
        elif command[1] == "blastp":
            Path(command[command.index("--out") + 1]).write_text("")
    monkeypatch.setattr(protein, "execute", execute)
    return calls, executable


@pytest.mark.parametrize("change", ["query", "genome", "proteins", "tool", "corruption"])
def test_protein_cache_reuses_results_and_invalidates_changed_dependencies(tmp_path, fake_tools, change):
    config = fixture_inputs(tmp_path)
    calls, executable = fake_tools
    directory = tmp_path / "protein"
    args = [config["oriongeno"], config["genome"], config["proteins"], directory, 1]
    expected = protein.extract_protein(*args)
    assert len(calls) == 3
    assert protein.extract_protein(*args) == expected
    assert len(calls) == 3
    cache = directory / "protein_features.json"
    if change == "corruption":
        saved = json.loads(cache.read_text())
        saved["rows"]["t"]["translated_aa_length"] = 999
        cache.write_text(json.dumps(saved))
    else:
        path = executable if change == "tool" else Path(args[["query", "genome", "proteins"].index(change)])
        path.write_text(path.read_text() + "\n")
    assert protein.extract_protein(*args) == expected
    assert len(calls) == 6


def test_failed_search_keeps_cache_unpublished_and_retries(tmp_path, fake_tools, monkeypatch):
    config = fixture_inputs(tmp_path)
    args = [config["oriongeno"], config["genome"], config["proteins"], tmp_path / "protein", 1]
    execute = protein.execute

    def fail(command, log):
        if command[:2] == ["diamond", "blastp"]:
            raise RuntimeError("search failed")
        execute(command, log)
    monkeypatch.setattr(protein, "execute", fail)
    with pytest.raises(RuntimeError, match="search failed"):
        protein.extract_protein(*args)
    assert not (args[3] / "protein_features.json").exists()
    monkeypatch.setattr(protein, "execute", execute)
    assert protein.extract_protein(*args)["t"]["translated_aa_length"] == 2
