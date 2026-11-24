"""Atomic decoded-window checkpoints; cached arrays never deserialize Python objects."""

import hashlib
from importlib.metadata import PackageNotFoundError, version
import json
import logging
import os
from pathlib import Path
import tempfile
from zipfile import BadZipFile
from zlib import error as ZlibError

import numpy as np


def checkpoint_inputs(checkpoint):
    """Track inference assets, including indexed shards, without training state."""
    root = Path(checkpoint)
    files = {root / "config.json"}
    # from_pretrained prefers safetensors when both formats are available.
    for name in ("model.safetensors", "model.safetensors.index.json",
                 "pytorch_model.bin", "pytorch_model.bin.index.json"):
        candidate = root / name
        if candidate.is_file():
            files.add(candidate)
            if name.endswith(".index.json"):
                index = json.loads(candidate.read_text(encoding="utf-8"))
                files.update(root / name for name in index["weight_map"].values())
            break
    else:
        # Expose a concrete missing input to Snakemake instead of a directory.
        files.add(root / "model.safetensors")
    return sorted(str(path) for path in files)


class PredictionCheckpoint:
    def __init__(self, directory, checkpoint, parameters):
        from .merge.provenance import _sha256_file

        package = Path(__file__).resolve().parent
        code = [package / name for name in (
            "prediction_checkpoint.py", "prediction_runner.py", "prediction_annotator.py",
            "window_pool.py", "window_layout.py", "inference_runtime.py", "cli_config.py",
            "multi_predict.py", "constants.py", "genome_annotation.py", "gff_outputs.py",
            "prediction_format.py", "cds_conventions.py", "annotation_io.py", "fasta_io.py", "indexed_fasta.py",
        )]
        for folder in ("data_processing", "hmm_layer", "model_packages/orion_geno"):
            code.extend((package / folder).rglob("*.py"))
        assets = [package / "model_packages/species_embeddings_pca_formatted_numpy_float32.pkl"]
        libraries = {}
        for name in ("numpy", "torch", "numba", "transformers", "mamba-ssm", "causal-conv1d", "safetensors"):
            try:
                libraries[name] = version(name)
            except PackageNotFoundError:
                libraries[name] = None
        identity = {
            "parameters": parameters,
            "model": {str(Path(path).relative_to(checkpoint)): _sha256_file(path)
                      for path in checkpoint_inputs(checkpoint)},
            "code": {str(path.relative_to(package)): _sha256_file(path) for path in sorted(code)},
            "assets": {path.name: _sha256_file(path) for path in assets if path.is_file()},
            "libraries": libraries,
            "environment": {key: value for key, value in os.environ.items()
                            if key.startswith("ORIONGENO_") or key in (
                                "CUDA_VISIBLE_DEVICES", "NUMBA_NUM_THREADS", "OMP_NUM_THREADS",
                                "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "CUBLAS_WORKSPACE_CONFIG")},
        }
        serialized = json.dumps(identity, sort_keys=True)
        self.directory = Path(directory) / hashlib.sha256(serialized.encode()).hexdigest()
        self.directory.mkdir(parents=True, exist_ok=True)

    def load(self, chunks, options):
        data = np.ascontiguousarray(chunks)
        digest = hashlib.sha256(json.dumps(
            {"identity": self.directory.name, "shape": data.shape, "dtype": data.dtype.str,
             "options": options}, sort_keys=True
        ).encode())
        digest.update(memoryview(data).cast("B"))
        key = digest.hexdigest()
        path = self.directory / (key + ".npz")
        try:
            with np.load(path, allow_pickle=False) as saved:
                if saved["key"].item() != key:
                    raise ValueError("Decoded-window identity does not match")
                outputs = {name: saved[name] for name in saved.files if name != "key"}
            heads = ({"gene"} if options.get("output_gene", True) else set()) | (
                {"repeat"} if options.get("output_repeat", False) else set())
            if set(outputs) != heads or any(
                value.shape != data.shape[:2] or value.dtype.kind not in "iub"
                for value in outputs.values()
            ):
                raise ValueError("Invalid decoded-window shape or label type")
            logging.info("Reusing decoded windows: %s", key)
            return key, outputs
        except FileNotFoundError:
            pass
        except (OSError, ValueError, EOFError, KeyError, BadZipFile, ZlibError):
            logging.warning("Ignoring an incomplete or invalid window checkpoint: %s", path)
        return key, None

    def save(self, key, outputs):
        arrays = {name: value.detach().cpu().numpy() if hasattr(value, "detach") else np.asarray(value)
                  for name, value in outputs.items()}
        temporary = None
        try:
            with tempfile.NamedTemporaryFile(dir=self.directory, suffix=".npz.tmp", delete=False) as handle:
                temporary = Path(handle.name)
                np.savez_compressed(handle, key=np.asarray(key), **arrays)
            os.replace(temporary, self.directory / (key + ".npz"))
        finally:
            if temporary is not None:
                temporary.unlink(missing_ok=True)
