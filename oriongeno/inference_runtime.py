"""Conservative CPU defaults and optional cuDNN policy for CLI inference."""
import logging
import os


def decoded_array(shape, dtype):
    """Spill large label canvases to an anonymous temporary file."""
    import tempfile
    import shutil
    import numpy as np

    size = int(np.prod(shape)) * np.dtype(dtype).itemsize
    if size <= 64 * 1024**2:
        return np.zeros(shape, dtype=dtype)
    if shutil.disk_usage(tempfile.gettempdir()).free < size + 64 * 1024**2:
        raise OSError("Insufficient temporary disk space for decoded windows; set TMPDIR to a larger disk")
    with tempfile.TemporaryFile() as handle:
        if hasattr(os, "posix_fallocate"):
            os.posix_fallocate(handle.fileno(), 0, size)
        else:
            block = bytes(min(size, 1024**2))
            remaining = size
            while remaining:
                count = min(len(block), remaining)
                handle.write(block[:count])
                remaining -= count
        return np.memmap(handle, mode="w+", shape=shape, dtype=dtype)


def release_decoded_pages(array):
    import mmap
    import numpy as np

    if isinstance(array, np.memmap):
        array.flush()
        if hasattr(array._mmap, "madvise") and hasattr(mmap, "MADV_DONTNEED"):
            array._mmap.madvise(mmap.MADV_DONTNEED)


def predict_with_memory_backoff(predictor, chunks, **kwargs):
    """Retry a complete window group when forward/HMM overlap exhausts VRAM.

    This supplements the model's forward-batch and HMM's internal OOM retries.
    The smaller decode group persists for later work on this predictor.
    """
    import gc
    import sys

    kwargs.setdefault("save", False)
    checkpoint = getattr(predictor, "window_checkpoint", None)
    if checkpoint is not None:
        key, cached = checkpoint.load(chunks, kwargs)
        if cached is not None:
            return cached
    while True:
        try:
            result = predictor.get_prediction_outputs(chunks, **kwargs)
            if checkpoint is not None:
                checkpoint.save(key, result)
            return result
        except Exception as error:
            # Only a predictor using PyTorch can raise its CUDA OOM. Resolve
            # that already-loaded backend after failure so NumPy-only callers
            # do not acquire a PyTorch dependency just by using this wrapper.
            torch = sys.modules.get("torch")
            if torch is None or not isinstance(error, torch.cuda.OutOfMemoryError):
                raise
            span = predictor.hmm_decode_batch
            if not predictor.hmm or span <= 1:
                raise
            predictor.hmm_decode_batch = max(1, span // 2)
            predictor.sequence_predictions = None
            logging.warning("GPU inference hit CUDA OOM; retrying with HMM decode batch=%d",
                            predictor.hmm_decode_batch)
        # Leave the exception scope first so its traceback releases tensors.
        gc.collect()
        torch.cuda.empty_cache()


def configure_inference_backend():
    """Optionally select deterministic cuDNN convolution algorithms.

    An unset ORIONGENO_DETERMINISTIC_CUDNN retains the caller's backend policy.
    This controls cuDNN, not every third-party CUDA operator or GPU architecture.
    """
    requested = os.environ.get("ORIONGENO_DETERMINISTIC_CUDNN")
    if requested is None:
        return
    import torch

    enabled = requested.lower() not in {
        "0", "false", "no", "off",
    }
    torch.backends.cudnn.benchmark = False
    torch.backends.cudnn.deterministic = enabled
    logging.info("Inference cuDNN deterministic=%s", enabled)


def configure_inference_threads():
    import torch

    available = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 1)
    requested = os.environ.get("ORIONGENO_TORCH_THREADS")
    if requested is not None:
        torch.set_num_threads(max(1, int(requested)))
    elif not any(os.environ.get(key) for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS")):
        torch.set_num_threads(min(2, available))
    # Numba masks are thread-local. The pipeline worker installs this mask too.
    try:
        import numba
    except ImportError:
        logging.info("Inference CPU threads: torch=%d; Numba unavailable", torch.get_num_threads())
        return
    requested = os.environ.get("ORIONGENO_NUMBA_THREADS", os.environ.get("NUMBA_NUM_THREADS"))
    count = int(requested) if requested is not None else min(4, available)
    numba.set_num_threads(max(1, min(count, numba.config.NUMBA_NUM_THREADS)))
    logging.info("Inference CPU threads: torch=%d numba=%d", torch.get_num_threads(), numba.get_num_threads())
