# Installation

Run installation commands from the repository root. The full workflow uses Linux
x86-64 and an NVIDIA GPU for sequence prediction. Merging existing annotations
does not require GPU inference.

## Environment

The supplied dependency files specify Python 3.10.18, PyTorch 2.7.0+cu126,
`causal-conv1d` 1.5.2, and `mamba-ssm` 2.2.5. The native wheels target the exact
Python/PyTorch/CUDA/ABI combination in those files.

```bash
mamba env create -f environment.min.yml
conda activate oriongeno
python -m pip install --no-cache-dir --no-deps -r requirements.native-cu126.txt
python -m pip install .
```

`conda env create -f environment.min.yml` is an alternative to Mamba. The environment
includes HISAT2, minimap2, miniprot, SAMtools, StringTie, gffcompare, gffread,
DIAMOND, BLAST, SNAP, TransDecoder, and Snakemake. SNAP integration is disabled by
default.

Retain the source checkout to use `workflow/` and `tools/`; package installation
provides the `oriongeno` console command. Commands can also be run as
`python -m oriongeno` from the checkout.

The supplied Conda environment includes the learned-merge dependency. To add it
to an existing package-only installation:

```bash
python -m pip install '.[merge]'
```

This pins scikit-learn to 1.7.2 for the supported fitted model bundles.
See [model inputs](model-inputs.md) for assets supplied separately.

## Check the runtime

```bash
python -m oriongeno --version
python -c "import torch; print(torch.__version__, torch.cuda.is_available())"
python -c "import transformers, mamba_ssm, causal_conv1d; print('imports_ok')"
snakemake --version
diamond --version
samtools --version
```

CUDA availability should be `True` on the allocated prediction device. Run the
workflow dry run in the [quick start](../README.md) after setting your input paths.

## Optional assessment dependency

BUSCO is needed only for the [BUSCO utility](assessment.md):

```bash
mamba install -n oriongeno -c conda-forge -c bioconda busco
```

Supply a downloaded lineage dataset for its offline mode.

## Optional CPU decoding

The CPU HMM decoder requires Numba, which is absent from the supplied runtime
dependency files. To enable the backend used by the CPU regression environment:

```bash
python -m pip install numba==0.65.1
```

Without a working Numba backend, HMM decoding falls back to the GPU. Sequence
model inference still requires an NVIDIA GPU. `ORIONGENO_HMM_CPU_VITERBI=0`
explicitly selects GPU HMM decoding even when Numba is installed.

## Troubleshooting

| Symptom | Action |
| --- | --- |
| Python or a tool resolves to a different environment | Activate `oriongeno` and check `which python` and the tool path. |
| CUDA is unavailable | Check the NVIDIA driver, assigned GPUs, and `CUDA_VISIBLE_DEVICES`. |
| A native extension reports an undefined symbol | Install wheels matching Python, PyTorch, CUDA, and the C++ ABI. |
| No wheel matches the host | Use a compatible environment or prepare matching native extensions. |
| Snakemake cannot find a tool | Check the active `PATH` and the workflow's `env_prefix`. |
| Temporary storage is full | Set `TMPDIR` to a writable directory with sufficient capacity. |

Changing PyTorch or Python requires corresponding native extensions.
