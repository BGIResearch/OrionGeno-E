# Installation

Choose the smallest setup that covers your task. Run commands from the
repository root on Linux. If you have Git and Conda, get the code once.

```bash
git clone https://github.com/BGIResearch/OrionGeno-E.git
cd OrionGeno-E
```

| Task | Setup |
| --- | --- |
| Run the bundled example or reuse predictions with one short-read BAM | [CPU example environment](#cpu-example) |
| Combine two existing annotations with Original | [Python only](#two-file-merge) |
| Predict genes from a genome | [GPU environment](#environment) and a [prediction checkpoint](model-inputs.md) |

## CPU example

```bash
conda env create -f examples/bam_protein/environment.yml
conda activate oriongeno-demo
python examples/bam_protein/run_demo.py --cores 4
```

When the last line begins with `Demo completed`, [check the result](../examples/bam_protein/README.md#results).
Keep the checkout. The runner uses the code and data in it directly.
For raw reads, install the relevant aligner too, HISAT2 for short reads
and minimap2 for long reads.

## Two-file merge

Use a Python 3.10+ environment for the [standalone Original merge](../README.md#merge-existing-annotations).

```bash
python -m pip install .
python -m oriongeno evidence-merge --help
```

## Environment

Use this setup for sequence prediction on Linux x86-64 with an NVIDIA GPU.
The supplied files pair Python 3.10.18 and PyTorch 2.7.0+cu126 with
`causal-conv1d` 1.5.2 and `mamba-ssm` 2.2.5. Keep these versions together.

```bash
conda env create -f environment.min.yml
conda activate oriongeno
python -m pip install --no-cache-dir --no-deps -r requirements.native-cu126.txt
python -m pip install .
```

You can use `mamba env create` in place of `conda env create`. The environment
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
diamond version
samtools --version
```

CUDA availability should be `True` on the allocated prediction device. Run the
workflow dry run in the [workflow guide](../workflow/README.md#configure-and-launch) after setting your input paths.

## Optional assessment dependency

BUSCO is needed only for the [BUSCO utility](assessment.md):

```bash
conda install -n oriongeno -c conda-forge -c bioconda busco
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
