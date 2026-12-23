# 第一次用 OrionGeno-E

OrionGeno-E 帮你找出基因在基因组上的位置、每个基因有哪些转录本，以及哪些区段可以编码蛋白质。最终的 **GFF 文件**是一张用制表符分隔的表，可以用文本编辑器查看，也可以和基因组一起载入基因组浏览器。

如果给 RNA 文库加上[组织标签](tissue-annotation.md)，GFF 也会在对应的转录本上标出支持它的组织。

**第一次用，先跑示例。** 已经有数据的话，按手里的文件选一条路线就行。

| 你手里的文件 | 从哪里开始 |
| --- | --- |
| 暂时没有数据，也没有 GPU | [跑自带示例](#跑自带示例) |
| 基因组、已有的 OrionGeno 预测、一个短读长 RNA 比对文件、近缘物种蛋白 | [换成自己的 BAM](#换成自己的-bam) |
| 基因组、多个 RNA 样本、蛋白，以及模型权重或已有预测 | [用自己的多个样本](#用自己的多个样本) |
| 同一套基因组的 OrionGeno 注释和证据注释 | [直接合并两份注释](#直接合并两份注释) |
| 已经跑完，想看组织信息 | [读懂结果](#读懂结果) |

## 跑自带示例

在有 Git 和 Conda 的 Linux 终端中操作。选择一个路径不含空格的目录。下面的命令会下载仓库、创建独立环境，并用 4 个 CPU 核心给一小段拟南芥基因组做注释。示例里已经有预测结果，无需 GPU 和模型权重。

```bash
git clone https://github.com/BGIResearch/OrionGeno-E.git
cd OrionGeno-E
conda env create -f examples/bam_protein/environment.yml
conda activate oriongeno-demo
python examples/bam_protein/run_demo.py --cores 4
```

看到 **`Demo completed`** 和文件路径就表示运行成功。继续在同一窗口里数一数基因。

```bash
gff=outputs/bam_protein_demo/results/oriongeno_evidence.merged.gff
awk -F '\t' '$3=="gene" {n++} END {print n+0,"genes"}' "$gff"
```

结果应大于 0。这里按第 3 列的 `gene` 行计数，一个基因可能有多条转录本，整份文件的行数会大得多。示例默认没有组织标签，只生成一份最终 GFF。

重新打开终端时，回到 `OrionGeno-E` 目录，运行 `conda activate oriongeno-demo` 即可。已经建好的环境可以重复使用。

<details>
<summary>再试一次，看看带组织名的两份 GFF</summary>

沿用刚才的环境和数据。下面的命令使用单独的 `outputs/tissue_demo` 目录，在示例清单中把唯一的文库标为 `demo`。这是练习用的名字，不代表样本的真实组织。

```bash
python examples/bam_protein/run_demo.py --prepare-only --output outputs/tissue_demo
printf '%s bam demo\n' "$PWD/examples/bam_protein/inputs/rnaseq.bam" > outputs/tissue_demo/rnaseq.list
snakemake -s workflow/Snakefile --configfile outputs/tissue_demo/config.json --cores 4
```

运行完成后，从每份 GFF 里找出一条带标签的转录本。

```bash
for gff in outputs/tissue_demo/results/oriongeno_evidence.merged*.gff; do
    echo "$gff"
    awk -F '\t' '$9 ~ /tissue_support=/ {print $3, $9; exit}' "$gff"
done
```

两份文件都应出现 `tissue=demo;tissue_support=1/1`。因为这里只有一个文库，两种筛选会从相同的转录本集合开始。多组织样本才更容易看到两份结果的差异。

</details>

## 换成自己的 BAM

如果已有短读长 RNA 比对结果，可以沿用示例环境。把下面的四个 `/data/` 路径换成真实文件的绝对路径。基因组、BAM 和预测必须来自同一版组装，染色体名称也要一致。

```bash
python examples/bam_protein/run_demo.py \
  --genome /data/genome.fna \
  --bam /data/reads.bam \
  --proteins /data/proteins.faa \
  --oriongeno-gff /data/oriongeno.gff3 \
  --output outputs/my_run --cores 4
```

去 `outputs/my_run/results/` 找最终 GFF。换物种、换输入或变更运行设置时，请给 `--output` 起一个新名字。要加组织标签或使用多个文库，请走下面的流程。

## 用自己的多个样本

### 1. 确认预测来源

- **从基因组开始预测**需要 NVIDIA GPU 和 OrionGeno 的 `checkpoint` 目录，里面有模型配置和权重。先按[安装说明](installation.md#environment)建立完整环境，再[按物种组下载 OrionGeno v1.0.2 预测权重](model-inputs.md#download-a-checkpoint)。
- **已有 OrionGeno 的 GFF**可以跳过预测，见下方配置替换方法。使用原始短读长数据还需要 HISAT2，长读长数据需要 minimap2。示例环境只包含跑示例所需的工具。

### 2. 写 RNA 文件清单

用文本编辑器新建 `/data/rnaseq.list`，把路径换成你的实际文件。每行代表一个文库，不写表头。双端测序的 R1 和 R2 放在同一行。

```text
/data/brain1_R1.fastq.gz /data/brain1_R2.fastq.gz fastq brain
/data/brain2_R1.fastq.gz /data/brain2_R2.fastq.gz fastq brain
/data/liver.bam bam liver
```

最后一项是可选的组织名。同一组织统一拼写，多个单词用下划线连接，例如 `left_lung`。如果不需要组织结果，删去最后一项，保留 `fastq` 或 `bam`。更多格式见[长读长和混合输入](input-formats.md#rna-manifest-modes)。

### 3. 设置路径

在仓库根目录新建 `my_run.yaml`。保留下面的缩进，替换路径。`base_dir` 是存放结果的新目录，`proteins` 是近缘物种的蛋白质 FASTA 文件。

```yaml
base_dir: /data/runs/my_species
validate_input_files: true
genome: /data/genome.fna
checkpoint: /data/oriongeno_checkpoint
external_evidence:
  rnaseq_list: /data/rnaseq.list
  proteins: /data/proteins.faa
```

已有 OrionGeno 预测时，把上面的 `checkpoint: ...` 这一行换成以下两行。两行都顶格写。

```yaml
enable_oriongeno_prediction: false
oriongeno_gff: /data/oriongeno.gff3
```

### 4. 先预览，再运行

先检查文件路径和任务安排。`-n` 表示只预览。

```bash
snakemake -s workflow/Snakefile --configfile my_run.yaml --cores 8 -n
```

确认没有报错后，去掉 `-n` 正式运行。把 `8` 改成你可用的 CPU 核心数。

```bash
snakemake -s workflow/Snakefile --configfile my_run.yaml --cores 8
```

## 直接合并两份注释

如果两份注释已经做好，可以跳过上面的清单和工作流配置。使用 Python 3.10 或更高版本，在仓库根目录执行。将示例路径换成自己的文件。

```bash
python -m pip install .
python -m oriongeno evidence-merge --mode Original \
  --oriongeno /data/oriongeno.gff3 \
  --evidence /data/evidence.gff3 \
  --genome /data/genome.fna \
  --output results/merged.gff3
```

这条命令只合并现有注释。需要从 RNA 文库统计组织支持时，请使用上面的多样本工作流。

## 读懂结果

打开 `base_dir` 下的 `results/`。一般先用第一份，比较两种筛选方式时再看第二份。

| 文件 | 用途 |
| --- | --- |
| `oriongeno_evidence.merged.gff` | 主结果。有组织名时，允许在单个组织内有足够支持的转录本进入后续筛选。 |
| `oriongeno_evidence.merged.global.gff` | 至少一个文库带组织名时额外生成，只按全局支持和最高 TPM 筛选。 |
| `oriongeno_evidence.merged.gff.tissue/gene_tissue_expression.tsv` | 按主结果的基因 ID 查询各组织的表达量。 |

看 GFF 时，先找第 3 列为 `mRNA` 的行。

- **第 2 列**的 `Evidence,OrionGeno` 表示两种来源都参与构建这条转录本。它不能直接给出准确率。
- **第 9 列**的 `tissue=brain,liver;tissue_support=2/2,1/1` 表示脑组织的两个文库和肝脏的一个文库都支持该结构。按顺序对应，分母是各组织的文库数。表达量请查上面的表达表。
- 没有匹配的带标签文库时，会省略这两个字段。两份 GFF 的基因 ID 可能不同，跨文件比较时请核对坐标和链方向。

想看真实输出，可以[用示例数据生成两份 GFF](tissue-annotation.md#try-the-bundled-example)。需要最终蛋白或转录本序列，见[导出 FASTA](outputs.md#export-final-sequences)。

## 遇到问题

| 现象 | 先检查什么 |
| --- | --- |
| 找不到 `snakemake` | 检查是否激活了对应环境。用 `which python` 和 `which snakemake` 查看路径。 |
| 提示找不到文件 | 检查当前目录、大小写和绝对路径。RNA 清单里的文件路径不能有空格。 |
| 只看到任务列表 | 检查命令是否还带有 `-n` 或 `--dry-run`。 |
| 运行中断 | 打开运行目录里的 `logs/failure_diagnostics.md`，修正问题后用原命令重跑。Snakemake 报输出不完整时加 `--rerun-incomplete`。 |
| 只得到一份最终 GFF | 检查清单里是否有组织名，是否运行了完整工作流。默认示例和直接合并只生成一份。 |

[全部文档](README.md) · [返回项目首页](../README.md)
