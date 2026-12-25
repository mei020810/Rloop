
# 新增87个豆科物种基因注释及质量评估

收集得到87个新物种的基因组以及67个注释文件，整理得到数据总表Fabaceae_species_information_167同步更新_2026-12-23

## 2026-12-24 基因组输入检查及Helixer试运行

### 1. 分析目的

检查新增87个物种的基因组文件及Helixer运行环境，
确认与第一批80个物种的注释流程具有可比性，
并选择一个物种进行正式批量注释前的试运行。

### 2. 工作目录

```bash
cd /data/mshe/deepRloopPro_data/legume_phylogeny/legume_remaining87
```

### 3. 基因组输入文件检查

#### 3.1 文件数量及后缀统计

```bash
find -L genomes -maxdepth 1 -type f \
    -printf '%f\n' \
    | grep -Ei '\.(fna|fa|fasta|sequence)(\.gz)?$' \
    | wc -l
```

结果：87。

```bash
find -L genomes -maxdepth 1 -type f \
    -printf '%f\n' \
    | grep -Ei '\.(fna|fa|fasta|sequence)(\.gz)?$' \
    | sed -E 's/.*\.(fna|fa|fasta|sequence)(\.gz)?$/\1\2/I' \
    | sort | uniq -c
```

统计结果：

| 文件后缀 | 数量 |
|---|---:|
| fna | 72 |
| fa | 6 |
| fasta | 8 |
| Sequence | 1 |
| 合计 | 87 |

#### 3.2 特殊文件后缀检查

```bash
find -L genomes -maxdepth 1 -type f \
    -iname "*.sequence" \
    -print -exec head -c 300 {} \;
```

Vigna_umbellata_pulsedb.Sequence 文件以 `>Chr1`
开头，符合FASTA标题行格式，因此保留原文件名。

#### 3.3 批次内部重复物种检查

```bash
find -L genomes -maxdepth 1 -type f \
    -printf '%f\n' \
    | grep -Ei '\.(fna|fa|fasta|sequence)$' \
    | cut -d_ -f1-2 \
    | sort | uniq -c \
    | awk '$1 != 1'
```

无输出，未发现重复物种。

#### 3.4 两个批次的物种交集检查

```bash
comm -12 \
    <(find -L ../00_genomes/genomes_fasta -maxdepth 1 \
      -type f -printf '%f\n' \
      | grep -Ei '\.(fna|fa|fasta|sequence)(\.gz)?$' \
      | cut -d_ -f1-2 | sort -u) \
    <(find -L genomes -maxdepth 1 \
      -type f -printf '%f\n' \
      | grep -Ei '\.(fna|fa|fasta|sequence)(\.gz)?$' \
      | cut -d_ -f1-2 | sort -u)
```

无输出，两个批次不存在重复物种名称。

#### 3.5 文件名空格检查

```bash
find -L genomes -maxdepth 1 -type f -name '* *'
```

发现：

`Trifolium_fragiferum_ GCA_954870985.1.fna`

修正文件名中的空格后重新检查，无输出。

#### 3.6 FASTA首字符检查

```bash
while IFS= read -r -d '' fasta; do
    if [[ "$(head -c 1 "$fasta")" != ">" ]]; then
        echo "[FORMAT ERROR] $fasta"
    fi
done < <(
    find -L genomes -maxdepth 1 -type f \
        \( -iname "*.fna" -o -iname "*.fa" \
        -o -iname "*.fasta" -o -iname "*.sequence" \) \
        -print0
)
```

无异常输出，87个文件均通过FASTA首字符检查。
该检查不代表完整的序列内容验证。

### 4. Helixer运行环境检查

```bash
conda activate helixer

which Helixer.py
conda list | grep -Ei 'helixer|tensorflow|cuda|cudnn'
nvidia-smi
df -h .
cat ../run_helixer.sh
```

环境信息：

| 项目 | 版本或配置 |
|---|---|
| Conda环境 | helixer |
| Helixer | 0.3.7 |
| TensorFlow | 2.15.1 |
| CUDA Runtime | 12.2.140 |
| cuDNN | 8.9.4.25 |
| GPU | NVIDIA GeForce RTX 4080 |
| GPU显存 | 16 GB |
| 数据盘剩余空间 | 2.9 TB |
| 数据盘使用率 | 94% |

继续使用现有环境及第一批物种的run_helixer.sh脚本。
考虑磁盘使用情况，后续采用单GPU串行注释。

### 5. Vigna umbellata试运行

#### 5.1 物种选择

选择Vigna umbellata作为测试物种，验证现有Helixer流程
是否能够正常处理Sequence后缀的FASTA文件。

#### 5.2 运行命令

```bash
tmux new -s helixer87_test
```

```bash
conda activate helixer

cd /data/mshe/deepRloopPro_data/legume_phylogeny/legume_remaining87

bash ../run_helixer.sh \
    Vigna_umbellata_pulsedb \
    genomes/Vigna_umbellata_pulsedb.Sequence
```

直接复用第一批物种的脚本，未修改原脚本。
输出目录为当前工作目录下的02_helixer。

#### 5.3 运行结果

```bash
tail -n 30 \
    02_helixer/logs/Vigna_umbellata_pulsedb.helixer.log
```

Helixer于2026-12-24 18:32:39完成注释，
运行耗时59.95 min。

输出文件：

`02_helixer/gff3/Vigna_umbellata_pulsedb.helixer.gff3`

日志文件：

`02_helixer/logs/Vigna_umbellata_pulsedb.helixer.log`

#### 5.4 基因结构统计

```bash
awk -F '\t' '!/^#/ && NF == 9 {print $3}' \
    02_helixer/gff3/Vigna_umbellata_pulsedb.helixer.gff3 \
    | sort | uniq -c | sort -nr
```

统计结果：

| Feature | Count |
|---|---:|
| gene | 27319 |
| mRNA | 27319 |
| exon | 164847 |
| CDS | 153664 |
| five_prime_UTR | 34595 |
| three_prime_UTR | 30931 |

#### 5.5 GFF3与FASTA序列ID一致性检查

```bash
export LC_ALL=C

comm -23 \
    <(awk -F '\t' '!/^#/ && NF == 9 {print $1}' \
      02_helixer/gff3/Vigna_umbellata_pulsedb.helixer.gff3 \
      | sort -u) \
    <(awk '/^>/ {sub(/^>/, "", $1); print $1}' \
      genomes/Vigna_umbellata_pulsedb.Sequence \
      | sort -u)
```

无输出，GFF3中的序列ID均能在原始FASTA中找到。

### 6. 两个批次的Helixer参数一致性检查

选择第一批Vigna radiata及第二批Vigna umbellata进行比较。

```bash
grep -Ei 'model|subsequence|overlap|batch.size' \
    ../02_helixer/logs/Vigna_radiata_GCF_000741045.1.helixer.log \
    | head -n 30

grep -Ei 'model|subsequence|overlap|batch.size' \
    02_helixer/logs/Vigna_umbellata_pulsedb.helixer.log \
    | head -n 30
```

模型路径：

`/home/mshe/.local/share/Helixer/models/land_plant/land_plant_v0.3_a_0080.h5`

参数比较结果：

| Parameter | V. radiata | V. umbellata |
|---|---|---|
| Model | land_plant_v0.3_a_0080.h5 | land_plant_v0.3_a_0080.h5 |
| batch_size | 32 | 32 |
| overlap | True | True |
| overlap_core_length | 48114 | 48114 |
| overlap_offset | 32076 | 32076 |
| subsequence_length | 64152 | 64152 |

两个测试物种日志中记录的模型名称、路径及主要预测参数一致。
尚未进行模型权重文件的历史哈希校验。

### 7. 分析结论

- 新增87套基因组文件通过初步输入检查。
- 未发现批次内部及批次之间的重复物种。
- Helixer能够正常读取Sequence后缀的FASTA文件。
- Vigna umbellata成功完成基因结构注释。
- 共预测27319个基因及27319个mRNA。
- GFF3序列ID与FASTA匹配检查通过。
- 两个批次的主要Helixer预测参数一致。
- 当前结果仅证明注释流程正常运行，实际注释质量仍需BUSCO等评估。


## 2026-12-25 第二批87个物种Helixer批量注释

### 1. 分析目的

在Vigna umbellata试运行成功的基础上，
对剩余86个物种开展统一的Helixer基因结构注释。

### 2. 工作目录及运行环境

```bash
cd /data/mshe/deepRloopPro_data/legume_phylogeny/legume_remaining87
conda activate helixer
```

### 3. 分析脚本

- [单物种Helixer注释脚本](scripts/run_helixer.sh)
- [Helixer批量注释脚本](scripts/batch_helixer.sh)

沿用第一批物种的Helixer注释方法及模型参数。

批量脚本新增多种FASTA后缀识别、完成标记检查、
GFF3有效性检查、模型路径检查、失败记录及磁盘空间保护。

### 4. 运行命令

```bash
chmod +x batch_helixer.sh
bash -n batch_helixer.sh
tmux new -s helixer87_batch
```

```bash
conda activate helixer
cd /data/mshe/deepRloopPro_data/legume_phylogeny/legume_remaining87
./batch_helixer.sh
```

### 5. 输入及输出

- 输入目录：`genomes/`
- 输入基因组数量：87
- GFF3输出目录：`02_helixer/gff3/`
- 日志目录：`02_helixer/logs/`
- 临时文件目录：`02_helixer/tmp/`
- 输入文件清单：`02_helixer/genome_manifest_*.tsv`
- 失败物种清单：`02_helixer/failed_samples_*.txt`

### 6. 分析结果

待实际运行完成后补充。
