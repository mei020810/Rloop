# 大豆Wm82 v6参考基因组及官方注释分析

## 2026-12-25 基因组及官方注释检查

### 1. 分析目的

根据导师要求，引入大豆Wm82 v6参考基因组及官方注释，
用于后续R-loop预测、基因功能区域分析及系统发育研究。

保留原有Wm82 v4基因组及分析结果，不进行覆盖。

### 2. 工作目录

```bash
cd /data/mshe/deepRloopPro_data/legume_phylogeny/soybean_Wm82_v6
```

### 3. 输入文件

- Glycine_max_v6_LIS.fna
- Glycine_max_v6_LIS.gff3

数据来源：Legume Information System（LIS）。

### 4. 基因组及注释版本检查

```bash
grep -m 5 '^>' Glycine_max_v6_LIS.fna
head -n 15 Glycine_max_v6_LIS.gff3
```

检查结果：

| 项目 | 信息 |
|---|---|
| Assembly version | v6.0 |
| Assembly site | JGI |
| Annotation version | Wm82.a6.v1 |
| Annotation site | JGI |
| Annotation source | Phytozome v13 |

### 5. 基因结构统计

```bash
awk -F '\t' '!/^#/ && NF == 9 {print $3}' \
Glycine_max_v6_LIS.gff3 \
| sort | uniq -c | sort -nr
```

| Feature | Count |
|---|---:|
| gene | 48387 |
| mRNA | 80374 |
| CDS | 518583 |
| five_prime_UTR | 106509 |
| three_prime_UTR | 91257 |

官方注释包含多个转录本，并在部分mRNA属性中提供
longest=1标记。

原始GFF3未单独记录exon类型。

### 6. FASTA与GFF3序列ID检查

```bash
export LC_ALL=C

comm -23 \
<(awk -F '\t' '!/^#/ && NF == 9 {print $1}' \
Glycine_max_v6_LIS.gff3 | sort -u) \
<(awk '/^>/ {sub(/^>/, "", $1); print $1}' \
Glycine_max_v6_LIS.fna | sort -u)
```

结果无输出，GFF3中的序列ID均存在于FASTA中。

### 7. 提取transcript、CDS及protein

```bash
conda activate agat
which gffread
gffread --version
mkdir -p 03_proteomes/{transcript,cds,protein,logs}

sample="Glycine_max_v6_LIS"
gffread -E "${sample}.gff3" \
-g "${sample}.fna" \
-w "03_proteomes/transcript/${sample}.transcript.fa" \
-x "03_proteomes/cds/${sample}.cds.fa" \
-y "03_proteomes/protein/${sample}.protein.fa" \
-o /dev/null \
2> "03_proteomes/logs/${sample}.gffread.log"
```

软件版本：gffread 0.12.9。

### 8.序列提取结果及日志检查

```bash
seqkit stats \
03_proteomes/transcript/*.fa \
03_proteomes/cds/*.fa \
03_proteomes/protein/*.fa

wc -l 03_proteomes/logs/Glycine_max_v6_LIS.gffread.log
head -n 30 \
03_proteomes/logs/Glycine_max_v6_LIS.gffread.log
```

统计结果：

| Type | Num_seqs | Sum_len | Min_len | Avg_len | Max_len |
|---|---:|---:|---:|---:|---:|
| Transcript | 80374 | 186699672 | 96 | 2322.9 | 18321 |
| CDS | 80374 | 120334215 | 63 | 1497.2 | 16308 |
| Protein | 80374 | 40031035 | 20 | 498.1 | 5435 |

日志共4行，未发现明显报错或警告。

主要输出：

```text
FASTA index file Glycine_max_v6_LIS.fna.fai created.
.. loaded 80374 genomic features from Glycine_max_v6_LIS.gff3
```

