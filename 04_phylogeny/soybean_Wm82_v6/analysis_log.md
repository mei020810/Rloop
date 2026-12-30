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

## 2026-12-26 官方代表转录本检查及筛选

### 1. 分析目的

检查Wm82.a6.v1官方注释中longest=1标记的完整性及唯一性，
比较官方代表蛋白与每个基因最长蛋白的差异，
为构建1gene1protein数据集提供依据。

### 2. 工作目录及运行环境

```bash
cd /data/mshe/deepRloopPro_data/legume_phylogeny/soybean_Wm82_v6
conda activate agat
```

### 3. 输入文件

- Glycine_max_v6_LIS.gff3
- 03_proteomes/protein/Glycine_max_v6_LIS.protein.fa

### 4. 官方代表转录本及蛋白质检查结果

| 检查项目 | 数量 |
|---|---:|
| Total genes | 48387 |
| Total mRNAs | 80374 |
| Protein-coding genes | 48387 |
| mRNAs with CDS | 80374 |
| mRNAs with longest=1 | 48387 |
| Unique protein IDs | 80374 |
| Duplicated protein IDs | 0 |
| Coding mRNAs missing protein | 0 |
| Proteins without matching coding mRNA | 0 |
| Proteins with internal * or . | 0 |
| Genes with exactly one representative | 48387 |
| Genes without representative | 0 |
| Genes with multiple representatives | 0 |
| Official representative is longest protein | 48383 |
| Official representative is not longest protein | 4 |

### 5. 分析结论及决策

所有48387个蛋白编码基因均具有唯一的官方代表转录本。

官方代表蛋白与每基因最大蛋白长度的一致率为99.9917%。
仅4个基因存在长度差异。

因此，暂时采用官方longest=1标记构建1gene1protein数据集，
并保留完整蛋白集合及长度差异记录。
正式跨物种分析前再确认统一的代表蛋白筛选标准。

### 6. 代表蛋白筛选脚本

[select_representative_proteins.py](scripts/select_representative_proteins.py)

运行命令：

```bash
python3 select_representative_proteins.py
```

计划输出：

- 03_proteomes/protein_1gene1protein/Glycine_max_v6_LIS.1gene1protein.fa
- 03_proteomes/protein_1gene1protein/representative_protein_mapping.tsv
- 03_proteomes/protein_1gene1protein/representative_length_mismatch.tsv

### 7. 代表蛋白筛选及结果检查

运行脚本：

```bash
python3 select_representative_proteins.py
```

筛选结果：

- 原始蛋白质数量：80374
- 代表蛋白质数量：48387
- 代表蛋白达到该基因最大蛋白长度：48383
- 官方代表蛋白短于最长蛋白：4

#### 7.1 蛋白质统计

```bash
seqkit stats \
    03_proteomes/protein/Glycine_max_v6_LIS.protein.fa \
    03_proteomes/protein_1gene1protein/Glycine_max_v6_LIS.1gene1protein.fa
```

| Dataset | Num_seqs | Sum_len | Min_len | Avg_len | Max_len |
|---|---:|---:|---:|---:|---:|
| All proteins | 80374 | 40031035 | 20 | 498.1 | 5435 |
| 1gene1protein | 48387 | 19916531 | 20 | 411.6 | 5435 |

#### 7.2 代表蛋白长度差异检查

```bash
column -t -s $'\t' \
    03_proteomes/protein_1gene1protein/representative_length_mismatch.tsv
```

| Gene ID | Official protein length | Maximum protein length | Difference (aa) |
|---|---:|---:|---:|
| Glyma.02G025200 | 512 | 513 | 1 |
| Glyma.10G182000 | 1099 | 1107 | 8 |
| Glyma.14G020200 | 353 | 360 | 7 |
| Glyma.19G254700 | 341 | 342 | 1 |

#### 7.3 映射文件检查

```bash
wc -l \
    03_proteomes/protein_1gene1protein/representative_protein_mapping.tsv \
    03_proteomes/protein_1gene1protein/representative_length_mismatch.tsv
```

结果分别为48388行和5行，均包含一行表头。

#### 7.4 分析结论

成功构建48387条代表蛋白质序列，与官方蛋白编码基因数量一致。

仅4个基因的官方代表蛋白短于该基因的最长蛋白，
长度差异为1–8 aa。

保留官方longest=1筛选结果，不额外替换这4条蛋白。
完整蛋白质集合继续保留。

## 2026-12-26 大豆v6代表蛋白BUSCO评估

### 1. 分析目的

评估大豆Wm82.a6.v1官方注释代表蛋白的完整度，
为后续同源基因鉴定及系统发育分析提供质量依据。

### 2. 工作目录及运行环境

```bash
cd /data/mshe/deepRloopPro_data/legume_phylogeny/soybean_Wm82_v6

conda activate busco6

mkdir -p 04_busco_protein/logs
```

### 3. 运行命令

```bash
busco \
    -i 03_proteomes/protein_1gene1protein/Glycine_max_v6_LIS.1gene1protein.fa \
    -m proteins \
    -l ../01_busco_db/lineages/fabales_odb12.2 \
    --offline \
    -o Glycine_max_v6_LIS \
    --out_path 04_busco_protein \
    -c 8 \
    > 04_busco_protein/logs/Glycine_max_v6_LIS.busco.log 2>&1
```

沿用第一批80个物种的BUSCO环境、数据库及评估模式。
考虑第二批物种的Helixer任务仍在进行，采用8线程运行。

### 4. BUSCO评估结果

```bash
cat 04_busco_protein/Glycine_max_v6_LIS/short_summary*.txt
```

BUSCO version: 6.1.0

Lineage: fabales_odb12.2

Mode: proteins

```text
C:99.6%[S:28.5%,D:71.0%],F:0.0%,M:0.4%,n:7702
7669    Complete BUSCOs (C)
2198    Complete and single-copy BUSCOs (S)
5471    Complete and duplicated BUSCOs (D)
3       Fragmented BUSCOs (F)
30      Missing BUSCOs (M)
7702    Total BUSCO groups searched
```

### 5. 与原有大豆v4 Helixer注释结果比较

```bash
cat ../04_busco_protein/Glycine_max_GCF_000004515.6/short_summary*.txt
```

两套数据使用相同的BUSCO版本、lineage数据库及评估模式。

| BUSCO | v4 Helixer | v6 Official | Count difference |
|---|---:|---:|---:|
| Complete | 7608 (98.8%) | 7669 (99.6%) | +61 |
| Single-copy | 2361 (30.7%) | 2198 (28.5%) | -163 |
| Duplicated | 5247 (68.1%) | 5471 (71.0%) | +224 |
| Fragmented | 18 (0.2%) | 3 (0.0%) | -15 |
| Missing | 76 (1.0%) | 30 (0.4%) | -46 |
| Total | 7702 | 7702 | 0 |

### 6. 结果解释

- v6官方注释代表蛋白的BUSCO完整度达到99.6%。
- 相比v4 Helixer注释，完整度提高0.8个百分点。
- Complete BUSCO数量净增加61个。
- Fragmented BUSCO数量由18减少至3。
- Missing BUSCO数量由76减少至30。
- 较高的Duplicated BUSCO比例可能与大豆古多倍化及重复基因保留有关。
- 本次比较同时涉及基因组版本和注释方法的变化，
  因此不能将BUSCO差异单独归因于注释软件。

### 7. 分析结论及后续决策

大豆Wm82 v6官方注释具有较高的保守基因完整度，
成功构建48387条1gene1protein代表蛋白质序列。

后续优先采用Wm82 v6基因组及Wm82.a6.v1官方注释，
暂不进行额外的Helixer重新注释。

保留原有v4基因组、注释及R-loop预测结果。

后续基于v6基因组重新进行R-loop预测，
并将v6代表蛋白作为正式系统发育分析的候选输入数据。


## 2026-12-28 大豆Wm82 v6 R-loop预测输入准备

### 1. 分析目的

基于大豆Wm82 v6参考基因组重新开展R-loop预测，
沿用之前69个豆科物种的预测及统计流程。

### 2. 工作目录

`/data/mshe/deepRloopPro_data/legume_phylogeny/soybean_Wm82_v6`

### 3. 基因组序列组成检查

```bash
cut -f1,2 Glycine_max_v6_LIS.fna.fai
```

| 指标 | 结果 |
|---|---:|
| FASTA序列数量 | 20 |
| 主染色体数量 | 20 |
| 基因组总长度（bp） | 1011128777 |
| 主染色体总长度（bp） | 1011128777 |
| 非主染色体序列长度（bp） | 0 |
| 主染色体占比 | 100% |

所有序列均为主染色体，无需额外提取FASTA序列。

### 4. 生成chrom.sizes

```bash
mkdir -p rloop_prediction/chromsizes

awk '$1 ~ /^glyma\.Wm82\.gnm6\.Gm(0[1-9]|1[0-9]|20)$/ {
    print $1 "\t" $2
}' Glycine_max_v6_LIS.fna.fai \
> rloop_prediction/chromsizes/Glycine_max_v6_LIS.chrom.sizes
```

检查结果：共20条染色体记录。

### 5. 预测脚本及参数

计划复用原有run_deepRloop_50.sh脚本，
修改工作目录、任务清单、输出路径及并行数。

新脚本：[run_deepRloop_v6.sh](scripts/run_deepRloop_v6.sh)

| 参数 | 设置 |
|---|---|
| Model | transfer_scale128_single_13_0.29202.hdf5 |
| Threshold | 0.5 |
| Strand | fwd, rev |
| MEM | high |
| MAXJOBS | 1 |

### 6. 当前分析进度

大豆v6主染色体检查及chrom.sizes生成已完成。

截至2026-12-28，第二批87个物种的Helixer注释
已生成28个完成标记，GPU仍被Helixer占用。

暂不启动大豆v6的GPU预测任务。

### 7. 下一步

- 生成大豆v6预测任务清单。
- 复制并检查预测脚本。
- 确认deepRloopPre运行环境及模型权重。
- GPU空闲后开展正反向R-loop预测。
- 沿用之前69个物种的统计方法分析预测结果。


## 2026-12-29 至 2026-12-30 大豆v6 R-loop预测

### 1. 工作目录及运行环境

```bash
cd /data/mshe/deepRloopPro_data/legume_phylogeny/soybean_Wm82_v6/rloop_prediction
conda activate deepRloopPre
```

### 2. 输入文件检查

- 基因组：Glycine_max_v6_LIS.fna
- 染色体长度文件：
  chromsizes/Glycine_max_v6_LIS.chrom.sizes
- 任务清单：run_list_v6.tsv

任务清单包含1行、3列。

chrom.sizes与FASTA索引前两列进行diff比较，
结果无差异。

参与预测的染色体数量为20，
总长度为1011128777 bp。

### 3. 预测脚本

[run_deepRloop_v6.sh](scripts/run_deepRloop_v6.sh)

基于原有run_deepRloop_50.sh修改以下5项：

- WORK
- RUNLIST
- MAXJOBS
- OUT
- LOG

通过bash -n语法检查。
diff检查确认其余预测逻辑保持不变。

### 4. 模型文件及参数

模型路径：

/home/mshe/deepRloop_models/transfer_scale128_single_13_0.29202.hdf5

模型文件大小：162M

SHA256：

525c52581a809288839e2e80da232f683fff1e90f726aea685c8116d9a93a971

模型指纹保存于model_sha256.txt。

| Parameter | Value |
|---|---|
| Threshold | 0.5 |
| Strand | fwd, rev |
| MEM | high |
| MAXJOBS | 1 |

### 5. 运行命令

```bash
MAXJOBS=1 MEM=high bash run_deepRloop_v6.sh
```

第一次运行被Ctrl+C中断，随后重新运行。

### 6. 运行结果

```text
[DONE] Glycine_max_v6_LIS
[START] Glycine_max_v6_LIS_rev
[DONE] Glycine_max_v6_LIS_rev
============================
Failed tasks: 0
[ALL DONE]
```

正向及反向预测任务均成功完成。

预期输出文件：

- results/Glycine_max_v6_LIS_final_predict.bed
- results/Glycine_max_v6_LIS_rev_final_predict.bed

尚待检查BED文件格式、染色体ID及坐标合法性。

### 7. 下一步计划

- 检查正反向R-loop预测结果。
- 复用原有69个物种的统计方法。
- 计算R-loop覆盖比例、密度及长度特征。
- 比较大豆v4与v6的预测结果。
- 基于v6官方注释开展基因功能区域分布分析。


## 2026-12-30 大豆v6 R-loop预测结果质控

### 1. 分析目的

检查正反向R-loop预测结果的完整性、BED格式、
染色体ID及坐标合法性，为后续基础特征统计提供依据。

### 2. 工作目录及环境

```bash
cd /data/mshe/deepRloopPro_data/legume_phylogeny/soybean_Wm82_v6/rloop_prediction
conda activate deepRloopPre
```

### 3. 输入文件

- chromsizes/Glycine_max_v6_LIS.chrom.sizes
- results/Glycine_max_v6_LIS_final_predict.bed
- results/Glycine_max_v6_LIS_rev_final_predict.bed

### 4. 预测结果质控

| QC item | Forward | Reverse |
|---|---:|---:|
| Total records | 91712 | 92246 |
| Valid records | 91712 | 92246 |
| Invalid format | 0 | 0 |
| Unknown chromosome | 0 | 0 |
| Invalid coordinates | 0 | 0 |
| Chromosomes with predicted R-loops | 20 | 20 |

正反向预测均存在.ok完成标记。

未发现遗留的deepRloopPredict.py或预测脚本进程。

预测日志存在GPU注册、优化器初始化及内存分配警告，
但两个方向的预测均成功完成。

### 5. 初步统计结果

- 主染色体总长度：1011128777 bp
- 正向R-loop数量：91712
- 反向R-loop数量：92246
- 总预测区域数量：183958
- Density_per_100Mb：18193.33

### 6. 历史数据来源核查

原有69物种统计表中的大豆预测编号为
Glycine_max_GCA_000004515.5。

历史Helixer及BUSCO分析使用的编号为
Glycine_max_GCF_000004515.6。

两套历史基因组之间的对应关系及序列一致性待核实。

### 7. 后续统计

复用原有summarize_rloop_69.sh及
extend_rloop_summary_69.sh的统计逻辑。

新建脚本：
[summarize_rloop_v6.sh](scripts/summarize_rloop_v6.sh)

运行命令：

```bash
chmod +x summarize_rloop_v6.sh
bash -n summarize_rloop_v6.sh
./summarize_rloop_v6.sh
```
检查结果：

- BED validation：PASS
- Genome size and GC content：PASS
- Union coverage cross-check：PASS
- 新旧统计表表头一致性检查：PASS

| Metric | Value |
|---|---:|
| Genome_bp | 1011128777 |
| wRloop_count | 91712 |
| cRloop_count | 92246 |
| Total_count | 183958 |
| Mean_length_bp | 709.29 |
| Density_per_100Mb | 18193.33 |
| Union_covered_bp | 128965927 |
| Coverage_percent | 12.7546 |
| GC_content_main_chr | 0.350247 |
| fwd_overlap_n | 6442 |
| rev_overlap_n | 6455 |
| fwd_merged_bp | 64920487 |
| rev_merged_bp | 65559936 |
| intersection_bp | 1514496 |
| fwd_rev_jaccard | 0.011743 |

输出文件：

- rloop_summary_v6.tsv
- rloop_summary_v6_extended.tsv

本次统计沿用原69物种的指标定义、计算公式、
区间合并及重叠统计方法，未改变统计口径。

与旧版大豆相比，v6预测区域密度基本稳定，
平均长度增加约5%，覆盖比例提高0.5632个百分点。

### 9. deepRloopPre反向预测坐标核查

软件版本：deepRloopPre 0.0.4。

检查服务器实际安装的源代码：

```bash
conda activate deepRloopPre

python - <<'PY'
import pkgutil
import re

targets = [
    ("RloopDeal.py", "GetOnehotSeq"),
    ("RloopModel.py", "GetResults")
]

for filename, function in targets:
    source = pkgutil.get_data(
        "deepRloopPre", filename
    ).decode("utf-8")

    print("\n==========", filename, function, "==========")

    match = re.search(
        r"^def " + function + r"\(.*?(?=^def |\Z)",
        source,
        re.M | re.S
    )

    if match:
        print(match.group())
    else:
        print("Function not found")
PY
```

核查结果：

```bash
========== RloopDeal.py GetOnehotSeq ==========
def GetOnehotSeq(Sequence,Win,Strand):
        Onehot=GetOnehot()
        if Strand=="rev":
                Sequence=str(Seq(Sequence).reverse_complement())
        Ss=[]
        for s in Sequence.upper():
                if s in "ATCG":
                        Ss.append(Onehot[s])
                else:
                        Ss.append(Onehot["N"])
        if len(Sequence)<int(Win):
                if Strand=="rev":
                        for i in range(int(Win)-len(Ss)):
                                Ss.insert(0,Onehot["N"])
                else:
                        for i in range(int(Win)-len(Ss)):
                                Ss.append(Onehot["N"])
        return Ss



========== RloopModel.py GetResults ==========
def GetResults(Output,FrR,FrC,Strand,WindList,Scale):
        RegressionList=Output[0]
        ClassificationList=Output[1]
        if Strand=="fwd":
                st="+"
        elif Strand=="rev":
                st="-"
        for rl,cl,x in zip(RegressionList,ClassificationList,WindList):
                l=x.split("\t")
                lr=[ri[0] for ri in rl] #regression
                lc=[ri[0] for ri in cl] #classification
                if Strand=="rev":
                        lr=lr[::-1] #right?
                        lc=lc[::-1]
                t=0
                for i in range(int(l[1]),int(l[2]),Scale):
                        start=i
                        end=i+Scale
                        if end>int(l[2]):
                                end=int(l[2])
                        fm_r=l[0]+"\t"+str(start)+"\t"+str(end)+"\t"+str(np.array(lr[t]))
                        fm_c=l[0]+"\t"+str(start)+"\t"+str(end)+"\t.\t"+str(np.array(lc[t]))+"\t"+st
                        FrR.write(fm_r+"\n")
                        FrC.write(fm_c+"\n")
                        t+=1
```

1. 反向预测前对输入序列进行反向互补。
2. 反向预测完成后，通过lr[::-1]和lc[::-1]
   恢复回归及分类分数的参考序列顺序。
3. 按照原始基因组窗口坐标输出预测结果。

结论：

当前版本正反向预测BED采用相同的参考基因组
坐标体系，无需额外转换反向预测坐标。

原69物种及大豆v6使用的正反向区间交集、
并集、覆盖比例及Jaccard指数统计方法无需修改。

大豆v6预测及基础特征统计阶段完成。
