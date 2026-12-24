# Zhao et al. (2021) 豆科低拷贝核基因参考数据：分析记录

- 实际操作日期：2026-11-30
- 记录整理日期：2026-12-15
- 工作目录：`/data/mshe/deepRloopPro_data/legume_phylogeny`
- 当时运行环境：`busco6`（抽样检查日志）；Python 全量审计仅使用标准库
- 参考文献：Zhao et al. (2021), *Nuclear phylotranscriptomics and phylogenomics support numerous polyploidization events and hypotheses for the evolution of rhizobial nitrogen-fixing symbiosis in Fabaceae*. DOI: [10.1016/j.molp.2021.02.006](https://doi.org/10.1016/j.molp.2021.02.006)
- 数据来源：[原作者 GitHub 仓库](https://github.com/Genomic-docker/Phylogentic-gene-markers-in-Fabaceae-phylogenomics-online.website)

本记录根据此前聊天中的实际运行日志、已执行代码和2026-12-15的服务器文件核对结果整理。未重新下载或复算真实数据。Zhao标记仅为参考库，尚未用于本项目75物种的同源序列检索或建树。

## 1. 分析目的

获取已发表的1559个低拷贝核基因序列比对及对应的RAxML单基因树，检查参考数据的完整性、序列类型、序列数量、比对长度和与本项目75物种的名称重叠，为将来可能开展的文献参考标记构树提供数据基础。

## 2. 下载及解压

服务器直接Git克隆曾尝试部分克隆（`--filter=blob:none --sparse`）、HTTP/1.1设置、`git archive`提取和完整浅克隆。因HTTP/2 framing、TLS、连接超时及提前EOF等错误未成功完成，最终没有使用这些失败的提取结果作为正式数据来源。

实际成功方式：在本地下载GitHub仓库ZIP，再上传至服务器 `06_orthofinder/zhao2021/`。历史日志显示ZIP约117M。以下为成功下载后解压及目录检查的整理命令（不需要再次运行解压）。

```bash
cd /data/mshe/deepRloopPro_data/legume_phylogeny/06_orthofinder/zhao2021
unzip -q Phylogentic-gene-markers-in-Fabaceae-phylogenomics-online.website-master.zip
cd Phylogentic-gene-markers-in-Fabaceae-phylogenomics-online.website-master
ls
cat README.md
```

成功的数据目录（相对于项目根目录）：

```text
06_orthofinder/zhao2021/
├── Phylogentic-gene-markers-in-Fabaceae-phylogenomics-online.website-master.zip
└── Phylogentic-gene-markers-in-Fabaceae-phylogenomics-online.website-master/
    ├── 1559_low_copy_nuclear_genes/
    ├── 1559_single_gene_RAxML_trees/
    └── README.md
```

另有失败的 `reference/`、`extract_retry/` 等历史目录，以及另一个 `Zhao2021.zip`（内容尚未核实）；均不作为本次审计的正式输入。

## 3. 文件数量和目录大小检查

```bash
cd /data/mshe/deepRloopPro_data/legume_phylogeny
BASE="06_orthofinder/zhao2021/Phylogentic-gene-markers-in-Fabaceae-phylogenomics-online.website-master"
for d in 1559_low_copy_nuclear_genes 1559_single_gene_RAxML_trees; do
    echo "===== $d ====="
    find "$BASE/$d" -type f | head -20
    find "$BASE/$d" -type f | wc -l
    du -sh "$BASE/$d"
done
```

| 数据目录 | 历史文件数量 | 历史目录大小 |
|---|---:|---:|
| `1559_low_copy_nuclear_genes` | 1559 | 102M |
| `1559_single_gene_RAxML_trees` | 1559 | 21M |

两套目录数量一致，且抽样文件名对应；尚未逐一核查全部RAxML树文件的内部内容或与标记ID的一一对应关系。

## 4. 单个位点初步检查

原始日志中曾对 `.tgz` 直接执行 `head`，出现乱码，这是压缩二进制文件而非文件损坏。应通过tar读取其中的FASTA。

以下命令对应当时的 `test_10003/` 检查；保留为历史记录，无需重新提取已有文件。

```bash
cd /data/mshe/deepRloopPro_data/legume_phylogeny/06_orthofinder/zhao2021/Phylogentic-gene-markers-in-Fabaceae-phylogenomics-online.website-master

tar -tzf 1559_low_copy_nuclear_genes/10003_old.fas.tgz
mkdir -p test_10003
tar -xzf 1559_low_copy_nuclear_genes/10003_old.fas.tgz -C test_10003
head test_10003/10003_old.fas
seqkit fx2tab -n -l test_10003/10003_old.fas \
  | cut -f2 | sort -u | wc -l
```

实际结果：压缩包包含 `10003_old.fas`；序列包含A/C/G/T及比对gap，且长度种类数为1。由此确认该样本为核苷酸多序列比对，而不是未比对的蛋白质FASTA。长度种类数为1不代表只有一条序列。

## 5. 五个位点抽样检查

当时使用的环境为 `busco6`，需要SeqKit。以下为原聊天代码整理，输出文件如已存在不必重新执行。

```bash
cd /data/mshe/deepRloopPro_data/legume_phylogeny
BASE="06_orthofinder/zhao2021/Phylogentic-gene-markers-in-Fabaceae-phylogenomics-online.website-master"
REF="$BASE/1559_low_copy_nuclear_genes"
OUT="06_orthofinder/zhao2021/test_markers"
mkdir -p "$OUT"

for ID in 10003 10005 10006 10014 10021; do
    F="$REF/${ID}_old.fas.tgz"
    A="$OUT/${ID}_old.fas"
    echo "========== $ID =========="
    tar -xzf "$F" -C "$OUT"
    grep -c '^>' "$A"
    seqkit stats -a "$A"
    grep '^>' "$A" | head -15
    seqkit fx2tab -n -l "$A" | cut -f2 | sort -u | wc -l
done
```

实际结果：

| Marker | 序列数量 | 比对长度（bp） | Gap比例（%） | 等长比对 |
|---|---:|---:|---:|---|
| 10003 | 438 | 1736 | 7.202 | 是 |
| 10005 | 454 | 781 | 5.674 | 是 |
| 10006 | 444 | 529 | 4.152 | 是 |
| 10014 | 453 | 661 | 3.066 | 是 |
| 10021 | 450 | 1251 | 8.574（由日志gap数/总长度计算，近似值） | 是 |

五个位点均为DNA比对。序列数量是参考样本序列数，不能未核对样本对应表就直接等同于不同物种数。SeqKit的Q20/Q30列不用于FASTA比对质量评价。

## 6. 全部1559个参考标记审计（已执行）

分析方法：用Python标准库直接从每个 `.fas.tgz` 读取其中的FASTA，统计序列数、最大比对长度、是否等长、gap比例及与本项目75物种的名称匹配情况。去除参考序列名末尾 `_ge` 或 `_ou` 后与映射表中的 `Species` 完全一致时，计为精确名称匹配。

原代码当时以 `python3 - <<'PY'` 方式直接在终端执行，没有证据表明服务器保留了独立脚本。现将原正文保存为 [zhao_marker_audit.py](scripts/zhao_marker_audit.py)（整理时仅增加说明注释，分析逻辑未改变）。建议GitHub保存位置为 `06_orthofinder/zhao2021/scripts/zhao_marker_audit.py`，如需复算，先确认输出是否会覆盖旧结果，再将脚本放到该相对路径。

输入：
- `06_orthofinder/zhao2021/Phylogentic-gene-markers-in-Fabaceae-phylogenomics-online.website-master/1559_low_copy_nuclear_genes/*.fas.tgz`
- `06_orthofinder/final_tree/legume75_subfamily_mapping.tsv`

等效运行方式（原操作为终端内联Python，本命令为恢复后独立脚本的运行方式，不表示已再次执行）：

```bash
cd /data/mshe/deepRloopPro_data/legume_phylogeny
python3 06_orthofinder/zhao2021/scripts/zhao_marker_audit.py
```

输出文件：
- `06_orthofinder/zhao2021/zhao_1559_marker_audit.tsv`
- `06_orthofinder/zhao2021/zhao_reference_taxa.tsv`

历史实际结果：

```text
正常读取的基因: 1559
异常文件: 0
有精确匹配物种的基因: 1559
比对长度统一的基因: 1559
输出目录: 06_orthofinder/zhao2021
```

2026-12-15已核对两份结果文件仍在服务器上。可只读检查（无需重跑）：

```bash
cd /data/mshe/deepRloopPro_data/legume_phylogeny
head -n 5 06_orthofinder/zhao2021/zhao_1559_marker_audit.tsv
head -n 10 06_orthofinder/zhao2021/zhao_reference_taxa.tsv
```

首四个位点10003、10005、10006、10014均匹配以下7个物种：`Apios_americana`、`Arachis_hypogaea`、`Cajanus_cajan`、`Chamaecrista_fasciculata`、`Lotus_japonicus`、`Lupinus_angustifolius`、`Vigna_radiata`。

参考样本出现频次示例：`HM2556_c98` 1549，`Pvulgaris_ge` 1547，`Gmax_ge` 1546，`Lupinus_angustifolius_ge` 1543。缩写样本名尚未正式映射，不能以名称匹配失败判断基因缺失。

## 7. 结果解释和局限

- 本次已完成参考序列文件的可读性检查和基本比对格式审计；未对所有RAxML树进行解析检查。
- 1559个标记均至少含一个与75物种名单精确匹配的参考样本，不代表每个标记均覆盖75物种，也不代表已在当前蛋白组中鉴定出直系同源基因。
- 当前名称匹配未处理 `Gmax_ge`、`Pvulgaris_ge` 等缩写，属于保守的名称统计，不是完整物种对应关系。
- 原脚本使用 `path.name.replace("_old.fas.tgz", "")`，对不含 `_old` 的文件名（例如 `7054.fas.tgz`）不能正确去除全部后缀。保留原逻辑以便追溯；将来实际匹配标记与树或OG时，应另行规范化ID。
- 参考序列为DNA比对，现有OrthoFinder输入为蛋白质，不能直接拼接。将来进行参考标记检索时需要单独设计核苷酸—蛋白质同源搜索或正确翻译及直系同源鉴定流程。

## 8. 尚未执行的方案与当前研究决策

此前提出进一步汇总各参考标记与75物种的重叠数量，代码可保存为 `zhao_marker_overlap.py`，预计输出 `zhao_marker_overlap_summary.tsv` 和 `zhao_species_marker_coverage.tsv`。当前服务器核对未发现这两份文件，因此不记为已完成。

2026-12-01已选择优先推进自主低拷贝OG筛选路线。Zhao参考库保留供后续复核，不必现在重新下载、批量解压或运行同源搜索，也不直接使用原作者的1559棵树作为本项目的物种树输入。

建议GitHub提交信息：`docs: restore Zhao 2021 marker download and audit records`

## Zhao 2021 参考标记与现有75物种的名称重叠统计

**分析日期：2026-12-15**

### 1. 分析目的

基于前期完成的1,559个低拷贝核基因参考标记审计结果，进一步统计参考标记与现有75个豆科构树物种之间的精确名称匹配情况，评估后续利用文献参考标记开展同源基因检索的可行性。

### 2. 工作目录及运行环境

- 工作目录：`/data/mshe/deepRloopPro_data/legume_phylogeny`
- Conda环境：`base`
- 分析脚本：[zhao_marker_overlap.py](scripts/zhao_marker_overlap.py)
- 运行方式：Python 3，使用标准库。

### 3. 输入文件

- `06_orthofinder/zhao2021/zhao_1559_marker_audit.tsv`
- `06_orthofinder/final_tree/legume75_subfamily_mapping.tsv`

### 4. 运行命令

```bash
cd /data/mshe/deepRloopPro_data/legume_phylogeny

python3 zhao_marker_overlap.py
```

### 5. 输出文件

| 文件 | 内容 | 文件大小 |
|---|---|---:|
| zhao_marker_overlap_summary.tsv | 每个参考标记匹配的物种数量及名单 | 204 KB |
| zhao_species_marker_coverage.tsv | 现有75个物种分别匹配到的参考标记数量 | 1.7 KB |

输出目录：`06_orthofinder/zhao2021/`

### 6. 分析结果

#### 6.1 参考标记的精确匹配物种数量分布

| 精确匹配物种数 | 标记数量 | 占全部标记比例 |
|---:|---:|---:|
| 4 | 4 | 0.26% |
| 5 | 38 | 2.44% |
| 6 | 268 | 17.19% |
| 7 | 1249 | 80.12% |
| 合计 | 1559 | 100% |

全部1,559个参考标记均至少精确匹配到4个现有物种，其中1,555个标记至少匹配到5个物种。

#### 6.2 各物种的参考标记匹配数量

| Species | Marker_count | 标记匹配比例 |
|---|---:|---:|
| *Lupinus angustifolius* | 1543 | 98.97% |
| *Vigna radiata* | 1541 | 98.85% |
| *Cajanus cajan* | 1540 | 98.78% |
| *Apios americana* | 1538 | 98.65% |
| *Arachis hypogaea* | 1491 | 95.64% |
| *Lotus japonicus* | 1458 | 93.52% |
| *Chamaecrista fasciculata* | 1446 | 92.75% |

其余68个物种在当前名称匹配条件下未获得精确匹配记录。

#### 6.3 结果一致性检查

- 参考标记总数：1559。
- 获得精确名称匹配的物种数：7。
- 未获得精确名称匹配的物种数：68。
- 标记与物种匹配关系总数：10557。
- 按标记和按物种分别汇总的匹配关系总数一致。

### 7. 分析结论及局限性

Zhao等（2021）的1,559个低拷贝核基因参考标记中，均包含与本研究现有物种名称精确匹配的序列记录。其中7个物种具有较高的参考标记匹配比例，可作为后续建立参考标记与现有OrthoFinder同源基因家族对应关系的潜在锚点。

当前分析仅基于FASTA序列名称进行匹配，尚未开展实际序列相似性搜索或直系同源关系鉴定。

此前的审计仅处理了`_ge`和`_ou`等名称后缀，尚未建立完整的参考样本名称映射表。例如，`Gmax_ge`和`Pvulgaris_ge`可能分别对应*Glycine max*和*Phaseolus vulgaris*，但尚未纳入当前精确匹配统计。

因此，当前结果可能低估实际物种重叠程度，不能将未匹配物种解释为缺少相应核基因。

### 8. 后续分析安排

现阶段已完成Zhao 2021参考标记的数据下载、完整性检查、序列格式审计及初步物种名称重叠统计。

暂时保留该参考标记库，不继续开展BLAST、HMMER或参考标记构树分析。

当前优先利用现有75物种OrthoFinder结果开展自主低拷贝核基因筛选，后续视需要使用Zhao参考标记进行补充验证。
