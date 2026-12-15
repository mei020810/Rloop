# OrthoFinder及后续构树分析

历史操作记录：
[04_tree_orthofinder](../../04_tree_orthofinder)

# 2026-12-15 恢复分析进度

## 1. 工作目录

```bash
cd /data/mshe/deepRloopPro_data/legume_phylogeny
```

## 2. 低拷贝OG筛选结果检查

```bash
cat 06_orthofinder/lowcopy_screen/lowcopy_set_counts.tsv
```

统计结果：

| 筛选集合 | 最低物种覆盖率 | 最大拷贝数 | 单拷贝物种比例 | OG数量 | 覆盖全部5个亚科 |
|---|---:|---:|---:|---:|---:|
| SC_all75 | 100% | 1 | 100% | 0 | 0 |
| SC_90 | 90% | 1 | 100% | 0 | 0 |
| SC_80 | 80% | 1 | 100% | 0 | 0 |
| LC2_90 | 90% | 2 | 90% | 15 | 14 |
| LC2_80 | 80% | 2 | 85% | 135 | 118 |
| LC3_70 | 70% | 3 | 80% | 1063 | 706 |

注：单拷贝物种比例的分母为该OG中
实际存在基因的物种数量。

初步结论：

- 严格单拷贝OG筛选结果均为空。
- 放宽拷贝数及物种覆盖率后，
  可以获得更多候选OG。
- 后续需要确定多拷贝序列处理方法。

## 3. Zhao 2021标记基因检查

```bash
head -n 5 \
06_orthofinder/zhao2021/zhao_1559_marker_audit.tsv

head -n 10 \
06_orthofinder/zhao2021/zhao_reference_taxa.tsv
```

目前已下载1559个低拷贝核基因参考数据。

部分参考序列已经完成多序列比对。
参考物种名称包含缩写和样品编号，
不能仅依靠完整物种名进行匹配。

尚需确定如何从自己的75个物种中
提取对应的同源基因。

## 4. ASTRAL-Pro节点支持度检查

```bash
head -n 10 \
06_orthofinder/astral_pro/quartet_support_summary.tsv
```

部分节点虽然LPP接近1，
但q1仅为0.35-0.42，
提示不同quartet拓扑之间存在较强冲突。

后续需要结合已发表的豆科系统发育树
评估这些节点。

## 5. 下一步分析

待确定后续构树方案。
