# TNF-alpha 定点突变与 PCR 验证白板
<!-- primerman-board: v=1; pan_x=20.0; pan_y=20.0; zoom=1.00 -->

这是一份纯文本标准 Markdown 白板文件：
- 可直接在 **Obsidian / VS Code / 记事本** 中阅读、编辑与 Git 版本管理；
- 在 **primerMAN** 的「🗒 白板 (.md)」标签页打开后，会自动还原为可拖拽缩放的卡片画布与连线关系。

## 模板序列: Human TNF-alpha CDS (NM_000594)
<!-- primerman-card: id=c1; kind=sequence; x=40.0; y=50.0; w=360.0; h=230.0; color=blue -->
- 用途 / Purpose: PCR 扩增与点突变验证模板（人源 TNF-alpha CDS 前 300 bp）

```dna
ATGAGCACTGAAAGCATGATCCGGGACGTGGAGCTGGCCGAGGAGGCGCTCCCCAAGAAG
ACAGGGGGGCCCCAGGGCTCCAGGCGGTGCTTGTTCCTCAGCCTCTTCTCCTTCCTGATC
GTGGCAGGCGCCACCACGCTCTTCTGCCTGCTGCACTTTGGAGTGATCGGCCCCCAGAGG
GAAGAGTTCCCCAGGGACCTCTCTCTAATCAGCCCTCTGGCCCAGGCAGTCAGATCATCT
TCTCGAACCCCGAGTGACAAGCCTGTAGCCCATGTTGTAGCAAACCCTCAAGCTGAGGGG
```

- 选中下方任意 18–25 bp 片段可立即查看实时长度、GC%、Breslauer & SantaLucia Tm，并一键提取为新引物卡片或发送到引物设计 / Zuker MFE 折叠复核。

## 上游引物: TNF_F1 (Sense)
<!-- primerman-card: id=c2; kind=primer; x=460.0; y=40.0; w=300.0; h=200.0; color=green -->
- 用途 / Purpose: PCR 上游扩增引物 (5'→3')
- 退火温度 / Ta: 60.0 °C

```dna
ATGAGCACTGAAAGCATGATCC
```

与下游引物 `TNF_R1` 配对扩增 294 bp 片段；3' 端含双碱基 GC clamp，无显著 3' 端发夹风险。

## 下游引物: TNF_R1 (Anti-sense)
<!-- primerman-card: id=c3; kind=primer; x=460.0; y=270.0; w=300.0; h=200.0; color=orange -->
- 用途 / Purpose: PCR 下游反义引物 (5'→3', RC)
- 退火温度 / Ta: 60.0 °C

```dna
AGCTTGAGGGTTTGCTACAACA
```

已取反向互补（RC）；在白板右侧检查器中可一键发送到 **Zuker MFE 2D 折叠** 复核二级结构。

## 点突变引物: TNF_Mut_K19E_F
<!-- primerman-card: id=c4; kind=primer; x=820.0; y=40.0; w=310.0; h=210.0; color=purple -->
- 用途 / Purpose: 融合重叠 PCR 定点突变正向引物
- 退火温度 / Ta: 62.0 °C
- 突变位点 / Mutation: c.55A>G (p.Lys19Glu, AAG→GAG)

```dna
GGAGCTGGCCGAGGAGGCGCTCCCCGAGAAGACAGG
```

突变碱基位于引物偏中位置（第 26 nt `A→G`），两侧侧翼均 ≥ 10 bp 以保证退火稳定性。

## 实验备忘: PCR 体系与退火梯度
<!-- primerman-card: id=c5; kind=note; x=820.0; y=285.0; w=310.0; h=185.0; color=yellow -->

- **酶体系**：高保真 DNA 聚合酶（25 µL 体系）
- **引物终浓度**：正向 / 反向各 `0.4 µM`（50 nM SantaLucia 参考见卡片实时指标）
- **建议程序**：98 °C 30 s → 30× (98 °C 10 s, **60 °C** 15 s, 72 °C 20 s) → 72 °C 2 min
- **质控步骤**：扩增前使用白板「🧬 2D 折叠」复核 `TNF_Mut_K19E_F` 的 ΔG 与发夹结构。

<!-- primerman-links
c1 -> c2 | 正向结合 (1..22)
c1 -> c3 | 反向结合 (273..294)
c1 -> c4 | 点突变位点 c.55A>G
c2 -> c3 | PCR 配对 (294 bp)
c4 -> c5 | 体系与退火条件
-->
