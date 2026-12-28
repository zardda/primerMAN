# TNF-α PCR 与定点突变实验笔记

本文件为**标准纯文本 Markdown**（非卡片格式），在 primerMAN「🗒 白板 (.md)」标签页的 **📄 自由 Markdown 文档** 模式下打开时不会强制转换为卡片，同时可直接用 Obsidian、VS Code 或系统记事本读写。

## 1. 引物加亮批注记录

- 模板来源：Human TNF-α CDS (`NM_000594`)，预期扩增产物 **702 bp**
- 正向引物（5' 起始区）：==ATGAGCACTGAAAGCATGATCC==<!-- @note(yellow): 上游引物 TNF_Fwd_1，建议退火温度 Ta 58.0 °C -->
- 反向引物（3' 终止区）：==TCACAGGGCAATGATCCCAAAG==<!-- @note(purple): 下游引物 TNF_Rev_1，与 3' 端反向互补 -->
- 酶切保护碱基检查：==GAATTC==<!-- @note(green): EcoRI 酶切位点（5' 端附加 3 bp 保护碱基） -->
- 定点突变位点：将第 55 位 ==A==<!-- @note(red): 错义突变 c.55A>G (p.Lys19Glu) --> 突变为 `G`，构建 K19E 突变体。

## 2. 扩增靶区 DNA 序列（预览区自动在下方显示 3'←5' 互补链与 5'→3' 反向互补）

```dna
ATGAGCACTGAAAGCATGATCCGGGACGTGGAGCTGGCCGAGGAGGCGCTCCCCAAGAAGACAGGGGGGCCCCAGGGCTCCAGGC
```

## 3. 已写入下方反向互补的引物复核示例

正链核心靶点：`ATGAGCACTGAAAGCATGATCC`
> **3'←5' 互补**: `TACTCGTGACTTTCGTACTAGG`  
> **5'→3' 反向互补 (RC)**: `GGATCATGCTTTCAGTGCTCAT` *(22 bp | GC 45.5% | Tm B:62.5°C / SL:56.8°C)*

## 4. 实验条件与操作提示

1. 建议梯度 PCR 退火温度：`56 °C / 58 °C / 60 °C`。
2. 在 primerMAN 左侧编辑器拖选任意文字即可一键 **🖍 加亮批注**（支持黄/绿/蓝/红/紫 5 色）。
3. 拖选任意 DNA 序列，编辑器底部会实时在原序列下方展示其 **3'←5' 互补链** 与 **5'→3' 反向互补**，并支持一键 **🔁 反向互补 ↓（下方插入）** 写入 `.md` 文件。
