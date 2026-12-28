# primerMAN AI-Agent CLI & MCP Guide (`primerman-cli`)

`primerman-cli` 为 primerMAN 提供了零额外依赖、纯 Rust 实现的 **AI Agent 专用命令行接口与内置 MCP（Model Context Protocol）服务器**，将 primerMAN 的核心生物信息学引擎、引物数据库以及双向纯文本 Markdown（`.md`）白板完整暴露给大模型与自动化脚本。

---

## 1. 设计亮点（为什么适合 AI 操作）

1. **统一结构化 JSON 信封（Structured Envelope）**：所有命令默认输出确定性 JSON（`ok`, `schema_version`, `command`, `data`, `error`），同时支持 `--format compact`（单行省 Token）和 `--format text`（人类摘要）。
2. **机器可读自描述 Schema（Self-Describing Tool Catalog）**：通过 `primerman-cli schema --format json|openai|mcp` 一键导出全部 **36 个工具**的 JSON Schema / OpenAI Function Calling / MCP 定义，AI 无需猜测参数。
3. **4 种 AI 调用模式合一**：
   - 标准 Flag 模式：`primerman-cli primer tm --seq ATG...`
   - JSON 直传模式：`primerman-cli primer tm --json '{"seq":"ATG..."}'` 或 `--json-file payload.json`
   - 高吞吐流式批处理：`primerman-cli batch --input jobs.jsonl`（或管道 stdin NDJSON）
   - 内置零依赖 MCP stdio 服务器：`primerman-cli mcp`（JSON-RPC 2.0，可直接接入 Claude Desktop / Cursor / Windsurf / Cline 等）
4. **独立控制台子系统二进制**：Windows Release 模式下 `primerMAN.exe` 使用 `windows_subsystem = "windows"` 隐藏黑框，会导致管道无输出；独立构建的 `primerman-cli` 使用标准控制台子系统，确保在 Windows / macOS / Linux 下 stdin/stdout/stderr 稳定可用（Linux/macOS 也可直接 `primerMAN <subcommand>` 透传）。
5. **确定性退出码**：
   - `0`：`OK`
   - `1`：`RUNTIME_ERROR`
   - `2`：`INVALID_ARGUMENT`（附带可修复 `hint`）
   - `3`：`IO_ERROR`
   - `4`：`NOT_FOUND`

---

## 2. 编译与测试

```bash
# 编译 GUI + AI CLI 两个二进制
cargo build --release

# 仅编译 AI CLI
cargo build --release --bin primerman-cli

# 运行白板 + 质粒图谱 + 分子克隆 + AI CLI 集成测试
cargo test --test whiteboard_tests --test plasmid_tests --test cloning_tests --test cli_tests
```

---

## 3. 36 个 AI 可调用工具总览

| 分组 | CLI 命令 | 工具名 (`tool_name`) | 功能说明 |
|---|---|---|---|
| **Schema** | `schema` | `schema` | 导出全量 36 个工具定义（`--format json\|openai\|mcp`） |
| **序列操作** | `seq transform` | `seq_transform` | 反向互补（`rc`）、互补（`comp`）、反向（`rev`）、大写清理（`clean`） |
| | `seq info` | `seq_info` | 长度、碱基组成、GC%、5' GC clamp、简并度、分子量与 OD 光学性质 |
| | `seq translate` | `seq_translate` | 6 读码框翻译（`+1..+3 / -1..-3`，内置 8 套 NCBI 密码子表） |
| | `seq extract` | `seq_extract` | 按 1-based 闭区间 `[start, end]` 截取片段（可选 `--rc`） |
| **引物引擎** | `primer tm` | `primer_tm` | 双热力学引擎（Breslauer + SantaLucia）+ 3 法 Oligo Tm + 建议 Ta |
| | `primer fold` | `primer_fold` | Zuker-Stiegler MFE 二维折叠（$\Delta G$、点括号、风险分级、可选 `--svg-out`） |
| | `primer dimer` | `primer_dimer` | 自二聚体/交叉二聚体（连续/非连续匹配、3' 端阻断检测） |
| | `primer analyze` | `primer_analyze` | 单引物/引物对相对模板的完整评分、发夹、误引发、产物 Tm 与最优 Ta |
| | `primer search` | `primer_search` | 自动/手动 PCR 引物设计，并可 `--export-whiteboard out.md` 直接生成白板 |
| **位点扫描** | `scan enzymes` | `scan_enzymes` | 扫描内置 214 种 Type II 限制性内切酶（支持 `--names` 与 `--max-cuts`） |
| | `scan motifs` | `scan_motifs` | 扫描内置 67 种生物学基序 |
| **白板协作** | `whiteboard inspect` | `whiteboard_inspect` | 解析 `.md` 白板为结构化 JSON，并附带每张序列/引物卡片的实时 Tm/GC% |
| | `whiteboard create` | `whiteboard_create` | 创建空白或内置 TNF-α 示例 `.md` 白板（`--demo`） |
| | `whiteboard add-card` | `whiteboard_add_card` | 添加 Sequence / Primer / Note 卡片（支持 `--auto-ta` 自动填退火温度） |
| | `whiteboard update-card` | `whiteboard_update_card` | 更新标题、序列、用途/Ta/突变批注、颜色、链方向或坐标 |
| | `whiteboard transform-card` | `whiteboard_transform_card` | 对卡片全序列或 `[start, end)` 片段执行 RC/互补/反向/清理并回写 `.md` |
| | `whiteboard remove-card` | `whiteboard_remove_card` | 删除卡片并清理关联连线 |
| | `whiteboard link` | `whiteboard_link` | 在卡片间新增/更新有向连线（支持按 ID 或标题匹配） |
| | `whiteboard unlink` | `whiteboard_unlink` | 删除指定有向连线 |
| | `whiteboard layout` | `whiteboard_layout` | 三列无重叠自动排版并回写 `.md` |
| | `whiteboard audit` | `whiteboard_audit` | **AI 白板质控审计**：批量检测所有引物的双 Tm、Zuker MFE 折叠和连线引物对的二聚体/`|ΔTm|`，输出 `pass`/`warn`/`fail` |
| **引物库** | `db list` | `db_list` | 列出引物库分组与引物（含实时 Tm/GC%，支持 `--db-file` 沙箱隔离） |
| | `db add` | `db_add` | 添加引物（按名称+序列自动去重） |
| | `db remove` | `db_remove` | 按名称删除引物 |
| | `db import-whiteboard` | `db_import_whiteboard` | 一键将 `.md` 白板中所有引物卡片及用途/Ta/突变批注导入引物库 |
| **自由 Markdown 笔记** | `md inspect` | `md_inspect` | 解析普通 `.md` 实验笔记（不强转卡片），提取全部加亮批注与 DNA 代码块的互补/反向互补及 Tm |
| | `md annotate` | `md_annotate` | 对 `.md` 中的指定文字或序列添加 5 色加亮批注 `==text==<!-- @note(color): ... -->` |
| | `md insert-rc` | `md_insert_rc` | 计算 `.md` 中目标序列的反向互补并直接插入到原序列下方（支持 `--include-comp`） |
| **质粒图谱** | `plasmid inspect` | `plasmid_inspect` | 解析 `.gb`/`.gbk`/`.dna`/`.pmdna` 质粒，返回拓扑、GC%、特征、单切酶清单，支持 `--svg-out` 导出环状/线性矢量图谱 |
| | `plasmid annotate` | `plasmid_annotate` | 基于内置 39 元件标准特征库 + 环状 ORF 扫描 + 可选自定义库自动注释质粒并写出 `.gb`/`.dna` |
| | `plasmid convert` | `plasmid_convert` | 在 GenBank（`.gb`）、primerMAN JSON（`.dna`/`.pmdna`）、FASTA 与矢量 SVG 图谱间双向转换 |
| **分子克隆** | `clone digest-gel` | `clone_digest_gel` | 多酶切（环状/线性）+ 琼脂糖电泳迁移模拟（1 kb Plus / 1 kb / 100 bp Ladder）+ 暗场 UV SVG 胶图导出 |
| | `clone ligate` | `clone_ligate` | 粘性末端 / 平末端 / 同尾酶连接模拟（定向性评估、自连风险提醒、重组质粒特征重映射） |
| | `clone golden-gate` | `clone_golden_gate` | Type IIS Golden Gate（BsaI/BsmBI/Esp3I/BbsI/SapI/PaqCI/AarI）自动引物设计与无缝组装模拟 |
| | `clone gibson` | `clone_gibson` | Gibson Assembly 自动重叠引物设计（含交界 Tm + Zuker MFE 折叠检查）与直接重叠组装模拟 |
| | `clone gateway` | `clone_gateway` | Gateway `attB1`/`attB2` 引物设计、BP 重组（`pDONR→pENTR`）与 LR 重组（`pENTR×pDEST→表达载体`）模拟 |

---

## 4. 常用 AI 自动化工作流示例

### 4.1 导出 OpenAI / MCP 工具 Schema

```bash
primerman-cli schema --format openai > primerman_openai_tools.json
primerman-cli schema --format mcp > primerman_mcp_tools.json
```

### 4.2 一键从 FASTA 设计引物 -> 生成可视化白板 -> 运行质控审计 -> 同步引物库

```bash
# 1. 自动搜索引物并将最优引物对导出为可拖拽 .md 白板
primerman-cli primer search \
  --template-file target.fasta \
  --product-min 200 --product-max 800 \
  --export-whiteboard assay_board.md

# 2. 对白板执行全量热力学 + Zuker 二维折叠 + 交叉二聚体审计
primerman-cli whiteboard audit --file assay_board.md --hairpin-dg-limit -3.0 --dimer-dg-limit -5.0

# 3. 审计通过后导入引物数据库（也可用 --db-file 指定独立 JSON）
primerman-cli db import-whiteboard --file assay_board.md --set Project_A
```

### 4.3 流式 NDJSON 批处理（单进程零启动开销）

```bash
cat <<'EOF' | primerman-cli batch
{"id": "p1", "command": "primer_tm", "args": {"seq": "ATGAGCACTGAAAGCATGATCC"}}
{"id": "p2", "command": "primer_fold", "args": {"seq": "TCACAGGGCAATGATCCCAAAG"}}
{"id": "p3", "argv": ["primer", "dimer", "--seq1", "ATGAGCACTGAAAGCATGATCC", "--seq2", "TCACAGGGCAATGATCCCAAAG"]}
EOF
```

### 4.4 作为 MCP Server 接入 Claude Desktop / Cursor / Windsurf

在客户端的 MCP 配置文件（如 `claude_desktop_config.json` 或 `.cursor/mcp.json`）中添加：

```json
{
  "mcpServers": {
    "primerman": {
      "command": "/absolute/path/to/primerman-cli",
      "args": ["mcp"]
    }
  }
}
```

启动后 AI 助手即可直接调用全部 28 个 `primerMAN` 工具，读写与 GUI 实时互通的自由 `.md` 笔记、卡片白板文件和引物数据库。

