# BT1054: p53 Y220D–HLA-A*02:01 特异性 TCR 设计

本项目针对 HLA-A*02:01 呈递的 p53 217–225 突变九肽，优化母本 TCR **4414A**，并独立生成从头 αβ TCR 候选，目标是在保持正常组织自身肽交叉反应风险可控的前提下，获得对突变肽（MT）相对野生型肽（WT）具有更好选择性的受体。

## 测量基准与总体路线

- **MT 肽**：`VVPDEPPEV`（P4 = Asp，p53 Y220D）
- **WT 肽**：`VVPYEPPEV`（P4 = Tyr）
- 两者仅 P4 不同；母本为 4414A。计算筛选比较 MT 与 WT 的配对评分差，并以母本重复的波动带判断差异是否可信。
- 主要路线：
  1. 从 9LLU 出发，按晶体学对称操作组装 TCR–pMHC 复合物，建立 B/U 两组 MT/WT 起点；
  2. 用 PyRosetta InterfaceAnalyzer 建立母本评分基准与波动带；
  3. 单点设计 + ProteinMPNN 组合，筛选进出最终候选面板；
  4. TcrDesign 独立从头生成 αβ TCR 并分类；
  5. AlphaFold 3 单序列模式复核结构，配合分链 pLDDT、PAE、接触指标和 PyMOL HLA 平台对齐；
  6. 在外部安装 Schrödinger 的设备上做局部柔性复核；最后结合 HLA Ligand Atlas 正常组织肽完成自身肽风险评估和实验交接。

详细步骤、命令、验收标准与检查点见 [plan.md](plan.md)。

## 运行环境与配置

所有项目工作都在 **BT1054** 上执行。每个新 shell 先加载环境并从项目根目录运行：

```bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
cd "$P"
```

`env.sh` 的主要变量：

| 变量 | 值/说明 |
|---|---|
| `PROJ`、`P` | `/home/ubuntu/Public/djy-pd10-proj`，项目根目录 |
| `MPNN_HOME` | `/home/ubuntu/Code/ProteinMPNN` |
| `TCR_HOME` | `/home/ubuntu/Code/TcrDesign` |
| `AF3_HOME`、`AF3_MODEL_DIR`、`AF3_DB_DIR` | `/home/ubuntu/Code/alphafold3` 及其 `models/`；本机无 MSA 数据库 |
| `STD_PY` | `/home/ubuntu/miniconda3/bin/python` |
| `PYMPL_PY` | `/home/ubuntu/miniconda3/envs/pymol/bin/python`（PyMOL + Gemmi 0.7.5） |
| `PYROSETTA_PY` | `/home/ubuntu/miniconda3/envs/pyrosetta/bin/python`（PyRosetta-4） |
| `MPNN_PY` | `/home/ubuntu/miniconda3/envs/mlfold/bin/python`（ProteinMPNN） |
| `TCR_PY` | `/home/ubuntu/miniconda3/envs/tcrdesign/bin/python`（TcrDesign） |
| `AF3_PY` | `/home/ubuntu/miniconda3/envs/alphafold3/bin/python`（AlphaFold 3） |
| `STITCHR_BIN`、`PATH` | `/home/ubuntu/miniconda3/envs/stitchr/bin`；stitchr 1.3.1 已加入 `PATH` |

关键约定：

- conda 根目录为 `/home/ubuntu/miniconda3`，各任务使用独立环境解释器；不要混用。
- **AlphaFold 3** 无 MSA 数据库，全部以空 MSA/空模板的**单序列模式**运行（JSON 中 `version: 3`，配合 `--run_data_pipeline=False`）。
- **Schrödinger**（Maestro/Prime/Desmond）不在 BT1054 上安装或运行；需要时按 `plan.md` 第 7.3 节打包导出到另一台已安装设备。
- BindCraft、ESMFold 不纳入主流程；ESMFold 仅用于单链折叠异常排查。
- 不要用 `python -O` 运行脚本，以免跳过编号、链别和接触断言。
- 可复算 QC 产物统一写入 `analysis/score_qc/` 与 `analysis/af3_qc/`；每个阶段以 TSV 验收列和检查表为准。

版本与来源记录见 `logs/tool_versions.txt`、`logs/repos.tsv` 和 `logs/structures.sha256`。

## 快速开始

按 `plan.md` 的顺序执行；当前环境准备完毕后的第一个建模步骤是：

```bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
cd "$P"
"$PYMPL_PY" bin/prep_starts.py
cat prep/alignment.tsv
cat prep/assembly.tsv
```

该命令生成 `prep/B.pdb`、`prep/U_D.pdb`、`prep/U_Y.pdb`、`prep/residue_map.tsv`、`prep/alignment.tsv` 和 `prep/assembly.tsv`。随后按 `plan.md` 第 3 节生成 `prep/shell.txt` 并运行母本评分基准。
