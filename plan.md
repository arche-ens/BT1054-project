# p53 Y220D–HLA-A*02:01 特异性 TCR 设计

**状态**：BT1054 上的数据收集、目录创建、配置脚本、缺失工具安装、结构预处理脚本及 QC/可视化脚本已完成。  
**用途**：从已准备好的环境开始，按 protocol 完成结构预处理、评分、序列设计、结构复核和实验交接。  

---

## 1　固定测量基准、结构输入与编号

### 1.1 测量的固定基准

Duan 等报道的靶标由 HLA-A*02:01 呈递 p53 217–225 九肽：

- **MT**：`VVPDEPPEV`（第 4 位为 Asp）
- **WT**：`VVPYEPPEV`（第 4 位为 Tyr）
- 受体：母本 4414A 或候选编号

两者只在 P4 不同。论文图 1 给出母本对 MT 的平衡解离常数约 **147 μM**，最高注射浓度 60 μM，未覆盖拟合半饱和点；WT 记为“在该测量范围内未检测到明显结合”。论文也报告母本能响应纳摩尔浓度外加突变肽。可溶分子亲和力、细胞敏感性和内源抗原识别必须分别评价，不能互相替代。

### 1.2 结构文件和链编号

已收集的 `raw/` 文件为：

- `raw/9LLU.cif`、`raw/9LLU.fa`
- `raw/21GJ.cif`、`raw/21GJ.fa`
- `raw/21EX.cif`、`raw/21EX.fa`

全程采用 **9LLU 的作者链名**：

- A：HLA 重链
- B：β₂m
- C：肽
- D：TCRα
- E：TCRβ

注意：9LLU 的 `label_asym_id` 把两条 TCR 链写成 alpha=E、beta=D，与工作链名（D=α、E=β）相反；不要用 `label_asym_id` 直接替代工作链名。`bin/prep_starts.py` 用实体序列映射并校验后，按工作链名 A–E 写文件。

工作残基号统一为各自 9LLU 实体 FASTA 的 **1 起始位置**。用两条 CDR3 做身份校验：α 链 `CAEISTSGTYKYIF`，β 链 `CASSLGGTGGIYNEQFF`。例如：

- βThr98 在含起始 Met 的 9LLU β 链 FASTA 中实际是 **第 99 位**（工作编号 `E:99`），不能冻结 `E:98`（那是 Gly）；
- αTyr32 = `D:32`，αThr95 = `D:95`；
- 相关关键残基还有 `E:56`（βAsn55）和冻结保护的 `D:32`、`D:95`、`E:56`、`E:99`。

另存 `source / raw_chain(auth_asym_id) / auth_seq_id / ins_code / label_seq_id / work_chain / work_num / resname` 映射；该文件由第 2 节的 `bin/prep_starts.py` 生成到 `prep/residue_map.tsv`，不要手工重编号。后续不要混用作者编号、mmCIF label 编号和 FASTA 位置。

### 1.3 人工检查与工作副本

先用 PyMOL 和 Gemmi 检查 `raw/` 结构（当前工具已验证可读；下为复核命令，不重新下载）：

```bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
cd "$P"
"$PYMPL_PY" - <<'PY'
from pymol import cmd
for code in ("9LLU", "21GJ", "21EX"):
    cmd.reinitialize()
    cmd.load(f"raw/{code}.cif", code)
    m = cmd.get_model(code)
    print(code, "chains=", cmd.get_chains(code),
          "altlocs=", sorted({a.alt for a in m.atom if a.alt}))
PY
```

注意：`raw/9LLU.cif` 的原始不对称单元未完成晶体学组装；直接打开时 TCR 与肽不在同一拷贝，不能用它检查复合物接触。本步只核对链名、altloc 和编号；复合物按第 2 节由 `bin/prep_starts.py` 组装后检查。

人工核对项目：

1. 使用晶体对应的可溶胞外构建体，保留工程化链间二硫键；
2. 检查缺失残基是否落在界面；远端未解析末端可一致截去并保留原工作号；
3. 内部断链先修复；界面有多种合理修复方式时分别保留；
4. 首轮统一剔除结晶添加物与非共有水，统一质子化方案；
5. 不要把 TYR/ASP 侧链间短距离直接当作氢键，必须检查供受体和角度；
6. 保留一份未经优化的原始坐标，用于核对论文中的接触。

BT1054 上不运行 Maestro/Prime/Desmond。需要 Schrödinger 的局部柔性检查留到第 7.3 节，在另一台设备执行。

---

## 2　建立成对的 MT/WT 起点 B 与 U

### 2.1 先做 9LLU 的晶体学对称组装

**关键检查点**：`raw/9LLU.cif` 的不对称单元里，pMHC（A/B/C）与 TCR（D/E）不在同一个晶体学拷贝中；直接用原始坐标会看到 TCR 与肽相距很远、没有结合界面。`bin/prep_starts.py` 已按 9LLU 的空间群 `I 1 2 1` 在分数坐标中做如下组装，并写入 `prep/assembly.tsv`：

- A（HLA 重链）、B（β₂m）、C（MT 肽）：保持原坐标；
- D（TCRα）：`(-x, y, -z)`；
- E（TCRβ）：`(-x-1/2, y-1/2, -z-1/2)`。

脚本在写文件前断言：用非氢重原子、4.0 Å 残基对定义，组装后 C–D、C–E 和 D–E 均有接触。若断言失败，先检查空间群/操作符，不要继续后续步骤。

### 2.2 建立成对的 MT/WT 起点 B 与 U

以组装后的 9LLU 为固定参照。用 21GJ、21EX 的 HLA α1/α2 平台与 9LLU 做最小二乘叠合：

- 匹配工作编号 **2–181** 共有的 Cα（对应成熟重链原始 auth 1–180；工作编号 1 为 FASTA 中的起始 Met，晶体中未解析）；
- 整个 pMHC 一起移动，**肽不参与拟合**；
- 记录叠合残基数、RMSD，并观察 P2/P4/P5/P8/P9。

在项目根目录运行：

```bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
cd "$P"
"$PYMPL_PY" bin/prep_starts.py
```

脚本会清除水、配体、氢和替代构象，按工作 FASTA 编号重编号，写 `ABCDE` 链序并生成以下文件：

| 文件 | 内容与生成规则 |
|---|---|
| `prep/B.pdb` | 处理并对称组装后的 9LLU，保留原结合态 MT |
| `prep/U_D.pdb` | 用叠合后的 21GJ 完整九肽替换 C 链；A/B/D/E 来自 9LLU；含 MT 肽 |
| `prep/U_Y.pdb` | 用叠合后的 21EX 完整九肽替换 C 链；A/B/D/E 来自 9LLU；含 WT 肽 |
| `prep/residue_map.tsv` | 9LLU 各链及 21GJ/21EX A/C 链的原始编号—工作编号映射 |
| `prep/alignment.tsv` | 21GJ/21EX 对 9LLU A 链的拟合残基数、拟合前后 RMSD、肽序列 |
| `prep/assembly.tsv` | 9LLU 五条链使用的分数坐标操作符 |

运行后人工核对：

```bash
cat prep/alignment.tsv
cat prep/assembly.tsv
head -15 prep/residue_map.tsv
```

每次替换后检查 P2、P9 锚定与肽两端；确认 `prep/B.pdb` 中 TCR–肽和 TCR–HLA 界面恢复，不能用未组装的 `raw/9LLU.cif` 直接做接触统计或评分。保留一份未经优化的原始坐标作核对。

`prep/B.pdb` 作为起点，`score.py` 会从它把 `C:4` 的 Asp 改成 Tyr 得到同骨架 WT，因此只有 B 保留 MT 原结合态。U 组用于考察游离 pMHC 肽构象作为起点时的影响；U 的坐标在加入 TCR 后仍是建模复合物。

构建 B/U 时的一个实际注意点：RCSB 的 21EX β₂m FASTA 以 `QIQR` 开头，而 9LLU 与 21GJ 以 `MIQR` 开头。比较时保持 B 链一致，避免把构建体差异算到受体改造上；可以另外保留完整游离 pMHC 叠合模型作复核，尤其检查 WT 的 P5–Arg65 几何是否因替换而丢失。

> 第 1–2 节完成后，应至少有 `prep/B.pdb`、`prep/U_D.pdb`、`prep/U_Y.pdb` 与 `prep/ref.json`；缺失时不要运行第 3 节之后的命令。

---

## 3　用母本建立评分基准和重排范围

### 3.1 检查原始接触并生成 `prep/shell.txt`

在组装后的 9LLU 上用 PyMOL 以 **4.0 Å 非氢重原子**统计接触。代码同时输出“原子对”和“去重残基对”，因为两者含义不同，不能混用。论文表 2 给出 TCR–肽 31 对、TCR–HLA 重链 66 对（按论文自身接触定义）；若数值偏差较大，先核对 cutoff、是否排除氢、链别、是否使用对称组装后的复合物以及原子对/残基对定义，再判断。结果写入 `analysis/prep_contacts.tsv`。

按“从 P4/P5 任一重原子向外 8 Å 内的残基，在三个工作结构中取并集，再纳入接触 P8 的邻居”的规则生成固定侧链重排范围。输出 `prep/shell.txt`，每行是工作链和 1 起始工作号，例如 `C 4`：

```bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
cd "$P"
"$PYMPL_PY" - <<'PY'
from pymol import cmd
from pathlib import Path
import csv
Path("analysis").mkdir(exist_ok=True)
zone = {("C",i) for i in (4,5,8)}
contact_rows = []
for obj,stem in [("mB","B"),("mD","U_D"),("mY","U_Y")]:
    cmd.load("prep/"+stem+".pdb",obj)
    cmd.remove(obj+" and hydro")
    atoms = {a.index: a for a in cmd.get_model(obj).atom}
    tcr = f"({obj} and chain D+E)"
    for c in "CA":
        pairs = cmd.find_pairs(tcr,f"({obj} and chain {c})",mode=0,cutoff=4.0)
        res_pairs = set()
        for (_,i1),(_,i2) in pairs:
            a1,a2 = atoms[i1],atoms[i2]
            res_pairs.add(tuple(sorted([(a1.chain,int(a1.resi)),(a2.chain,int(a2.resi))])))
        print(stem, "TCR vs", c, "atom_pairs=", len(pairs),
              "residue_pairs=", len(res_pairs))
        contact_rows.append({
            "structure": stem, "partner_chain": c,
            "atom_pairs": len(pairs), "residue_pairs": len(res_pairs),
        })
    center = f"({obj} and chain C and (resi 4 or resi 5))"
    p8 = f"({obj} and chain C and resi 8)"
    sel = f"({obj} within 8 of {center}) or ({obj} within 4 of {p8})"
    zone.update((at.chain,int(at.resi)) for at in cmd.get_model(sel).atom)
with open("prep/shell.txt","w") as f:
    for c,i in sorted(zone):
        print(c,i,file=f)
with open("analysis/prep_contacts.tsv","w",newline="") as f:
    w = csv.DictWriter(f,fieldnames=["structure","partner_chain","atom_pairs","residue_pairs"],delimiter="\t")
    w.writeheader(); w.writerows(contact_rows)
PY
cat analysis/prep_contacts.tsv
```

在正确组装的 `prep/B.pdb` 上，以上 4.0 Å 非氢重原子统计应得到 TCR–肽 `atom_pairs=31`、TCR–HLA A `atom_pairs=66`（与论文表 2 的 31/66 一致），对应去重残基对分别为 10 和 25；若 TCR–肽原子对为 0 或远小于 31，先停止并回到第 2 节检查对称组装。`U_D/U_Y` 的肽构象不同，TCR–肽接触数可以不同于 B，需单独记录。

检查 `prep/shell.txt` 必须包含 `C:4`、`C:5`、`C:8`，并与后续所有设计位点兼容。后续候选和母本共用同一文件。

### 3.2 母本基准评分

PyRosetta 脚本 `bin/score.py` 已保存，使用 `ref2015`，固定主链，局部重排侧链后以 `DE_ABC` 定义界面（两条 TCR 链一起与整个 pMHC 分离），输出 InterfaceAnalyzer 的 `dG_separated` 与 `dSASA`。先用母本和肽侧对照检查方向：

```bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
cd "$P"
printf 'parent -\n' > panels/parent.txt
for s in $(seq 101 110); do
  "$PYROSETTA_PY" bin/score.py panels/parent.txt "$s" --controls
done
"$PYROSETTA_PY" bin/score_qc.py --panel panels/parent.txt --out analysis/score_qc/parent
cat analysis/score_qc/parent/baseline_bands.tsv
```

每个 seed 的原始评分写到 `scores/parent_<seed>.tsv`。`score_qc.py` 读取这些表，生成母本波动带 `baseline_bands.tsv`、配对表 `paired.tsv` 和汇总表 `summary_by_*.tsv`；`--controls` 的 P4A/P5A/P8A 结果另可在 `parent_101.tsv` 等原表中核对。先确认母本 MT/WT 方向、对照方向和重复波动带合理，再进入后续设计。

五链体系建议先做一次刚体分离检查：关闭分离后重排，将 D/E 一起平移到远离 A/B/C，比较分离前后总分差和同设置下 InterfaceAnalyzer 的方向与量级；正式批次恢复分离后重排。

论文的 Rosetta 计算给出 B 起点肽 P4A、P5A、P8A 约 `+1.7`、`+1.8`、`+1.5 REU`，P4 D→Y 约 `+5.0 REU`。本方案统一用 InterfaceAnalyzer 近似，只检查方向和量级，不能把这些 REU 换算为 μM。若 WT 劣势几乎全部来自未解开的 P4 Tyr 碰撞，或 B/U 选择性相反，先暂停排序，按第 7.3 节在安装 Schrödinger 的设备上做对称局部柔性复核；不要为得到预期次序而调权重。

---

## 4　单点设计与 ProteinMPNN 补充组合

### 4.1 人工选择位点

回到 9LLU 突变肽中心，首轮保留：

- αTyr32 = `D:32`
- αThr95 = `D:95`
- βThr98 = `E:99`
- βAsn55 = `E:56`

四者身份不变，允许侧链重排。检查两条 CDR3 以及接近 P4/P5 的 CDR1α、CDR2β，在距 P4/P5 侧链约 6 Å 内优先选 3–6 个侧链朝向肽或能支撑上述接触的位点；排除二硫键、维持转角的 Gly/Pro、保守框架和只面向 HLA 的位点。若合适位点少，按实际数量做。打开 PyMOL，逐位点写下预期作用；尤其注意 P5 同样存在于 WT，依赖 P5 的改造必须保留对 P4 构象的要求。

把审定的位点写入 `prep/sites.txt`（格式与 `shell.txt` 相同，例如 `D 31`）。以下生成单点清单并初筛：

```bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
cd "$P"
"$STD_PY" - <<'PY' > panels/single.txt
import json
ref = json.load(open("prep/ref.json"))
print("parent -")
for line in open("prep/sites.txt"):
    ch, pos = line.split()
    i = int(pos)
    assert ch in ("D","E") and 1 <= i <= len(ref[ch])
    assert (ch,i) not in {("D",32),("D",95),("E",99),("E",56)}
    old = ref[ch][i-1]
    assert old not in "CGP"
    for aa in "ASTNQHY":
        if aa != old:
            print(f"{ch}_{old}{i}{aa}", f"{ch}:{i}:{aa}")
PY
for s in $(seq 201 210); do
  "$PYROSETTA_PY" bin/score.py panels/single.txt "$s"
done
"$PYROSETTA_PY" bin/score_qc.py \
  --panel panels/single.txt --baseline-panel panels/parent.txt \
  --out analysis/score_qc/single
```

不要用 `python -O` 跳过脚本断言；断言用于拦截编号、链别和输入错误。单点筛选读取 `analysis/score_qc/single/summary_by_tag.tsv`：保留 B、U 两组 `mt_pass`、`sel_pass` 为 True 且无 `wt_risk` 的单点；如果在 B/U 某组中只在波动带内，只能列为机制对照。不得手工把单点分数相加；后续双点必须由 `score.py` 显式重算。

### 4.2 ProteinMPNN 设计组合

将 `prep/B.pdb` 复制到 `mpnn/in/B.pdb`，让整套 pMHC 与两条 TCR 链同时作为输入，只开放 `prep/sites.txt` 中的同一批位点。下面的解析器会按输入序列从 1 起算，若 N 端被截去会造成偏移；程序用解析序列与 `prep/ref.json` 的唯一匹配来生成固定位置掩码，若不唯一或含 `X` 就停止，改按已核实映射处理。

```bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
cd "$P"
cp prep/B.pdb mpnn/in/B.pdb
"$MPNN_PY" "$MPNN_HOME/helper_scripts/parse_multiple_chains.py" \
  --input_path "$P/mpnn/in" --output_path mpnn/parsed.jsonl
"$MPNN_PY" "$MPNN_HOME/helper_scripts/assign_fixed_chains.py" \
  --input_path mpnn/parsed.jsonl --output_path mpnn/chains.jsonl --chain_list "D E"
"$STD_PY" - <<'PY'
import json
ref = json.load(open("prep/ref.json"))
x, = [json.loads(s) for s in open("mpnn/parsed.jsonl")]
sites = {(c,int(i)) for c,i in map(str.split,open("prep/sites.txt"))}
fixed, seen = {}, set()
for c in "ABCDE":
    seq = x["seq_chain_"+c]
    assert seq and ref[c].count(seq)==1 and "X" not in seq
    offset = ref[c].index(seq)
    live = {i-offset for ch,i in sites if ch==c and 1<=i-offset<=len(seq)}
    seen.update((c,i+offset) for i in live)
    fixed[c] = sorted(set(range(1,len(seq)+1))-live)
    print(c, "designable:", sorted(live))
assert seen == sites and sites and all(c in "DE" for c,i in sites)
with open("mpnn/fixed.jsonl","w") as f:
    print(json.dumps({x["name"]:fixed}),file=f)
PY
"$MPNN_PY" "$MPNN_HOME/protein_mpnn_run.py" \
  --jsonl_path mpnn/parsed.jsonl --chain_id_jsonl mpnn/chains.jsonl \
  --fixed_positions_jsonl mpnn/fixed.jsonl --out_folder mpnn/out \
  --num_seq_per_target 64 --sampling_temp "0.1" --batch_size 1 --seed 37
```

从 `mpnn/out/seqs/` 读取设计链；按 FASTA 头和母本序列判定输出顺序。逐条回比，去掉母本、重复、掩码外变化和首轮超过两处替换的序列。若双点包含未单独评估的替换，先补单点。只有独立成立且空间上可能互补的单点才配成双点，并必须显式重算；不能把两个单点的分数相加当作双点结果。ProteinMPNN 序列似然不参与亲和力判定。

---

## 5　候选筛选、波动带和最终面板

对每个起点组、每个随机种子计算配对差值。令 `E` 为同一评分设置下的 `dG_separated`（越低越有利），`v` 为候选，`0` 为 4414A：

```text
ΔM = E(v, MT) - E(0, MT)
ΔW = E(v, WT) - E(0, WT)
ΔS = [E(v, WT) - E(v, MT)] - [E(0, WT) - E(0, MT)]
   = ΔW - ΔM
```

主要筛选标准：

1. **MT 改善**：B、U 两组 ΔM 中位数均低于各自母本负波动界，且各有至少 8/10 次 ΔM < 0；
2. **选择性不下降**：两组 ΔS 中位数均 ≥ 0；
3. **WT 未出现可重复改善**：若任一组 ΔW 持续为负且超过母本波动，单列为 WT 风险，即使 ΔS 为正也不优先；
4. 母本经验波动带为同起点、同肽的不同重复两两绝对差第 90 百分位；它只描述数值重复性，不是置信区间或模型误差上限；
5. 复查代表构象和不利构象：记录 P4/P5 距离及接触保留率、P8 变化、HLA 接触、界面埋藏面积、未满足极性原子和游离 TCR 局部应变；警惕只有游离受体被抬高造成的表观收益；
6. 若收益仅来自 HLA 接触或代价是肽锚点偏移、CDR 畸变、未补偿埋藏电荷，降低优先级。

将母本和入围者共约 5–10 个写入 `panels/final.txt`：首行 `parent -`，候选跨两个位点时用逗号连接且中间不留空格，例如 `v1 D:31:A,E:56:Q`。然后用 20 个未参与初筛的种子复算，并生成 AF3 输入：

```bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
cd "$P"
for s in $(seq 301 320); do
  "$PYROSETTA_PY" bin/score.py panels/final.txt "$s" --save
done
"$PYROSETTA_PY" bin/score_qc.py \
  --panel panels/final.txt --baseline-panel panels/parent.txt \
  --out analysis/score_qc/final
"$STD_PY" bin/inputs.py panels/final.txt
```

- `--save` 会把每个受体和起点/配体的重排坐标写入 `scores/`，文件名如 `scores/final_301/<tag>_B_MT.pdb`、`<tag>_U_Y_WT.pdb`；
- `score_qc.py` 生成 `analysis/score_qc/final/summary_by_tag.tsv`、`summary_by_start.tsv`、`paired.tsv`、`baseline_bands.tsv` 和 `deltas.png`。批量筛选以表中 `mt_pass_*`、`sel_pass_*`、`wt_risk_*`、`overall_pass` 为准；判据中的“至少 8/10 次 ΔM<0”在任意 n 上按 ≥80% 实现，20 个新种子时即至少 16/20；
- `inputs.py panels/final.txt` 会为每个候选生成 MT 和 WT 两份 AF3 JSON；
- 如果没有任何变体通过，保留母本和失败原因；波动带内的候选只能标为“机制对照”，不能报告为预计亲和力提高；
- REU 不能换算为 μM 或结合增强倍数。

---

## 6　TcrDesign 独立从头生成与分类

使用 Diao 等的配对 αβ 版本。先从仓库父目录 `/home/ubuntu/Code` 启动 TcrDesign（脚本硬编码相对路径 `TcrDesign/...`），并在同一工作副本内串行执行。先分别把母本 4414A 提交给 MT 与 WT 单样本模式，再运行带 HLA 的生成流程：

```bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
cd "$P"
(
  cd "$(dirname "$TCR_HOME")"   # /home/ubuntu/Code；仓库目录名必须为 TcrDesign
  test -f TcrDesign/tcrdesign.py
  mkdir -p TcrDesign/tmp
  for pep in VVPDEPPEV VVPYEPPEV; do
    "$TCR_PY" TcrDesign/tcrdesign_B.py -mode single \
      -alphav TRAV5 -alphaj TRAJ40 -alpha_cdr3 CAEISTSGTYKYIF \
      -betav TRBV5-4 -betaj TRBJ2-1 -beta_cdr3 CASSLGGTGGIYNEQFF \
      -epitope "$pep" -mhc HLA-A02:01 -seed 3407 \
      -predict_interaction False -cuda True > "$P/tcr/parent_$pep.log" 2>&1
  done
  "$TCR_PY" TcrDesign/tcrdesign.py -epitope VVPDEPPEV -mhc HLA-A02:01 \
    -gen_beta_num 30 -gen_alpha_num 100 -rank_threshold 100 -seed 3407 \
    -coding_seq False -cuda True -o "$P/tcr/generated" > "$P/logs/tcr.log" 2>&1
)
```

生成结果位于 `tcr/generated/VVPDEPPEV_HLA-A02:01.csv`。文件名中的 MHC 是原始等位基因名，不是伪序列。提取成对的 α/β CDR3、V/J、原始分数和预测类型；先按两条 CDR3 和 V/J 完全相同去重，再按配对 CDR3 相似性分簇，保留不同识别假设。

当前生成命令使用 `-coding_seq False`，因此不会对全部候选逐个启动 `stitchr`。本机已经安装并验证 `stitchr 1.3.1`；需要全长 αβ 序列时，优先在筛到少量候选后再重建：

```bash
# 仅对最终选定候选逐个重建；输出中取 >nt 与 >aa 段
"$STITCHR_BIN/stitchr" -v <V> -j <J> -cdr3 <CDR3> -sw
```

也可在候选已很少时把生成命令中的 `-coding_seq False` 改为 `True`。`env.sh` 已将 `STITCHR_BIN` 加入 `PATH`，TcrDesign 子进程能找到 `stitchr`。

### 6.1 Binding-batch 输入格式

TcrDesign 的 `example/Binding_batch_example.tsv` **没有表头**，每行 8 列制表符分隔：

```text
alphaV  alphaJ  alphaCDR3  betaV  betaJ  betaCDR3  antigen  MHC_pseudo
```

没有 label 列。第 8 列必须是 HLA 等位基因对应的**伪序列**，不是 `HLA-A02:01` 字符串。先写母本 MT/WT 两行并校验列数：

```bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
cd "$P"
PSEUDO_A2=$(awk '$1=="HLA-A02:01"{print $2; exit}' "$TCR_HOME/data/mhc_pseudo/mhc_all.dat")
printf 'TRAV5\tTRAJ40\tCAEISTSGTYKYIF\tTRBV5-4\tTRBJ2-1\tCASSLGGTGGIYNEQFF\tVVPDEPPEV\t%s\n' "$PSEUDO_A2" > "$P/tcr/pairs.tsv"
printf 'TRAV5\tTRAJ40\tCAEISTSGTYKYIF\tTRBV5-4\tTRBJ2-1\tCASSLGGTGGIYNEQFF\tVVPYEPPEV\t%s\n' "$PSEUDO_A2" >> "$P/tcr/pairs.tsv"
test "$(awk -F'\t' 'NR==1{print NF}' "$P/tcr/pairs.tsv")" = "8"
```

后续按同样 8 列格式追加候选、风险肽和自身肽。若候选只改变 CDR1/2 而 V/J 与 CDR3 不变，TcrDesign-B 看不到这个差异，不能把批量分类分数作为该类候选的排序依据。批量打分：

```bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
(
  cd "$(dirname "$TCR_HOME")"
  "$TCR_PY" TcrDesign/tcrdesign_B.py -mode batch -data_path "$P/tcr/pairs.tsv" \
    -seed 3407 -cuda True -o "$P/tcr/rescored.csv"
)
```

检查母本两条肽和 CDR3 是否在训练近邻中，记录命中和无法核实的部分；不要把两个表位间的百分位差当作能量差相减。MART-1 的训练/验证比例不能外推至 Y220D。

### 6.2 从头受体的序列输入

为每个保留的从头受体核验 V/J 拼接、成对 CDR3、框架与二硫键；取与母本可比的成熟胞外段，统一常数区背景，去信号肽和跨膜段。写入 `tcr/denovo.tsv`，无表头，每行三列制表符分隔：

```text
唯一ID    α蛋白序列    β蛋白序列
```

之后重新运行 `"$STD_PY" bin/inputs.py panels/final.txt`，`inputs.py` 会同时读取 `tcr/denovo.tsv` 为其生成 MT/WT 的 AF3 输入。从头受体先独立建模，不强行套 4414A 主链。

---

## 7　AF3 结构复核与 Schrödinger 外部复核

### 7.1 AlphaFold 3：单序列模式

本机没有 MSA 数据库，因此 `bin/inputs.py` 为五条链（A、B、C、D、E）全部显式写：

```json
{
  "templates": [],
  "unpairedMsa": "",
  "pairedMsa": ""
}
```

并使用 `"version": 3`、`modelSeeds` = `[11, 23, 37, 53, 71]`。不要只把肽链 MSA 置空，也不要把任何链写成“正常序列检索”。AF3 实际调用还必须：

- 在 `$AF3_HOME` 下运行；
- `PATH` 前置 `$AF3_HOME/hmmer/bin`；
- 设置 XLA 环境变量；
- 加 `--run_data_pipeline=False --max_template_date=9999-01-01 --db_dir="$AF3_DB_DIR"`；
- 显式加 `--num_diffusion_samples=1`，避免默认每个 seed 产生 5 个 diffusion sample（5 seeds × 5 samples = 25 个模型）。

先把母本 MT/WT 跑通，再提交其他候选；每轮使用新的空输出目录。下面先定义函数并运行母本：

```bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
cd "$P"
run_af3_job() {
  local j tag
  j=$(realpath "$1")
  tag=$(basename "$j" .json)
  if [ -e "$P/af3/out/$tag" ]; then
    echo "output directory exists: $P/af3/out/$tag" >&2
    return 1
  fi
  (
    cd "$AF3_HOME"
    export PATH="$AF3_HOME/hmmer/bin:$PATH"
    export XLA_FLAGS="--xla_gpu_enable_triton_gemm=false"
    export XLA_PYTHON_CLIENT_PREALLOCATE=true
    export XLA_CLIENT_MEM_FRACTION=0.95
    "$AF3_PY" run_alphafold.py \
      --json_path="$j" \
      --model_dir="$AF3_MODEL_DIR" \
      --db_dir="$AF3_DB_DIR" \
      --output_dir="$P/af3/out/$tag" \
      --max_template_date="9999-01-01" \
      --run_data_pipeline=False \
      --num_diffusion_samples=1
  ) > "$P/logs/$tag.af3.log" 2>&1
}
for j in af3/in/parent_{MT,WT}.json; do run_af3_job "$j"; done
```

结果检查通过后，在同一 shell 中接着运行其余候选：

```bash
# run_af3_job 已在同一 shell 中定义
for j in af3/in/*.json; do
  case "$j" in af3/in/parent_MT.json|af3/in/parent_WT.json) continue ;; esac
  run_af3_job "$j"
done
```

结果位置与解读：

- 每个 seed/sample 的模型和置信度在 `af3/out/<tag>/seed-<seed>_sample-<i>/` 下，文件名为 `<tag>_seed-<seed>_sample-<i>_model.cif` 与 `_confidences.json`；
- 根目录 `<tag>_model.cif` 只是所有 seed/sample 中 `ranking_score` 最高的一个，不是跨 seed 汇总；
- 全量排序在 `<tag>_ranking_scores.csv`；
- 按 HLA 平台叠合每个 seed/sample 的模型与 9LLU，检查肽走向、P2/P9 锚定、Vα/Vβ 方位、CDR3 界面 RMSD 和 P4/P5 接触恢复；
- 从 `_confidences.json` 的 `token_chain_ids`、`token_res_ids` 和 `pae` 矩阵取出肽 P4/P5 与接触 CDR 的双向 PAE 子矩阵，分方向记录中位数；同时看 `chain_pair_iptm`、冲突与局部置信度；
- 每个 seed 先汇总内部 sample，再统计跨 seed 一致性。母本 MT 也不能复现原界面时，AF3 在此体系只能提示结构不确定性；WT 置信度低也不能证明没有结合。

每完成一批 AF3 运行后，立即执行第 7.2 节的 `bin/af3_qc.py`，用自动生成的表格和 pLDDT/PAE 图核对上述项目，再决定是否进入候选比较。

### 7.2 AF3 结构 QC、pLDDT/PAE 可视化与 PyMOL 检查

以下做法吸收自 `/home/ubuntu/Code/26-12-10/tutorial.md`：单序列预测后必须保存可复算的 QC 图、表和对齐脚本，而不是只看根目录最高分模型；但针对五链 TCR–pMHC 复合物，把教程的单链整体 RMSD/平均 pLDDT 改为分链、分段和界面指标。

#### 7.2.1 批量生成 pLDDT、PAE、接触指标和 QC 表

在 AF3 至少完成母本 MT/WT 后（其余候选可随后追加后重跑）：

```bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
cd "$P"
"$PYROSETTA_PY" bin/af3_qc.py af3/out --out analysis/af3_qc
```

对每个 `af3/out/<tag>/seed-<seed>_sample-<i>/` 输出到 `analysis/af3_qc/<tag>/seed-<seed>_sample-<i>/`：

- `plddt.png`：按 CA 原子 B-factor 绘制的分链 pLDDT 曲线/散点；颜色阈值采用教程的 AlphaFold 配色（>90、70–90、50–70、<50）；C 链标出 P4/P5/P8，D/E 链标出 `D:32`、`D:95`、`E:56`、`E:99`；
- `pae.png`：PAE 热图，标出 A–E 链边界；
- `contacts.tsv`：与 P4/P5/P8 在 4.0 Å 内接触的 TCR 残基及各肽位点最小距离（无接触时不写该文件）。

同时生成：

- `analysis/af3_qc/qc_models.tsv`：每模型一行，包含分链 pLDDT 中位数/最小值、`C_P4_plddt`、`C_P5_plddt`、`C_P8_plddt`、两条 CDR3 区 pLDDT、关键位点 pLDDT、与 P4/P5/P8 4 Å 接触的 TCR 残基数、P4/P5 对全部 D/E 及接触 CDR 的双向 PAE 中位数（C→D/E 与 D/E→C 分列）、`iptm`、`ptm`、`ranking_score`、`has_clash`、`fraction_disordered`、`iptm_CD`、`iptm_CE`、`iptm_DE`；
- `qc_by_seed.tsv`：同一 seed 内不同 sample 的中位数汇总；
- `qc_summary.tsv`：同一 tag 跨 seed 的中位数汇总。

解读规则：

1. **pLDDT**：教程的“单体平均 pLDDT >80”不能直接作为五链复合物阈值；整复合物平均分会被 HLA 高置信度区掩盖。必须看 C 链和接触 CDR 的分段值，并与母本 MT/WT 比较；P4/P5/P8 或接触 CDR 在多个 seed 中低置信度（例如明显低于 70）记为结构不确定警告，不因其他链高分而忽略。
2. **PAE**：分别记录 C→D/E 和 D/E→C 中位数，越低越好；与母本和跨 seed 分布比较，不能把 PAE 直接换算成亲和力或结合概率。
3. **接触**：4.0 Å 非氢重原子唯一残基对；对照 9LLU 组装结构中的关键接触（如 `D:32`、`D:95`、`E:56`、`E:99` 与 P4/P5）是否恢复，并记录 P8 锚定/接触是否漂移。
4. **模型排序**：不要只用根目录 `<tag>_model.cif` 或单一 `ranking_score`；结合 `qc_models.tsv`、`qc_by_seed.tsv`、PAE 双向中位数、接触恢复和 PyMOL 叠合结果综合判断。WT 的 AF3 低置信度不能证明“不结合”。

#### 7.2.2 PyMOL HLA 平台对齐、RMSD 和会话

对母本和入选候选的代表性模型（或全部模型分批）运行：

```bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
cd "$P"
"$PYMPL_PY" bin/pymol_af3_qc.py --ref prep/B.pdb \
  --models <space-separated model.cif paths> \
  --out analysis/af3_qc/pymol
```

脚本用 PyMOL 将模型的 HLA A 链工作编号 2–181 的 Cα 对齐到 `prep/B.pdb`（即教程中 `extra_fit`/`cealign` 思想的受限版本），并为每个模型保存带链配色、P4/P5/P8 sticks 的 `.pse` 会话到 `analysis/af3_qc/pymol/<label>/<label>.pse`，写入 `analysis/af3_qc/pymol/pymol_metrics.tsv`，包含：

- `hla_A_CA_RMSD` 与 `hla_A_n_CA`：平台对齐质量检查；若 `hla_A_CA_RMSD` 明显偏大（例如 >1.5 Å）先检查链名、编号和模型是否完整，不要直接比较下游 RMSD；
- `peptide_CA_RMSD`、`P4_CA_deviation`、`P5_CA_deviation`、`P8_CA_deviation`：相对 9LLU 的肽和关键位点偏差；
- `alpha_CDR3_CA_RMSD`、`beta_CDR3_CA_RMSD`：两条 CDR3 相对参考的构象变化；
- `session`：可在 PyMOL 中打开的 `.pse` 路径。

教程的 `<2.0 Å` 单体整体 RMSD 和 `<1.5 Å` motif RMSD 只作为单链折叠的参考；本项目的阈值应基于母本重复、B/U 起点差异和候选相对母本的变化范围，不能照搬为复合物通过/失败线。所有 RMSD 均需与 `af3_qc.py` 的 pLDDT/PAE/接触结果和 PyRosetta 评分一起看。

### 7.3 Schrödinger 外部复核：导出文件与操作步骤

**以下步骤不在 BT1054 上执行。** 需要把选定文件传到另一台安装 Maestro/Prime/Desmond 的设备，并在交接日志记录 Schrödinger 版本、Protein Preparation Wizard 的端基、质子化、H-bond 网络和力场设置。

#### 需要从 BT1054 导出的文件

全部路径相对 `$P=/home/ubuntu/Public/djy-pd10-proj`：

| 类别 | 必须/按需导出 | 用途 |
|---|---|---|
| 起始复合结构 | `prep/B.pdb`；`prep/U_D.pdb`；`prep/U_Y.pdb` | B/U 两组 MT/WT 起点；在 Maestro 中检查局部柔性和接触 |
| 参考映射与约束 | `prep/ref.json`；`prep/residue_map.tsv`；`prep/alignment.tsv`；`prep/assembly.tsv`；`prep/shell.txt`；`prep/sites.txt` | 解释工作编号、对称组装、固定侧链范围、设计/关注位点 |
| 候选定义 | `panels/final.txt` | 母本/候选 ID 与 `D:31:A,E:56:Q` 之类的变更定义 |
| 评分 QC 产物 | `analysis/score_qc/parent/baseline_bands.tsv`；`analysis/score_qc/final/summary_by_tag.tsv`、`summary_by_start.tsv`、`paired.tsv`、`deltas.png` | 传递配对差值、波动带、验收结果和图形复核 |
| PyRosetta 代表构象 | 从 `scores/` 导出选定的 `--save` PDB，例如 `scores/final_301/<tag>_B_MT.pdb`、`<tag>_U_Y_WT.pdb` | 在 Prime 中做局部主链/侧链柔性复核 |
| AF3 代表构象 | 仅导出选中的 `af3/out/<tag>/seed-<seed>_sample-<i>/<tag>_seed-<seed>_sample-<i>_model.cif`（以及需要的 `_confidences.json`、`_summary_confidences.json`、`<tag>_ranking_scores.csv`） | 对 AF3 对接姿态、从头受体和 TM 接触网络复核；不要只导出根目录单一最高分 `<tag>_model.cif` |
| AF3 QC 产物 | `analysis/af3_qc/qc_models.tsv`、`qc_by_seed.tsv`、`qc_summary.tsv`；选中的 `analysis/af3_qc/<tag>/seed-<seed>_sample-<i>/plddt.png`、`pae.png`、`contacts.tsv`；`analysis/af3_qc/pymol/pymol_metrics.tsv` 及选中的 `pymol/<label>/<label>.pse` | 同时携带 pLDDT/PAE/接触表和可复算的 PyMOL 对齐结果 |
| 从头候选定义（若有） | `tcr/denovo.tsv`；`tcr/pairs.tsv`；必要时 `tcr/generated/*.csv` | 提供从头 αβ 序列、TcrDesign 分类和风险肽背景 |
| 溯源与配置 | `env.sh`；`logs/repos.tsv`；`logs/structures.sha256`；`logs/tool_versions.txt` | 记录仓库版本、结构哈希、环境与工具版本 |

建议先把可能交付的相对路径写入 `handoff_candidates.txt`，只保留实际存在的文件，再追加选中的代表构象/图表后打包：

```bash
source /home/ubuntu/Public/djy-pd10-proj/env.sh
cd "$P"
cat > handoff_candidates.txt <<'EOF'
prep/B.pdb
prep/U_D.pdb
prep/U_Y.pdb
prep/ref.json
prep/residue_map.tsv
prep/alignment.tsv
prep/assembly.tsv
prep/shell.txt
prep/sites.txt
panels/final.txt
tcr/denovo.tsv
tcr/pairs.tsv
analysis/score_qc/parent/baseline_bands.tsv
analysis/score_qc/final/summary_by_tag.tsv
analysis/score_qc/final/summary_by_start.tsv
analysis/score_qc/final/paired.tsv
analysis/score_qc/final/deltas.png
analysis/af3_qc/qc_models.tsv
analysis/af3_qc/qc_by_seed.tsv
analysis/af3_qc/qc_summary.tsv
analysis/af3_qc/pymol/pymol_metrics.tsv
env.sh
logs/repos.tsv
logs/structures.sha256
logs/tool_versions.txt
EOF
while IFS= read -r f; do
  [ -f "$f" ] && echo "$f"
done < handoff_candidates.txt > handoff_files.txt
# 再把选中的 scores/...pdb、af3/out/...cif、_confidences.json、ranking_scores.csv、
# analysis/af3_qc/... plddt.png/pae.png/contacts.tsv 和 pymol/<label>/<label>.pse 追加到 handoff_files.txt
tar -czf ../schrodinger_handoff_$(date +%Y%m%d).tar.gz -T handoff_files.txt
sha256sum ../schrodinger_handoff_*.tar.gz > ../schrodinger_handoff.sha256
```

#### 在 Schrödinger 设备上的操作

1. **导入与核对**：在 Maestro 中打开 `prep/B.pdb`、`prep/U_D.pdb`、`prep/U_Y.pdb` 及选中的候选构象；核对链 A–E、C 链 1–9、工作编号与 `ref.json` 一致；确认无结晶添加物和非共有水。若使用 AF3 mmCIF，先按 HLA 平台叠合到 9LLU，检查肽 P2/P9 和 TCR 方位后再进入能量最小化。
2. **Protein Preparation Wizard**：对同一配对体系统一使用相同设置，依次做 bond order assignment、加氢、端基处理、指定 pH/质子化状态、优化 H-bond 网络（按设备上实际菜单/程序版本操作）；记录力场、pH、端基方式和所有选项。对 MT 与 WT 必须对称处理，不能只对其中一条肽优化。
3. **Prime 局部优化**：以 `prep/shell.txt`、`prep/sites.txt` 和候选实际接触区为依据，对 P4/P5 及相邻 CDR 的选定侧链和局部主链放松；对 MT 与 WT 使用相同弱位置约束和可动范围，避免为消除 P4 Tyr 碰撞而单独放松 WT。重点检查：
   - P4 Tyr 能否避开 βThr98（`E:99`）；
   - P5 Glu 能否回到 HLA Arg65 方向；
   - P2/P9 锚定、肽两端和 CDR3β 退让是否合理；
   - 突变型新增接触在解除局部约束后是否仍存在。
4. **Desmond（可选）**：对每个候选与母本分别在 B/U 起点做独立重复，预先规定平衡段、生产段和统计窗口；按轨迹分别报告接触占有率、关键氢键和构象分布。短轨迹保持结合或一次 MM-GBSA 降低不足以证明亲和力提高。
5. **回传结果**：至少回传优化后的结构（PDB/mmCIF 或 Maestro 可读格式）、每个候选/母本 × MT/WT × B/U 的能量与接触表、Protein Preparation Wizard 和 Prime 设置、Desmond 重复次数/时长/统计窗口及接触占有率；同时记录 Schrödinger 版本、力场和运行日志。

Schrödinger 结果回传到 BT1054 后，在同一编号映射和同一评分口径下与第 5 节的最终结果对照；不能把 Schrödinger 的势能直接与 PyRosetta REU 数值混加。

---

## 8　自身肽对照与实验交接

### 8.1 HLA Ligand Atlas 正常组织肽

在 HLA Ligand Atlas 按 HLA-A*02:01 和正常组织收集有呈递证据的九肽，记录访问日期、数据库版本、组织、来源蛋白和等位基因归属证据。对照分三组：

1. 中央表面与 MT/WT 相似的肽；
2. 与候选新接触位点匹配的肽；
3. 一组无关 HLA-A*02:01 肽。

把母本放进每一批对照，用第 6 节批量模式初筛；对可疑肽和结构近邻做配对建模。风险肽按同样的 8 列格式追加到 `tcr/pairs.tsv`，第 8 列仍是 MHC 伪序列。若候选在多种自身肽上都获得类似 HLA 侧收益，或任何正常组织肽反复形成相同识别网络，单列风险并暂停优先推荐；未检出命中不能排除交叉反应。

### 8.2 交付实验组的表格与判据

交付表写到 `analysis/final_candidates.tsv`，每一行对应一对 αβ 链，至少写明：

- 候选 ID、来源（主线/从头）、完整配对氨基酸序列、构建体边界和位点映射；
- 相对 4414A 的差异；
- B、U 两组 ΔM、ΔW、ΔS 的中位数与四分位距（来自 `analysis/score_qc/final/summary_by_start.tsv`）；
- 各 seed 接触复现情况、AF3 pLDDT/PAE 摘要（来自 `analysis/af3_qc/qc_by_seed.tsv`、`qc_summary.tsv`）、PyMOL 对齐指标（`analysis/af3_qc/pymol/pymol_metrics.tsv`）、代表结构路径、WT 风险肽和自身肽风险；
- 一句可证伪的机制预测。

主线与从头组分列，均保留 4414A。实验组优先在一致构建体下比较单价 MT/WT 结合，再分别评价外加肽反应、内源加工呈递和正常自身肽交叉反应。**计算阶段的结论仅限结构可行性与送测优先级；亲和力提高和选择性保留必须实测。**

---

## 附：已保存脚本的调用接口与执行路线图

无需在 protocol 中重复粘贴脚本源码；文件已位于 `$P/bin/`：

- `"$PYMPL_PY" bin/prep_starts.py [--outdir prep]`
  - 读取 `raw/9LLU.cif`、`raw/21GJ.cif`、`raw/21EX.cif` 和 `prep/ref.json`；
  - 按第 2 节做 9LLU 晶体学对称组装，清除非蛋白/氢/替代构象，重编号并写 `prep/B.pdb`、`prep/U_D.pdb`、`prep/U_Y.pdb`；
  - 写 `prep/residue_map.tsv`、`prep/alignment.tsv`、`prep/assembly.tsv`；肽–TCR 接触断言失败会直接停止。
- `"$PYMPL_PY" bin/pymol_af3_qc.py --ref prep/B.pdb --models <model.cif...> --out analysis/af3_qc/pymol`
  - 以 HLA A 链工作编号 2–181 Cα 对齐每个模型到 9LLU；
  - 输出 `pymol_metrics.tsv`（平台/肽/P4/P5/P8/CDR3 RMSD）及每个模型的 `.pse` 会话。
- `"$PYROSETTA_PY" bin/score_qc.py --panel <panel.txt> [--baseline-panel panels/parent.txt] --out <dir>`
  - 自动读取 `scores/<panel>_<seed>.tsv`，计算母本波动带、ΔM/ΔW/ΔS、IQR/中位数、≥80% 负向比例和 `mt_pass`/`sel_pass`/`wt_risk`/`overall_pass`；
  - 输出 `baseline_bands.tsv`、`paired.tsv`、`summary_by_start.tsv`、`summary_by_tag.tsv`、`deltas.png`（有 `--controls` 数据时另有 `controls_summary.tsv`）。
- `"$PYROSETTA_PY" bin/af3_qc.py <af3/out 或单 tag 目录> --out analysis/af3_qc`
  - 解析每个 `seed-<seed>_sample-<i>` 的模型/置信度 JSON，输出分链 pLDDT 图、PAE 热图、接触表和跨模型/跨 seed 汇总。
- `bin/inputs.py`
  - 无参数：按 `raw/*.fa` 校验并写出 `prep/ref.json`；
  - 给定候选面板（如 `panels/final.txt`）：为每个候选写出 MT/WT 的 AF3 JSON 到 `af3/in/`，并读取 `tcr/denovo.tsv`（若存在）；
  - 所有 AF3 JSON 均使用五链空 MSA + 空模板和 `version: 3`。
- `bin/score.py PANEL SEED [--controls] [--save]`
  - `PANEL`：`parent.txt`、`single.txt` 或 `final.txt`；
  - `--controls`：加入母本肽 P4A/P5A/P8A 对照；
  - `--save`：把重排后 PDB 写到 `scores/<panel>_<seed>/`；
  - 必须通过 `"$PYROSETTA_PY"` 调用，不要用 `python -O`。

### 执行路线图（逐项检查后再进入下一项）

- [ ] **0. 环境**：`source $PROJ/env.sh`；确认 `$P == $PROJ`；查看 `logs/tool_versions.txt`。
- [ ] **1. 预处理**：运行 `"$PYMPL_PY" bin/prep_starts.py`；`alignment.tsv` 中 HLA A 的 `rmsd_after_A` 应明显小于拟合前，`assembly.tsv` 的链操作已记录；用 PyMOL 人工检查 P2/P4/P5/P8/P9 和链编号。
- [ ] **2. 基准接触与 shell**：运行第 3.1 节代码；`analysis/prep_contacts.tsv` 中 `B` 的 TCR–肽残基对不为 0；`prep/shell.txt` 含 `C:4`、`C:5`、`C:8`。
- [ ] **3. 母本评分**：`score.py panels/parent.txt`（种子 101–110，`--controls`）→ `score_qc.py --panel panels/parent.txt --out analysis/score_qc/parent`；检查 `baseline_bands.tsv` 和对照方向。
- [ ] **4. 单点与 MPNN**：审定 `prep/sites.txt` → 生成 `panels/single.txt` → 种子 201–210 评分 → `score_qc.py --panel panels/single.txt --baseline-panel panels/parent.txt --out analysis/score_qc/single`；再运行第 4.2 节 MPNN 固定位点设计。
- [ ] **5. 最终面板**：写 `panels/final.txt`（母本+入围者约 5–10 个）→ 种子 301–320 `--save` → `score_qc.py --panel panels/final.txt --baseline-panel panels/parent.txt --out analysis/score_qc/final` → `inputs.py panels/final.txt`。
- [ ] **6. 从头分类**：TcrDesign 单样本/生成、`pairs.tsv` batch、最终选定候选 `stitchr` 重建、清洗后写 `tcr/denovo.tsv`，再运行 `inputs.py panels/final.txt` 补 AF3 JSON。
- [ ] **7. AF3 与 QC**：母本 MT/WT 先跑通 → 其余候选 → `af3_qc.py af3/out --out analysis/af3_qc` → 对代表模型运行 `pymol_af3_qc.py`；检查 `qc_summary.tsv`、双向 PAE、pLDDT 分段和 PyMOL RMSD。
- [ ] **8. Schrödinger 与交付**：按第 7.3 节打包导出并在另一设备复核；回传后按第 8 节完成 HLA Ligand Atlas 自身肽对照、`analysis/final_candidates.tsv` 和实验交接说明。

