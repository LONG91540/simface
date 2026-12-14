<div align="center">

# simface

**跨种属 binder 设计前的界面相似度预检**

输入一个 PDB，告诉你这个靶点的结合面在别的物种里像不像，
并把相似位点标成红色。

[![Python](https://img.shields.io/badge/python-3.8%2B-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Tests](https://img.shields.io/badge/tests-12%20passed-brightgreen.svg)](tests/)
[![Dependencies](https://img.shields.io/badge/deps-numpy%20%7C%20scipy%20%7C%20matplotlib-informational.svg)](#安装)

</div>

---

## 这个工具解决什么问题

设计一个 binder，只做人源结构。换成猕猴、小鼠、狗，还能不能结合？

能结合的概率与**界面相似度**高度相关。本工具把这件事变成一个可计算的分数：

```
S = 0.5 × S_identity + 0.5 × S_chem
```

- `S_identity`：界面残基在物种里是否与人类相同
- `S_chem`：不同时，替换的氨基酸理化性质有多接近（按 ΔASA×保守度 加权）

在 4 套独立数据（477 个种属点）上，S 与跨种属保留率的相关系数为 **0.767–0.959**。

**在动手设计之前跑一次**，可以避免在注定失败的物种上浪费几周。

---

## 目录

- [安装](#安装)
- [30 秒上手](#30-秒上手)
- [三种输入模式](#三种输入模式)
- [输出文件](#输出文件)
- [配色约定](#配色约定)
- [命令行参数](#命令行参数)
- [算法细节](#算法细节)
- [验证结果](#验证结果)
- [如何解读 S](#如何解读-s)
- [局限](#局限)
- [常见问题](#常见问题)
- [引用](#引用)

---

## 安装

```bash
git clone https://github.com/<your-name>/simface.git
cd simface                 # 必须进入仓库目录再运行
pip install -e .
```

或者不安装，直接跑：

```bash
pip install -r requirements.txt
python -m simface --help
```

依赖只有三个：`numpy`、`scipy`、`matplotlib`。
**不需要 GPU、不需要 Docker、不需要 PyMOL、不需要联网**（除非用 `--fetch-uniprot`）。

> Windows 上如果 `simface` 命令找不到，先用 `python -m simface`；
> 或把 `%LOCALAPPDATA%\Programs\Python\PythonXX\Scripts` 加进 PATH。

环境验证记录（依赖冲突、numpy 2.x、Python 版本）见 [VERIFICATION.md](VERIFICATION.md)。

---

## 30 秒上手

仓库自带一个 PD-L1 复合物的例子：

```bash
simface -i examples/pdl1_complex.pdb \
        --target-chain A --binder-chain B \
        --orthologs examples/pdl1_orthologs.json \
        -o out/
```

输出：

```
界面相似度预检  simface 1.1.0
  输入      pdl1_complex.pdb
  模式      complex (contact 4.0 A)
  靶点链    A（15 个界面残基）

  物种           S_identity   S_chem        S  判断
  --------------------------------------------------------------------
  human            1.000    1.000    1.000  高度相似，跨种属成功率预期高
  rhesus           1.000    1.000    1.000  高度相似，跨种属成功率预期高
  marmoset         1.000    1.000    1.000  高度相似，跨种属成功率预期高
  rabbit           0.733    0.893    0.813  较相似，多数设计可用
  rat              0.733    0.850    0.792  中等，建议单独验证
  mouse            0.667    0.819    0.743  中等，建议单独验证
  pig              0.600    0.821    0.710  中等，建议单独验证
  dog              0.600    0.783    0.692  偏低，预计多数设计失效
```

一句话结论：**这个 binder 换到猕猴几乎无损失，换到狗预计七成失效。**

---

## 三种输入模式

### 1. 复合物（已设计，检查跨种属可行性）

```bash
simface -i design.pdb --target-chain A --binder-chain B \
        --orthologs orthologs.json -o out/
```

界面残基 = 靶点上距 binder < 4.0 Å 的残基，权重用真实 ΔASA。

### 2. 单链（设计前，挑保守表位）

```bash
simface -i target.pdb --target-chain A \
        --orthologs orthologs.json -o out/ --surface-min-rel 0.25
```

没有 binder 时用暴露表面（相对 SASA ≥ 0.25）代替界面。
适合在选题阶段判断"这个靶点在这几个物种里值不值得做"。

### 3. 自动抓序列

```bash
simface -i target.pdb --target-chain A \
        --fetch-uniprot Q15116 \
        --fetch-species rhesus,mouse,rat,rabbit,dog \
        -o out/ --save-orthologs pdl1_orthologs.json
```

会先从 UniProt 取人源序列，再按基因名到各物种里检索同源序列。
`--save-orthologs` 把抓到的序列存下来，下次可直接复用。

> 该功能依赖 UniProt 的基因注释。若某物种取不到（如非模式生物），
> 会明确提示，此时请手动提供 FASTA。

### 批量

```bash
simface --batch designs/ --target-chain A --binder-chain B \
        --orthologs orthologs.json -o out/ --pattern "*.pdb"
```

每个 PDB 一个子目录，另生成 `out/batch_summary.csv` 汇总所有结果。

---

## 输出文件

```
out/
├── S_summary.csv               每个物种的 S_identity / S_chem / S
├── residue_similarity.csv      逐残基明细（最有用的一列：谁和谁不同）
├── run_info.txt                本次运行参数
├── similarity_summary.png      二维汇总：热图 + 柱状图
├── structure_png/<物种>.png    三维预览（无需 PyMOL）
├── similarity_<物种>.pdb       B-factor 列 = 相似度
└── color_<物种>.pml            PyMOL 着色脚本
```

### residue_similarity.csv

| 列 | 含义 |
|---|---|
| `species` | 物种 |
| `residue` | 靶点残基编号 |
| `aa_human` / `aa_species` | 人源 / 物种在该位置的氨基酸 |
| `aligned` | 该位置是否成功比对（0/1） |
| `same` | 是否相同（0/1） |
| `kernel` | 理化相似度（0–1），用于着色 |
| `dASA` | 该残基被 binder 掩埋的面积（Å²） |
| `cons` | 该位点在所有物种中的保守度 |

### 在 PyMOL 里看

```bash
pymol out/color_mouse.pml
```

脚本会自动把界面残基按相似度上色，非界面残基保持灰色。

---

## 配色约定

**红 = 相似，蓝 = 不相似。** 二维图、三维图、PyMOL 三处使用同一套色表。

| 相似度 | 颜色 | RGB |
|---|---|---|
| 1.00 | 纯红 | (255, 38, 38) |
| 0.75 | 浅红 | (255, 147, 147) |
| 0.50 | 白 | (255, 255, 255) |
| 0.25 | 浅蓝 | (147, 147, 255) |
| 0.00 | 纯蓝 | (38, 38, 255) |

---

## 命令行参数

| 参数 | 默认 | 说明 |
|---|---|---|
| `-i, --input` | — | 单个 PDB |
| `--batch` | — | 目录批量模式 |
| `--target-chain` | 必填 | 靶点链 |
| `--binder-chain` | 无 | binder 链；省略则用暴露表面 |
| `--orthologs` | — | JSON：`{物种: 序列}` |
| `--species` + `--species-seq` | — | 逐物种给 FASTA |
| `--fetch-uniprot` | — | 人源编号，自动抓同源序列 |
| `--fetch-species` | rhesus,mouse,rat,rabbit,dog | 抓取目标物种 |
| `--save-orthologs` | — | 保存抓到的序列 |
| `--cutoff` | 4.0 | 界面接触阈值（Å） |
| `--surface-min-rel` | 0.25 | 无 binder 时的相对 SASA 下限 |
| `--weighted-identity` | 关 | S_identity 改为 ΔASA 加权 |
| `--no-pdb` / `--no-figure` / `--no-render` | 关 | 跳过对应输出 |

---

## 算法细节

### 1. 界面残基

```python
distance(target_atom, any_binder_atom) < cutoff   # 默认 4.0 Å
```

### 2. ΔASA（Shrake–Rupley）

分别计算游离靶点与复合物的逐残基 SASA，取差值：

```
ΔASA_i = SASA_i(free) − SASA_i(complex)
```

200 个球面采样点，探针半径 1.4 Å，只算重原子。纯 numpy 实现，无外部依赖。

### 3. 理化相似度核

```
c(a,b) = exp( −‖φ(a)−φ(b)‖² / σ² )，σ = 0.35
```

`φ` 是三维归一化性质向量：

| 维度 | 来源 | 归一化 |
|---|---|---|
| 疏水性 | Kyte–Doolittle (1982) | (x+4.5)/9 |
| 侧链体积 | Zamyatnin | x/72 |
| 净电荷 | 形式电荷 | (x+1)/2 |

相同残基直接返回 1.0。

### 4. 保守度

```
cons_i = 提供物种中在该位点与人源相同的比例
```

### 5. 组合

```
S_identity = mean(same_i)                      # 默认等权
S_chem     = Σ(ΔASA_i · cons_i · c_i) / Σ(ΔASA_i · cons_i)
S          = 0.5·S_identity + 0.5·S_chem
```

> `--weighted-identity` 可把 `S_identity` 也改成 ΔASA 加权。
> 两者在论文数据上差别 < 0.01，默认等权是为了与主结果一致。

---

## 验证结果

在四套独立数据上，S 与跨种属保留率（i_pae < 10 Å 的比例）的相关系数：

| 数据集 | 靶点 | 种属 | n | Pearson r |
|---|---|---|---|---|
| RFdiffusion 已发表集 | 5 | 6 | 30 | **0.917** |
| 自建面板 | 9 | 22 | 147 | **0.767** |
| PD-L1 官方流程 | 1 | 7+1 | 8 | **0.956** |
| IFNAR2 官方流程 | 1 | 5+1 | 6 | **0.939** |

本工具在示例上的输出与论文数值最大相差 0.016（差异来自序列比对实现）。

### 这个分数在什么范围内有效

S 的预测力**全部来自种属之间**：

| 层面 | 相关系数 | 说明 |
|---|---|---|
| 种属之间（换物种） | r = −0.92 | 强 |
| 种属内部（换设计） | r = −0.19 | 弱 |

**所以 S 是"这个种属能不能做"的准入指标，不是"哪条设计更好"的优选指标。**

同一种属内比较设计优劣，请看接触残基数与错配残基数。

---

## 如何解读 S

| S | 含义 | 建议 |
|---|---|---|
| ≥ 0.90 | 高度相似 | 直接做 |
| 0.80–0.90 | 较相似 | 多数设计可用 |
| 0.70–0.80 | 中等 | 先小批量验证 |
| 0.60–0.70 | 偏低 | 预计多数失效 |
| < 0.60 | 低 | 换表位或换靶点 |

这些区间来自实测的保留率分布，**不是绝对阈值**——
不同靶点的基线保留率差异很大（PD-L1 约 82%，IFNAR2 约 22%）。

---

## 局限

1. **需要物种序列**。工具不做同源序列判定，`--fetch-uniprot` 只是按基因名检索，
   可能拿到旁系同源或不同异构体。关键物种请人工核对。
2. **界面依赖输入结构**。若 PDB 是 AlphaFold 预测模型，界面位置可能不准，
   导致 S 偏高。
3. **B-factor 会被覆盖**。`similarity_*.pdb` 中界面残基的 B-factor 被换成相似度，
   原始 pLDDT 丢失，需要保留请用原文件。
4. **不做能量计算**。S 是序列+几何的相似度，不是结合自由能。
5. **单链模式的 S 偏高**。没有 binder 时用整个暴露表面计算，
   比真实界面保守，仅用于选题阶段的粗筛。

---

## 常见问题

**Q：为什么 human 的 S 一定是 1.0？**
A：人源与人源比较，两项都是 1.0。这一行只用于图表对照，
不构成验证——设计本身已经按人源筛选过了。

**Q：为什么我的靶点所有物种 S 都 > 0.95？**
A：要么这个界面确实高度保守，要么输入结构不对（例如给的是人源序列却当成别的物种）。
检查 `residue_similarity.csv` 里 `same` 列是否全为 1。

**Q：界面残基太少怎么办？**
A：若接触残基 < 5 个，S 不稳定。检查 binder 是否真的贴合的，
或把 `--cutoff` 放宽到 5.0 Å。

**Q：能算多个 binder 吗？**
A：可以，用 `--batch`。每个 PDB 独立算一套。

**Q：支持 mmCIF 吗？**
A：目前只支持 PDB。用 `pdb-tools` 或 PyMOL 转换：
`pymol -cq model.cif -d "save model.pdb"`。

**Q：`import simface` 报 `no attribute '__version__'`？**
A：你在克隆目录的**上一级**运行了 Python。Python 先看到同名文件夹，
把它当成空的命名空间包。`cd` 进仓库目录即可，或直接用 `simface` 命令。

**Q：装了以后命令找不到？**
A：`pip install --user -e .` 时脚本会装到用户目录，检查 PATH；
或直接用 `python -m simface`。

---

## 引用

若本工具对你的工作有帮助，请引用：

```bibtex
@software{simface2026,
  title  = {simface: interface similarity pre-flight check for cross-species binder design},
  year   = {2026},
  note   = {https://github.com/<your-name>/simface}
}
```

算法与验证数据见配套论文（界面相似度 S 的定义、阈值选择与适用边界）。

---

## 许可

MIT License，见 [LICENSE](LICENSE)。
