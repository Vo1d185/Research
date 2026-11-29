# ppiscreen_01:用 PPIscreenML 替换 PLM-interact 作为 S(预注册计划)

写于 2026-11-27,**任何正式运行之前**。距离核保持不变,只换 S 的来源。

代码:`ppiscreen.py`(新)、`test_ppiscreen.py`(新);沿用 `exp2x.py`、`stage2.py`、`stage2_s.py`、`plans.py`,不改动。
环境:`ppiscreen`(新建,见 README.md);折叠用 ColabFold,特征用 pyRosetta,都在服务器 GPU 上。

## 0. 问题

V12 作为 S 的两个已记录结果:

- isoform 分辨失败。`isoform_lr_bench_01` 的 Tier-H 共 146 个对照,hit@1 = 0.370,随机 0.266,
  "总选最长 isoform"这一无模型规则是 0.384,"总选 canonical"是 0.336。即 V12 不如一条不看序列的规则。
- FGFR 的 10 个对照里顺序正确 4 个(随机 5 个),10 对中有 9 对两个 isoform 的分差 ≤ 0.02。
- `sprime_paper_01`:在 COMMOT 论文的 3 套数据上,聚类层 S′ 比原版 COMMOT 差 −0.0888 [−0.1045, −0.0730];
  其中无 S 比原版 COMMOT 已经差 0.083,receptor_only 比原版 COMMOT 高 0.033。即聚类层的差距主要来自我们的
  OT 框架,不是来自 S。spot 层 S′ 比原版 COMMOT 高 +0.0044 [+0.0032, +0.0056]。

本实验问:把 S 换成 PPIscreenML 之后,(a) isoform 能不能分开,(b) OT 的两个论文评测会不会变好。
(a) 是闸门,(b) 只在 (a) 通过后读。

**预注册判定**

| 代号 | 层级 | 比较 | 通过线 |
|---|---|---|---|
| G1 | 筛选 | FGFR 10 个对照的顺序 | 顺序正确 ≥ 8/10(随机 5,单侧二项 p = 0.055)**且** 中位 abs(ΔS) ≥ 0.10 |
| G2 | 筛选 | Tier-H 子样本 hit@1 | hit@1 的 95% 自助区间下界 > 0.384(最长 isoform 规则) |
| P1 | 聚类层 ② | PPIscreenML vs 原版 COMMOT | 区间下界 > 0 判"改善",上界 < 0 判"变差",跨 0 判"不确定" |
| P2 | 聚类层 ② | PPIscreenML vs V12 原始 S | 同上 |
| P3 | 聚类层 ② | PPIscreenML vs 无 S | 同上 |
| P4–P6 | spot 层 ① | 同 P1–P3 | 同上 |

G1 或 G2 不过:停在第 4 步,把结论写成"PPIscreenML 同样分不开 isoform",不跑 OT。
G1、G2 都过但 P1–P6 全是"变差"或"不确定":结论是"S 的来源不是 OT 评测的瓶颈",与 `sprime_paper_01`
关于 OT 框架的结论一致。两种结果都要如实写进 results.md。

## 1. 工具与出处

- 仓库:github.com/victoria-mischley/PPIScreenML(MIT)。第 0 步记录 clone 的 commit 与
  `PPIscreenML/PPIScreenML_model.model` 的 SHA256。
- 论文:Mischley et al., eLife 2026, doi 10.7554/elife.98179。留出测试集 AUC 0.884(同一集合 iPTM 0.843、
  pDockQ 0.710);TNFSF 基准(18 配体 × 28 受体 = 504 组合,36 组有实验证据,未参与训练)AUC 0.93,
  18 个配体中 14 个 top-1 命中、17 个 top-2 命中。
- 模型:XGBoost,7 个特征——`iPAE_1_4`(AF2 的 PAE 派生量)、`avg_IF_atr`、`avg_IF_rep`、`avg_IF_sol`、
  `avg_IF_elec`(pyRosetta 的界面残基平均能量项)、`prop_IF_SS_sheet`、`num_charged_AAs_IF`。不用 ipTM。
- 分数 = sigmoid(margin) ∈ (0, 1),与 V12 同类型。没有界面的模型按它自己的规则记 0。
- 一个蛋白对的分数 = 5 个 ColabFold 模型取 **max**(它 `get_classification.py` 里 `prob_rank == 1` 的规则)。
  同时记录 mean 与 median,只作描述。
- 已在本地核实(2026-11-27):用仓库自带的特征表 `test_data_results_features.csv` 重算它自己发表的
  `test_data_results_classification_results.csv`,最大偏差 1.14e-08;权重是旧版二进制格式,
  **xgboost ≥ 3.1 会拒绝加载**,环境必须钉在 < 3.1。第 0 步把这条复现作为硬闸门再跑一次。

## 2. cost 公式:形式不变,三处必须预注册

cost 仍是

    C(i, j) = log(1 + d(i, j) / r₀) − β · log S,  r₀ = 50 µm,β = 1(主分析)

距离项一个字不改。换工具只改 S 的来源。必须预注册的是下面三点:

1. **下限 δ = 1e-3。** PPIscreenML 对"5 个模型都没有界面"的对直接给 0,而 −log 0 不是一个 cost。
   取 S ← max(S, δ)。V12 从不给 0,所以这是新增的一条。δ = 1e-2 与 1e-4 作敏感性,只作描述。
2. **聚合 = max(5 个模型)。** 见上。
3. **不做两种输入顺序平均。** V12 对 (A, B) 和 (B, A) 打两次取平均;这里链顺序在结构里是固定的,
   配体恒为链 A、受体恒为链 B,只打一次。这是与 V12 流程的一处差异,必须写进 results.md。

另有一处**必须先测、再决定**的量:ε = 0.1 时 Gibbs 核是 (F · S)^(1/ε) = (F · S)^10,S 以 10 次方进入。
V12 的分数集中在高位,log S 的散布小;PPIscreenML 的分数跨度可能大得多(它自带测试数据的 10 个模型分数
从 0.018 到 0.863)。`to-s` 会在同一批 LR 对上同时算出 V12 与 PPIscreenML 的 sd(log S),并给出
β_match = sd(log S_V12) / sd(log S_PPI)。预注册:

- **主分析 β = 1**(公式不变);
- **敏感性 β = β_match**,只有当 β_match 落在 [0.5, 2] 之外时才跑,作用是把 S 项的动态范围对齐到
  V12 当时的水平,从而把"换工具"和"S 项突然变重"两件事分开。结论以 β = 1 为准。

这不是改距离函数,只是 S 项的系数;`sprime_paper_01` 用的也是 β = 1。

## 3. 数据与打分对象

- **G1(FGFR):** `reports/ppiscreen_01/fgfr_pairs.csv`(20 个蛋白对)与 `fgfr_contrasts.csv`(10 个对照)。
  受体 isoform:FGFR2 IIIb = P21802-3(822 aa)、IIIc = P21802-1(821 aa);FGFR3 IIIb = P22607-2(808 aa)、
  IIIc = P22607-1(806 aa)。配体 8 条:FGF3 P11487、FGF7 P21781、FGF8 P55075、FGF9 P31371、FGF10 O15520、
  FGF17 O60258、FGF18 O76093、FGF22 Q9HCT0(UniProt,序列 SHA256 记在 manifest 里)。
  两种输入各跑一遍:**全长**(残基中位 1,029、最多 1,061)与 **ECD**(受体截到跨膜段之前,
  残基中位 585、最多 617)。主判定用 ECD(与 Cell Systems 2024 的筛选做法一致,且 AF2 对 > 600 aa 的链
  成功率明显下降);全长作敏感性。
- **G2(Tier-H 子样本):** 从 `isoform_lr_bench_01` 冻结的 146 个 Tier-H 对照中抽 40 个,
  `numpy.random.default_rng(2026)`,按 k(每个对照的 isoform 个数)分三层等额抽;k > 4 的对照保留参考
  isoform 再随机留 3 个竞争者,使每个对照 k ≤ 4。抽样脚本的输出 `tierh_subset.csv` 在**正式运行前提交**。
  只用 ECD 输入(受体有跨膜注释时)。
- **P1–P6(OT):** 只用 `post`(Visium 小鼠脑矢状后部,3,355 spot,250 个 LR 对,截断 726.15 µm),
  输入沿用 `stage2_input_xb_post`,参数沿用论文设定(ε = 0.1、ρ = 10、r₀ = 50 µm、β = 1)。
  选 `post` 的理由:它是三套数据里 LR 对最少的一套(250 对,breast 300、seqfish 598),折叠预算最小;
  且 `sprime_paper_01` 里唯一一处 S′ 相对原始 S 的正向效应就在 post(C2 为 +0.072)。
  **基因层**打分(每个 LR 对一个 S),不做 isoform 展开。
- 超过 `--max-residues 2000` 的对不折叠,S 取"已打分对的中位数"(Exp2 的缺分数规则),
  数量必须写进 results.md。复合物实体按 PPIscreenML 的多链用法:配体链为 protein 1,受体的全部亚基为 protein 2。

## 4. 步骤与闸门

| 步 | 内容 | 闸门 |
|---|---|---|
| 0 | 建环境;clone 仓库;`check-model` 用仓库自带特征表复现它发表的分数 | 最大偏差 ≤ 1e-6,否则停 |
| 1 | 计时试验:G1 的 ECD 输入里取 4 个对,完整跑 ColabFold(5 模型 + amber)+ pyRosetta + 打分 | 记录单对墙钟时间、显存峰值;据此估算第 2、3、5 步预算并**先报给我** |
| 2 | G1:20 个对 × 2 种输入(ECD、全长)= 40 个复合物 | `eval-fgfr`,ECD 结果判 G1 |
| 3 | G2:Tier-H 子样本(≤ 160 个对) | `eval-rank`,判 G2 |
| 4 | G1 或 G2 不过 → 停,写 results.md | — |
| 5 | OT:`post` 250 个 LR 对折叠打分 → `to-s` → `run-gene` → `eval-c` → `summarise` | 先跑 `--nitermax 200` 的冒烟 |
| 6 | 回归:`ours_raw`、`ours_no_ppi`、`commot_rerun` 三条直接复用 `sprime_paper_01` 已提交的 post 结果,不重跑 | 三条的 per-LR 表与已提交表逐对一致(max abs diff = 0) |

折叠的设置(全部写死在 `run_ppiscreen.sh` 里,正式运行前提交):
`colabfold_batch --amber --use-gpu-relax --num-models 5 --num-recycle 3 --model-type alphafold2_multimer_v3`,
MSA 用 ColabFold 的 MMseqs2 服务。每个对的输出目录名 = `pair_id`,`pair_id` 里不得出现 `_relaxed_`。

**预算说明(第 1 步测完才定数)。** 需要折叠的复合物:第 2 步 40 个,第 3 步 ≤ 160 个,第 5 步 ≤ 250 个,
合计 ≤ 450 个,每个 5 个模型 = ≤ 2,250 次预测。按每个复合物 20–40 分钟估,合计 150–300 GPU 小时
(单卡连续 6–12 天)。第 1 步测出的真实值若使总预算超过 400 GPU 小时,先停下来报我,由我决定是否缩减第 3、5 步。

**本实验不做的事。** isoform 层的 S′ 配 PPIscreenML:三套数据的 isoform 组合共 2,134 个唯一序列对
(V12 任务数 小鼠 1,814 + 人 2,454,每对两种顺序),× 5 个模型 ≈ 700–1,400 GPU 小时,超出单卡预算。
只有 G1、G2 都通过,才另立计划申请这笔预算。

## 5. 评测与判定

- **① spot 层、② 聚类层:**完全沿用 `sprime_paper_01` 的实现(论文自己的两个 notebook 的度量),
  `sprime_paper.py eval-c` 直接用,不改。
- **自助法:**每个数据集内对 LR 对重抽,2,000 次,种子 2000;只有 post 一套数据时"合并"等于该数据集本身。
- **判定词:**区间下界 > 0 → "改善";上界 < 0 → "变差";跨 0 → "不确定"。与 `sprime_paper_01` 一致。
- 所有事后才想到的比较一律标"探索性",不进判定表。

## 6. 产出

`reports/ppiscreen_01/` 下:`check_model.json`、`timing.json`、`fgfr_{ecd,full}.json`、`tierh.json`、
`scores/`(每批的 `scores.csv`、`scores_report.json`)、`S_post.csv` 与 `S_post_report.json`、
`runs/post/`、`summary/`(`spot_level.csv`、`cluster_level.csv`、`decisions.json`)、`results.md`。
每一步的 commit 号写进 results.md。
