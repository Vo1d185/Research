# sprime_paper_01:new S′ 进入 OT,用 COMMOT 论文的数据、参数和两种评测(预注册计划)

写于 2026-11-25,**任何正式运行之前**。用户的决定(同日):只用 COMMOT 论文做过定量评测的数据,参数用论文的,
比较原版 COMMOT、无 S、原始 S、new S′ 四个条件,评测用论文自己的两种靶基因评测(① spot 层、② 聚类层),② 先过复现门槛。
代码:`sprime_paper.py`(新)、`test_sprime_paper.py`(新);沿用 `exp2x.py`、`exp2x_data.py`、`sprime_ot.py`、`commot_baseline.py`,不改动。

## 0. 问题(全部为预注册判定)

在论文的 3 套数据、论文的参数下:

- **C1–C3(聚类层 ②):** new S′ 是否比原版 COMMOT(C1)、比原始 S(C2)、比无 S(C3)好?
- **C4–C5(聚类层 ②):** 原始 S 是否比原版 COMMOT(C4)、比无 S(C5)好?
- **S1–S3(spot 层 ①):** new S′ 是否比原版 COMMOT(S1)、比原始 S(S2)、比无 S(S3)好?

原始 S、无 S、COMMOT 在 ① 上的比较已经在实验二扩大版 B 线看过(第 10 节),这里只作描述。

## 1. 数据

论文正文 "Robust identification of CCC direction and downstream target" 一节只用这 3 套数据做靶基因定量评测。
全部使用实验二扩大版 B 线已经准备好的输入(`exp2x_data.py prepare-b`):论文自己的 LR 列表(论文输出文件的 `df_ligrec`,
COMMOT 自带的 CellChatDB v1,只有分泌型)、论文的预处理、论文的截断(坐标单位 1000)。

| 代号 | 数据 | 物种 | spot / 细胞 | LR 对 | 截断 | ① 评价的对 | 10% 过滤后 | ② 评价的对 | 聚类 | HVG |
|---|---|---|---|---|---|---|---|---|---|---|
| `post` | Visium 鼠脑矢状后部 | 小鼠 | 3,355 | 250 | 726.15 µm | 164 | 130 | 84 | 13(leiden) | 2,793 |
| `breast` | Visium 人乳腺癌 Block A 切片 1 | 人 | 3,798 | 300 | 366.23 µm | 192 | 190 | 119 | 9(leiden) | 3,068 |
| `seqfish` | seqFISH+ 小鼠体感皮层 | 小鼠 | 523 | 598 | 103.00 µm | 519 | 597 | 518 | 12(细胞类型) | 4,797 |

- 输入文件:`stage2_input_xb_{post,breast,seqfish}`。第 1 步检查它们的 `lr.csv`、`entities.csv` 的 SHA256 与
  实验二扩大版已提交的打分记录(`reports/stage2_ppi_03/scores/{mouse_B,human_B}/designs_*.csv.json`)一致。
- 聚类标签:Visium 用论文输出文件的 `obs['leiden']`;seqFISH+ 用论文存档 `seqfishplus-mouse-sscortex.zip` 中的
  `data/celltype_annotation.csv`(Giotto 细胞类型,SHA256 `caf61418…fa7e`)。与论文 notebook 相同。

## 2. 分数

- **原始 S:** 实验二扩大版 B 线已提交的 V12 分数(`reports/stage2_ppi_03/scores/{mouse_B,human_B}`),不重打。
  无分数配对取同类型已打分配对的中位数(实验二规则)。
- **new S′:** S′(i_p, j_q) = S(i_p, j_q) / Σ_{p′,q′} S(i_p′, j_q′),分母是同一 LR 基因对的全部 isoform 组合。与 plm_ot_multi_01 第 2.2 节完全相同:
  - isoform = UniProt reviewed 条目中有序列的 isoform(Displayed、Described),一个 isoform 只取一个编号;
  - 只拆单基因实体(≥ 2 个 isoform),复合物不拆;
  - isoform 实体的预算 = 基因预算 × 1/n(均匀 π;这些数据测不到 isoform 比例,这是假设);
  - 每个组合用 V12 打分(两种输入顺序取平均;全长);某基因对有组合缺分数时,该基因对的 S′ 全部取 1/n;
  - 受体基因收到的信号 = 其所有 isoform 实体收到的信号之和;LR 对的信号 = 该基因对所有组合的信号之和。
- **规模(写计划时本地统计,UniProt 2026_04;只有组合,没有分数):**
  - 小鼠面板(post + seqfish)275 个基因,73 个有 ≥ 2 个 isoform,共 413 个 isoform;人面板 200 个基因,107 个有 ≥ 2 个,498 个 isoform;
  - post:250 对 → 475 个组合,74 对有 ≥ 2 个组合,最多 Lgals9–Cd44(39 个);
  - seqfish:598 对 → 848 个组合,121 对有 ≥ 2 个,最多 Vegfa–Kdr(14 个);
  - breast:300 对 → 1,259 个组合,178 对有 ≥ 2 个,最多 VEGFA–FLT1(136 个);
  - V12 任务:小鼠 1,814 个、人 2,454 个(序列对 × 2 种顺序),最长 4,690 token。

## 3. 条件(每套数据 4 个)

| 条件 | 实现 | cost |
|---|---|---|
| `commot_rerun` 原版 COMMOT | `commot_baseline.py`,四方案混合(COMMOT 默认),ε = 0.1,ρ = 10,论文截断,COMMOT 默认迭代设置;即 B 线的重跑 | COMMOT 自己的 |
| `ours_no_ppi` 无 S | `exp2x.py run-b --case ours_no_ppi`(B 线代码,不改) | log(1 + d / r₀) |
| `ours_raw` 原始 S | `exp2x.py run-b --case ours_raw` | log(1 + d / r₀) − log S |
| `ours_sprime` new S′ | `sprime_paper.py run-iso`(isoform 实体,均匀 π) | log(1 + d / r₀) − log S′ |

- 我们的三个条件:纯 collective,ε = 0.1,ρ = 10,论文截断,r₀ = 50 µm,β = 1,最多 50,000 次迭代,停止阈值 1e-11;GPU(`inject-gpu`)。
- 问题规模(写计划时本地统计,只用组合结构,不含分数):基因层 cost 的非零元素 post 999 万、breast 474 万、seqfish 120 万;
  new S′ 拆成 isoform 后为 2,141 万、4,398 万、194 万(post 475 行、breast 1,259 行、seqfish 848 行)。B 线 12 个 GPU 求解共用 3,535 s。
- 到达迭代上限只记录,不排除(项目惯例)。本地 CPU 试跑时,seqfish 的无 S 条件到了 50,000 次上限(第 10 节)。
- 求解报错(例如预算检查不通过)→ 脚本停止并报告,不重跑、不改参数。

## 4. 评测(论文代码,Zenodo 7272562 `downstream_gene_correlation.zip`)

**① spot 层**(`cell-level_downstream_gene_correlation.ipynb`,即 `exp2x.paper_metric`,B 线已复现):
每个 LR 对,在所有 spot 上算接收信号与已知下游靶基因平均表达的 Spearman;靶基因 = REACTOME PPR ≥ 1e-5 的全部 TF 的
TRRUST(+ RegNetwork High,小鼠)靶基因,只在高变基因中取;NaN 记 0。

**② 聚类层**(`cluster-level_downstream_gene_correlation_comparison.ipynb`,逐行对照实现于 `sprime_paper.py`):
1. LR 对先过 10% 过滤:配体名和受体名中的每个基因,在论文输出文件的 X 中检出(> 0)的 spot 比例 ≥ 10%;
2. 靶基因规则同 ①(在过滤后的对上);
3. 每个聚类内做 Wilcoxon 差异表达(scanpy `rank_genes_groups(method='wilcoxon')`,默认参数,高变基因);
4. 每个 LR 对、每个聚类:接收信号 = 该聚类 spot 的平均;靶基因活性 = 该对的靶基因(在高变基因中,按列表计数,重复的计多次)中
   p ≤ 0.05 且 score > 0 的比例;
5. 每个 LR 对一个值:各聚类上接收信号与靶基因活性的 Spearman;NaN 记 0。

- 两种评测都以 **LR 对**为单位(与论文相同),报告均值和中位数。
- 另算 `receptor_only`(用受体表达代替接收信号)在 ① 和 ② 上的值,只作描述,用来看指标中有多少来自受体表达本身。
- 论文 notebook 打印的其他方法在 ② 上的均值(CellChat 0.289 / 0.423 / 0.360,Giotto 0.146 / 0.061 / −0.010,
  依次为 breast / post / seqfish;Giotto 用的 LR 对不同)写进汇总表,只作背景,不重跑。

## 5. 判定

- **统计量:** 每套数据,逐 LR 对计算差值(条件 A − 条件 B),取平均。合并 = **3 套数据平均差的等权平均**
  (seqfish 的 LR 对是另两套的 3–6 倍,按对加权会几乎只反映 seqfish)。
- **95% 区间:** bootstrap 2,000 次,`numpy.random.default_rng(1)`,在每套数据内对 LR 对有放回抽样(分层),每次算合并统计量。
- **标签:** 区间下限 > 0 为"改进",上限 < 0 为"变差",其余为"不确定"。同时报告每套数据的差值、区间和正负对数(描述)。
- **判定项:** C1–C5(②)、S1–S3(①),共 8 项,各自单独陈述,例如"C1 改进"即"在论文的聚类层评测上,new S′ 比原版 COMMOT 好"。
  ① 与 ② 不合并成一个结论。
- **描述项(不判定):** 无 S − COMMOT(②)、receptor_only − COMMOT(① ②)、原始 S − COMMOT / − 无 S、无 S − COMMOT(①)。
- **缺失:** 任何一套数据的任何一个条件缺失,脚本已经停止;汇总中相应判定记为"无法判定"。
- **不能推出的结论:** 本实验没有打乱对照,也没有 S′ = 1/n 的对照。即使 C1–C3 为"改进",也只说明这组分数放进 cost 后
  评测值提高,不能说明提高来自 V12 对具体 isoform 的判断(V12 区分不了 FGFR IIIb/IIIc,见第 8 节)。

## 6. 门槛(不通过即停止)

1. **单元测试**(两步都先跑):`test_sprime_paper`(8 项,包括 ② 与 notebook 逐行转写版本在合成数据上一致、Wilcoxon 对表达尺度不变、
   全部实体只有 1 个 isoform 时 `run-iso` 与 `run-b` 无 S 完全一致(≤ 1e-12))、`test_sprime_ot`、`test_exp2x`、`test_stage2_s`。
2. **输入一致**(第 1 步):B 线输入的 SHA256 与已提交打分记录一致。
3. **0c 聚类层复现**(第 1 步):用 ② 作用于论文自己输出文件中的接收信号,10% 过滤后的对数、评价对数与 notebook 相同,
   均值与 notebook 打印值相差 ≤ 0.001(0.470219 / 0.464096 / 0.577818)。0a(① 的复现)在第 2 步重算并记录(B 线已通过)。
4. **canonical 门槛**(第 1 步):只由 canonical 序列组成的序列对,isoform 打分与 B 线已提交的亚基对分数之差 ≤ 1e-4。
5. **GPU 门槛**(第 2 步):`gpu_unot.py equivalence`,与 B 线相同。
6. **回归门槛**(第 2 步,在 new S′ 之前):`commot_rerun`、`ours_no_ppi`、`ours_raw` 的 ① 逐 LR 对与 B 线已提交值
   (`reports/stage2_ppi_03/summary/b_line/{ds}_per_lr.csv`)比较:LR 对集合相同,平均绝对差 ≤ 5e-5,最大绝对差 ≤ 1e-2。
   - 容差依据(写计划时本地计算,第 10 节):同一条件换一台机器重跑(本地 CPU 对服务器已提交值),seqfish 的无 S(50,000 次上限)
     平均差 1.3e-5、最大差 1.7e-3,COMMOT 重跑平均差 1.5e-5、最大差 5.8e-3;B 线不同条件之间(最接近的是 uniform 与无 S),
     平均差 ≥ 1.6e-4、最大差 ≥ 0.015。平均差是主要的区分依据(相差 10 倍以上),最大差只用来排除个别对的大偏差。

## 7. 执行(在 `isoform_commot/` 下,顺序不能变)

1. 解压代码包、提交本计划(先于任何正式运行)。
2. 第 1 步冒烟 → 第 1 步正式(`reports/sprime_paper_01/scores/`)→ 提交。
3. 第 2 步冒烟(只 seqfish,完整迭代,门槛照常)→ 第 2 步正式(`reports/sprime_paper_01/summary/`)→ 提交。
4. Claude Science 读结果,写 `results.md`。

命令见 `README.md`。中途停下时不改代码或计划重跑,把 `analysis_*/run.log` 和 `analysis_*/logs/` 交回来。

## 8. 预先记录的预期

- **① 上的差别很小。** B 线中原始 S − 无 S 在 ① 上为 +0.0004 到 +0.0007;① 中用受体表达代替接收信号只比 COMMOT 低约 0.015
  (seqfish 上反而略高)。预期 S1–S3 的差值绝对值 < 0.005,标签多半为"不确定"。
- **② 也有很大一部分来自受体表达。** 写计划时在本地冒烟中看到 seqfish 的 `receptor_only` 在 ② 上为 0.591,高于 COMMOT 的 0.578(第 10 节)。
  预期 ② 上各条件之间的差别也小,方向事先不确定。
- **new S′ 的构成。** V12 区分不了 isoform(FGFR IIIb/IIIc 10 对中 4 对顺序正确);plm_ot_multi_01 中组内 S′ 与 isoform 长度的
  Spearman 中位数为 0.50–0.57。预期 new S′ 的作用主要来自组合数项(−log S′ ≈ log n)和长度,而不是结合特异性。
- 不预测 C1–C5 的方向。

## 9. 已知局限

- 只有 3 套数据,合并区间只反映 LR 对之间的变化,不反映数据集之间的变化。
- 这 3 套数据在 plm_ot_multi_01 中已作为"已看过"的数据(我们的参数、我们的指标)跑过 new S′;本实验的参数、LR 列表和评测都不同,
  但不是全新数据。
- π 取均匀,不是测量值。
- ② 中聚类来自论文(leiden / Giotto 细胞类型),不同聚类方式会改变结果;本实验只用论文的。
- 论文聚类层的比较方法(CellChat、Giotto、CellPhoneDB)不重跑,只引用 notebook 打印值。
- 没有打乱对照,没有 1/n 对照(第 5 节)。

## 10. 写计划时已经看过的东西(透明记录)

- **论文与代码:** 论文正文(评测部分);Zenodo `cluster-level_downstream_gene_correlation_comparison.ipynb` 的全部代码和打印输出
  (COMMOT 0.470219 / 0.464096 / 0.577818;CellChat、Giotto 见第 4 节)。
- **本地复现 0c:** 先用独立脚本、再用 `sprime_paper.py`(从 B 线输入重建),三套数据的 COMMOT 均值与 notebook 打印值逐位相同(差 0.0);
  10% 过滤后 130 / 190 / 597 对,评价 84 / 119 / 518 对。scanpy 1.11.5。
- **本地冒烟(seqfish,CPU,假的 isoform 分数,用来检查代码):**
  - ① 0a:均值 0.23117、中位数 0.23007,与 B 线相同;
  - COMMOT 重跑(只迭代 200 次,不是正式值)在 ① 上均值 0.23117,在 ② 上均值 0.5787;
  - `receptor_only`(与 OT 无关,是最终值)在 ① 上均值 0.23165(B 线已有),在 ② 上均值 0.5909;
  - 我们的条件在 200 次和 3,000 次迭代时都因预算检查不通过而报错(未收敛),没有产生任何 ② 的值。
  - 为了不看到判定量,之后停止了本地运行,删除了输出。**没有看过任何 S 条件(原始 S、new S′)在 ② 上的值,也没有看过 new S′ 在 ① 上的值。**
- **回归容差的依据:** 本地 CPU 跑 seqfish `ours_no_ppi`(50,000 次,到上限,788 s)的 ① 逐对值,与 B 线已提交的 GPU 值比较:
  519 对,平均绝对差 1.3e-5,最大 1.7e-3(9 对 > 1e-6)。本地 COMMOT 重跑(CPU)的 ① 逐对值与 B 线已提交值比较:平均 1.5e-5,最大 5.8e-3
  (最初定的最大差 5e-3 因此改为 1e-2,在提交计划之前)。B 线已提交表中各条件之间的平均绝对差、最大绝对差(第 6 节)。
- **本地代码检查(第 2 步冒烟的流程,seqfish):** 为了检查第 5–8 步的脚本,原始 S 用**随机打乱后的假分数**,isoform 分数也是假的;
  只读了门槛文件和报错信息,没有读任何 ② 的值。
- **已看过的 ① 结果(B 线,已提交):** COMMOT 重跑中位数 0.1804 / 0.2388 / 0.2301;无 S 0.1863 / 0.2469 / 0.2279;原始 S 0.1863 / 0.2457 / 0.2289;
  原始 S − 无 S 均值差 +0.0005 / +0.0004 / +0.0007(依次 post / breast / seqfish)。
- **组合规模**(第 2 节)来自本地的 UniProt 取数与组合表,没有任何分数。
