# new S′ 进入 OT:与实验二同一数据的对比(sprime_ot_01)

**状态:预注册计划。** 2026-11-22 定稿。本文件提交后才运行第 1 步(isoform 序列与 V12 打分)和第 2 步(OT 与评价);
两个脚本的正式运行都检查本文件已提交且没有改动。

**依据与用户决定(2026-11-22):**
- 用户要求**优先**把 new S′ 放进 OT,并且**用实验二的数据**做对比(同两张切片、同一配对面板、同一参数、同一评价)。
- new S′ 指 isoform 层的定义(组会 PPT 中唯一保留的 S′):同一 LR 基因对内,对全部 isoform 组合归一化。
  以前实验二、实验四用的\"同一配体对所有受体求和\"的基因层归一化**不在本实验中**。
- **不做打乱对照**(用户 11-22 决定)。本实验的对照全部是确定性的条件(第 4 节),不是打乱。
- β 固定为 1;继续使用 PLM-interact humanV12。

## 0. 问题

- **E1:** new S′ 是否比不加 S 更好?
- **E2:** new S′ 与实验二的原始 S(基因层、β = 1)相比如何?
- **E3:** new S′ 的作用是否超出\"把基因拆成 isoform 实体\"本身?(对照:拆分但 S′ ≡ 1)
- **E4:** V12 对同一基因对内各 isoform 组合打分的差别,是否超出\"组合个数\"本身?(对照:S′ ≡ 1 / 组合数)

E3、E4 的理由:拆分本身会改变问题(预算被分到多个实体上,熵项和未运输惩罚按实体计算);
而 S′ 在同一基因对内求和为 1,即使所有组合打分相同,−log S′ 也等于 log(组合数)。
不设这两个对照,就无法判断 E1 的结果来自 V12 的 isoform 打分,还是来自拆分或组合个数。

## 1. 数据(全部与实验二相同)

| 项目 | 后部切片(判定) | 前部切片(确认) |
|---|---|---|
| 10x Visium 样本 | V1_Mouse_Brain_Sagittal_Posterior,3,355 spot | V1_Mouse_Brain_Sagittal_Anterior,2,695 spot |
| 输入目录(服务器) | `stage2_input_post` | `stage2_input_ant` |
| 配对面板 | CellChatDB v2 小鼠,540 对 | 576 对 |
| 基因导出 / 靶基因库 | `stage2_genes_post_v2` / `data/scseqcomm` | `stage2_genes_ant` / `data/scseqcomm` |
| 实验二的对比表(已提交) | `reports/stage2_ppi_02/summary/post_main_receptor_partial_spearman.csv` | `.../ant_main_receptor_partial_spearman.csv` |
| 实验二 M(共同受体) | 138 个受体:无 S 0.0960,原始 S 0.1042 | 149 个受体:无 S 0.0864,原始 S 0.0867 |

基因层的 V12 分数、蛋白映射沿用实验二(`reports/stage2_ppi_01/scores/`:`designs_*.csv`、`ppi_scores.csv`、
`protein_map.csv`、`subunit_pair_scores.csv`)。

## 2. isoform 与 new S′

### 2.1 isoform 的范围

- 每个面板基因用实验二蛋白映射中的那一个 UniProt reviewed 条目(`protein_map.csv`,384 个基因)。
- 该条目 ALTERNATIVE PRODUCTS 中**有序列**的 isoform:状态 Displayed(canonical,序列取条目本身)和 Described(序列取
  `rest.uniprot.org/uniprotkb/<isoform id>.fasta`)。External(序列在另一个条目)和 Not described 不用。没有该注释的条目只有 1 个 isoform。
- canonical 序列必须与实验二记录的 SHA256 相同;任何一个基因不同则停止(说明 UniProt 版本变了)。
- 记录 UniProt release、每个下载文件的 SHA256、User-Agent。

### 2.2 哪些实体拆分

- **单基因实体**且有 ≥ 2 个 isoform:拆成 isoform 实体,命名 `实体|isoform id`。
- **复合物实体不拆**(亚基仍用 canonical 序列);只有 1 个 isoform 的基因不拆。
- 同一个基因无论在多少个配对中,都拆成同一组 isoform 实体(按 isoform 拆,不按配对拆)。

### 2.3 打分与 S′

- 每个 LR 基因对 (i, j) 的组合 = 配体成员 × 受体成员。一个组合的 S:对其\"序列对\"(复合物一侧取每个亚基)用 V12 打分,
  两种输入顺序取平均,多个序列对取最大值(与实验二的复合物规则相同);同一蛋白自身只在没有其他组合时才打分(与实验二相同)。
- **new S′(i_p, j_q) = S(i_p, j_q) / Σ_{p′, q′} S(i_p′, j_q′)**,对该基因对的全部组合求和,同一基因对内求和为 1。
- 有任何一个组合缺分数(亚基没有 UniProt 条目)的基因对:S′ 取 1 / 组合数(不插补 V12 分数)。
- 全长序列,不截断(`plm_score.py --allow-long`),与实验二相同。

### 2.4 写计划时已统计的规模(只是计数,没有打分)

- 384 个基因中 122 个有 ≥ 2 个带序列的 isoform(UniProt 2026_04,本地查询,与第 1 步取数规则相同)。
- 后部:540 对 → 1,607 个组合;246 对有 ≥ 2 个组合(中位数 3,最多 56:Tenm3–Adgrl3);另有 65 个实体是复合物或没有单基因 UniProt 映射,不拆。
- 前部:576 对 → 1,646 个组合;246 对有 ≥ 2 个组合;81 个复合物或无映射的实体。

## 3. 进入 OT

- **预算:** isoform 实体 k 的预算 = π_k × 基因实体的预算(normalize_total + log1p 的同一尺度),Σ_k π_k = 1,基因总量不变。
  π 在所有 spot 上相同(Visium 3′ 数据给不出 isoform 比例)。
  - 主分析:**均匀 π**,π_k = 1 / n(n = 该基因的 isoform 数)。
  - 敏感性(描述性):canonical 占 0.5,其余 isoform 平分 0.5。
- **cost:** C = log(1 + d / r₀) − β·log S_eff,β = 1;每个组合是一个独立的 LR 块,块内的距离项、扩散/接触边与实验二相同。
- **参数(与实验二相同):** ε = 0.2,ρ = 1,r₀ = 50 µm,扩散截断 363.0757 µm,接触 = 自身 + 六边形相邻 spot,
  最多 50,000 次迭代,停止阈值 1e-11,CPU 求解器(COMMOT `unot` 稀疏版)。
- **评价:** 每个受体基因实体的接收信号 = 其所有 isoform 实体接收量之和;用实验二的评价器
  (`stage2_s.Evaluation`:scSeqComm 靶基因,前 10 个 TF,偏 Spearman,控制受体基因表达)。

## 4. 条件(每张切片相同,共 7 个求解)

| 条件 | 拆分 | S_eff | π | 用途 |
|---|---|---|---|---|
| `collapse_no_ppi` | 否 | 1 | — | 门槛:必须等于实验二的\"无 S\" |
| `collapse_raw` | 否 | 实验二的基因层 S | — | 门槛:必须等于实验二的\"原始 S\" |
| `iso_one` | 是 | 1 | 均匀 | E3 的对照:只有拆分 |
| `iso_count` | 是 | 1 / 组合数 | 均匀 | E4 的对照:只有组合个数 |
| **`iso_sprime`** | 是 | **new S′** | 均匀 | **主条件** |
| `iso_raw` | 是 | 组合的原始 S(缺分数取同类型中位数) | 均匀 | 描述性:不归一化 |
| `iso_sprime_canon50` | 是 | new S′ | canonical 0.5 | 描述性:π 敏感性 |

\"无 S\"和\"原始 S\"的数值直接取实验二已提交的受体表;`collapse_*` 只用来证明本脚本与实验二的计算完全一致。

## 5. 判定

- **M:** 共同受体集合上受体层偏 Spearman 的平均。共同受体 = 实验二两列与 5 个 `iso_*` 条件中都有定义的受体;报告个数。
- **每个比较:** Δ = 受体平均差;区间 = 对受体 bootstrap 1000 次(`numpy.random.default_rng(1)`)的 2.5% 与 97.5% 分位数。
  下限 > 0 为\"改进\",上限 < 0 为\"变差\",其余\"不确定\"。

| 判定 | 比较 |
|---|---|
| E1 | `iso_sprime` − 无 S |
| E2 | `iso_sprime` − 原始 S(实验二) |
| E3 | `iso_sprime` − `iso_one` |
| E4 | `iso_sprime` − `iso_count` |

- **后部切片判定,前部切片确认**(两张切片标签相同记为\"确认\")。
- **结论表(按后部切片):**

| E1 | E4 | E3 | 结论 |
|---|---|---|---|
| 不是\"改进\" | 任意 | 任意 | new S′ 没有比不加 S 更好 |
| 改进 | 改进 | 任意 | new S′ 改进了推断,且 V12 的 isoform 打分差别在组合个数之外有贡献 |
| 改进 | 变差 | 任意 | new S′ 比不加 S 好,但 V12 的打分差别不如只用 1 / 组合数 |
| 改进 | 不确定 | 改进 | 改进来自组合个数这一项(1 / n),不是来自 V12 的 isoform 打分差别 |
| 改进 | 不确定 | 不是\"改进\" | 改进没有超出拆分本身(预算划分) |

- E2 单独报告:new S′ 与原始 S 谁更好或无法区分。
- **失败规则:** `iso_one`、`iso_count`、`iso_sprime` 任一求解失败 → 该切片\"无法判定\"。描述性条件失败只报告。

## 6. 门槛(在全部 isoform 求解之前)

1. **canonical 门槛(第 1 步):** 只由 canonical 序列组成的序列对,本次 V12 分数与实验二提交的
   `subunit_pair_scores.csv` 之差 ≤ 1e-4;否则停止。
2. **回归门槛(第 2 步):** `collapse_no_ppi`、`collapse_raw` 逐受体与实验二提交的受体表比较,受体集合相同、差 ≤ 1e-12;否则停止。
3. **单元测试**(两步都先跑):`test_sprime_ot`(14 项,含端到端:在合成数据上 collapse 条件与实验二代码逐受体差 0.0)
   以及 `test_exp2x`、`test_stage2_s`、`test_stage2_ppi`。写计划时在本地 39 项全部通过。

## 7. 预先记录的预期

- isoform 排序测试(`reports/isoform_rank_test`)中,V12 给 FGFR2/3 IIIb 与 IIIc 的 S′ 都在 0.486–0.514 之间,10 对中排对 4 对;
  更大的 isoform 基准测试也没有通过(hit@1 0.370,随机 0.266)。所以预期 S′ 在多数基因对内接近 1 / 组合数,
  **E4 很可能为\"不确定\"**。
- 有 n 个组合的基因对,−log S′ 约为 log n:n = 3(中位数)时约 1.10,n = 56 时约 4.03;而距离项 log(1 + d / r₀) 在截断处
  只有 2.11。预期组合多的配对运输量明显下降(第 8 节的 Spearman 为负)。
- 实验二中原始 S 只在后部切片上改进(+0.0082 [0.0018, 0.0149]),前部 +0.0003 [−0.0045, 0.0051]。

## 8. 描述性分析(不判定)

- M:7 个条件 + 实验二两列。
- `iso_one` − 无 S(拆分本身的影响)、`iso_count` − `iso_one`、`iso_raw` − 原始 S、canon50 − 均匀 π、canon50 − 无 S。
- 前 5、前 20 个 TF 的靶基因集上,本实验各条件之间的比较。
- 每个基因对的运输量(组合求和):`iso_sprime` − `iso_one` 与 log(组合数)的 Spearman 相关(组合数 ≥ 2 的配对)。
- 打分层面:组合数 ≥ 2 的基因对中,max S′ × n 的分布(= 1 表示所有组合打分相同)和 S′ 的极差分布。
- 每个求解的迭代次数、是否到上限、矩阵元素数、总运输量。

## 9. 执行(在 `isoform_commot/` 目录下,顺序不能变)

1. 提交本计划(以及 `sprime_ot.py`、`test_sprime_ot.py`、两个脚本)。
2. 第 1 步冒烟:`bash reports/sprime_ot_01/run_sprime_prepare.sh --smoke --runs analysis_sprime_prep_smoke --checkpoint … --base-model …`
   (UniProt 完整取一次,存 `data/sprime_uniprot/`,正式运行复用;只给 6 对打分)。
3. 第 1 步正式:`--runs analysis_sprime_prep --results reports/sprime_ot_01/scores`,提交 `scores/`(含 canonical 门槛结果)。
4. 第 2 步冒烟:`bash reports/sprime_ot_01/run_sprime.sh --smoke --runs analysis_sprime_smoke --jobs 7`
   (只跑后部,200 次迭代,结果不解释)。
5. 第 2 步正式:`--runs analysis_sprime_main --results reports/sprime_ot_01/summary --jobs 7`,提交 `summary/`。
6. Claude Science 读结果写 `results.md`。

环境:commot-research(测试、取数、组合、OT、汇总);plminteract(`plm_score.py`)。

## 10. 已知局限

1. **π 未知。** 均匀 π 是假设,不是测量;canon50 只是一个敏感性点。结果应读作\"如果各 isoform 等量表达,则……\"。
2. **只有 UniProt 收录且有序列的 isoform。** 比转录本少;External isoform(如 Nrxn 的 α/β 分在两个条目)不在内。
3. **复合物不拆。** 复合物亚基的 isoform 不进入 S′。
4. **没有打乱对照(用户决定)。** E1、E2 只能说明\"这组 S′ 放进 cost 后 M 如何变化\",不能单独归因于 V12 对具体组合的判断;
   E3、E4 用确定性的对照部分回答这个问题。
5. **两张切片在实验二中已经看过结果。** 本实验的新内容是 S′ 和拆分,数据不是新的。
6. V12 在 isoform 层面的区分能力在打分测试中没有通过(第 7 节),本实验检验的是\"即便如此,把 S′ 放进 OT 会怎样\"。

## 11. 写计划时已经看过的东西(透明记录)

- 实验二(`stage2_ppi_02`)、实验二扩大版(`stage2_ppi_03`)、实验四(`bindpred_ot_01`)的全部结果。
- isoform 排序测试与 isoform 基准测试的结果。
- 第 2.4 节的 isoform 计数(UniProt 条目的 ALTERNATIVE PRODUCTS;没有下载 isoform 序列,没有打分,没有运行 OT)。
- 在 6 个基因(Fgfr2、Cd44、Cadm1、Tenm3、Adgrl3、Ackr1)上试跑 `fetch` 与 `jobs`(检查解析,未打分)。
