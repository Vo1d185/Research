# PLM 进入 OT:22 套数据上比较原版 COMMOT、无 S、原始 S、new S′(plm_ot_multi_01)

**状态:预注册计划。** 2026-11-22 定稿。本文件和 `datasets.csv` 提交后才运行第 1 步(数据与打分)和第 2 步(OT 与评价);
两个脚本的正式运行都检查这两个文件已提交且没有改动。

**依据与用户决定(2026-11-22):**
- 实验内容由用户指定:每套数据比较 **原版 COMMOT、原始 S、new S′**;参数用之前固定的值;数据量要大,物种不限。
- 数据范围由用户选定:COMMOT 论文中能用于本评价的数据,加上鼠脑前部切片,再加 10x 官网公开的 17 套全转录组 Visium,共 22 套。
- **不做打乱对照,也不加 isoform 拆分/组合个数的对照条件**(用户决定)。
- 另外保留**无 S**(我们的距离核,不加 PLM)作为基线:实验二扩大版中,只换距离核就比 COMMOT 高 +0.0019 到 +0.0156,
  没有这一条件就分不清改进来自距离核还是来自 PLM 分数。
- 本计划取代 `sprime_ot_01`(只用实验二的两张切片,未提交、未运行)。其中 isoform 拆分和 S′ 计算的代码 `sprime_ot.py` 沿用。
- β 固定为 1;PLM-interact humanV12。

## 0. 问题(全部为预注册判定)

| 判定 | 比较 |
|---|---|
| D1 | 原始 S − 无 S |
| D2 | new S′ − 无 S |
| D3 | new S′ − 原始 S |
| D4 | 原始 S − 原版 COMMOT |
| D5 | new S′ − 原版 COMMOT |

描述性:无 S − 原版 COMMOT;每套数据各自的结果;按物种、按\"已看过/新数据\"分组的合并结果。

## 1. 数据(`datasets.csv`,22 套)

### 1.1 清单

| 组 | 数据 | 物种 | 平台 | 来源 |
|---|---|---|---|---|
| 已看过(4) | `post` 鼠脑矢状后部 | 小鼠 | Visium | COMMOT 论文;实验二 |
| | `ant` 鼠脑矢状前部 | 小鼠 | Visium | 10x 同一批公开数据;实验二 |
| | `breast` 人乳腺癌 Block A 切片 1 | 人 | Visium | COMMOT 论文;实验二扩大版 |
| | `seqfish` 体感皮层 523 细胞 | 小鼠 | seqFISH+ | COMMOT 论文;实验二扩大版 |
| **新数据(18,判定用)** | `slideseq` 海马 41,786 bead | 小鼠 | Slide-seqV2 | COMMOT 论文(Zenodo 7272562) |
| | `m_post2`、`m_ant2`、`m_brain`、`m_cor1`、`m_cor2`、`m_kidney` | 小鼠 | Visium | 10x 公开(Space Ranger 1.1.0) |
| | `h_breast2`、`h_heart`、`h_lymph`、`h_brain1`、`h_brain2` | 人 | Visium | 10x 公开(1.1.0) |
| | `h_cereb`、`h_spinal`、`h_gbm`、`h_breast`、`h_ovarian`、`h_crc` | 人 | Visium | 10x 公开(1.2.0 \"Parent\" 全转录组样本) |

样本编号见 `multi_data.py` 的 `VISIUM`。**COMMOT 论文中没有使用**的数据(已逐个检查 Zenodo 文件):
MERFISH 下丘脑(73,655 细胞,只有 161 个基因,COMMOT 只用到 16 对)、STARmap 胎盘(7,203 细胞、903 个基因,值已标准化、有负值)、
人表皮(单细胞映射到 208 个位置、12 个基因的参考上)、果蝇胚胎(没有果蝇的 CellChatDB)。这些数据测不到足够的靶基因,无法用本评价。

### 1.2 新数据的准备规则(与实验二扩大版 `prepare-a` 相同)

- 计数 → normalize_total(目标 = 中位总计数)+ log1p;总计数为 0 的 spot 去掉(记录个数)。
- 配对:该物种的 CellChatDB v2(jinworks/CellChat `75253cd`),分泌型 → 扩散,细胞接触 → 接触;COMMOT 过滤规则:
  每个亚基在 ≥ 5% 的 spot 中检出;复合物表达取亚基最小值。
- 坐标换成 µm。Visium:按 `spot_diameter_fullres` = 65 µm 换算,相邻 spot 中心距必须为 100 µm(±2%),接触 = 自身 + 六边形相邻。
- 10x 文件第一次下载时记录 SHA256(`source.json`),之后每一步都核对;已有文件不覆盖。
- **下载或准备失败的数据集在任何 OT 之前排除**,写入 `scores/availability.json` 并报告。

### 1.3 Slide-seqV2 的特别处理

- 使用 Zenodo 文件中的 `data/adata.h5ad`(MD5 `e8ae8c56…`)。`X` 只有 4,000 个高变基因,所以用 `raw`(17,733 个基因)。
  `raw` = log1p(normalize_total,目标 432),计数还原为 expm1(raw) × total_counts / 432 并取整(本地检查:最大取整偏差 0.499,阈值 0.5)。
- 坐标单位按 **0.65 µm** 换算。这是推断值:换算后相邻 bead 中心距中位数 10.2 µm(bead 直径 10 µm),坐标范围 3.17 × 3.14 mm(puck 直径 3 mm)。
  脚本要求换算后的中位间距在 8–13 µm 之间,否则停止。
- 接触 = 自身 + 2 × 中位最近邻距离(20.4 µm)以内的 bead(与 seqFISH+ 相同的规则)。
- COMMOT 论文在这套数据上用 dis_thr = 200 坐标单位(约 130 µm)和 COMMOT v1 库的 55 对;本实验按固定参数(363 µm)和上面的规则。
- 本地试跑(准备与 OT,用替身打分):45 对(扩散 5、接触 40)、31 个受体;四个条件中都能评价的受体只有 **4 个**。
  所以 Slide-seqV2 在按受体加权的合并判定中权重很小。

## 2. 分数

### 2.1 原始 S(基因层,与实验二相同)

- 按物种把所有可用数据的面板合在一起打分:V12 两种输入顺序取平均;复合物取全部亚基对的最大值;全长,不截断。
- 无分数的配对(亚基没有 UniProt 映射)取同类型已打分配对的中位数(实验二规则)。
- **分数门槛:** 4 套已看过的数据,本次的 `s_raw` 与已提交的设计表(`datasets.csv` 的 `old_designs`)逐对比较,
  已打分的配对集合相同,差 ≤ 1e-4;否则停止。

### 2.2 new S′(isoform 层)

- **定义:** S′(i_p, j_q) = S(i_p, j_q) / Σ_{p′, q′} S(i_p′, j_q′),分母是同一 LR 基因对 (i, j) 的全部 isoform 组合。
- **isoform:** 该基因 UniProt reviewed 条目中**有序列**的 isoform(Displayed、Described);一个 isoform 只取一个编号
  (以本条目 accession 开头的那个;例如 Ncam1 isoform 3 有 P13595-3 和 P13594-1 两个编号)。canonical 序列必须与基因层打分所用序列的 SHA256 相同。
- **拆分:** 单基因实体且有 ≥ 2 个 isoform 才拆成 isoform 实体;复合物不拆。
- **预算:** isoform 实体 = 基因预算 × 1/n(均匀 π;Visium 测不到 isoform 比例,这是假设)。
- **打分:** 每个组合用 V12 打分(规则同 2.1)。某基因对有组合缺分数时,该基因对的 S′ 全部取 1/n。
- **评价:** 受体基因收到的信号 = 其所有 isoform 实体收到的信号之和。
- **canonical 门槛:** 只由 canonical 序列组成的序列对,isoform 打分与基因层打分之差 ≤ 1e-4;否则停止。
- **规模(写计划时本地统计,一个 isoform 一个编号):** 小鼠 384 个面板基因中 122 个有 ≥ 2 个 isoform,后部 540 对 → 1,583 个组合;
  人乳腺癌 389 个基因中 223 个有 ≥ 2 个,523 对 → 2,652 个组合(最多 VEGFA–FLT1,136 个)。

## 3. OT 条件(每套数据 4 个)

| 条件 | 实现 | cost |
|---|---|---|
| 原版 COMMOT | `commot_baseline.py --weights 1 0 0 0`(COMMOT 官方 `cot_sparse`,commit d117445) | COMMOT 自己的:距离 / 最大可用距离;不区分接触与扩散 |
| 无 S | `sprime_ot.py` 条件 `collapse_no_ppi` | log(1 + d / r₀) |
| 原始 S | `sprime_ot.py` 条件 `collapse_raw` | log(1 + d / r₀) − log S |
| new S′ | `sprime_ot.py` 条件 `iso_sprime` | log(1 + d / r₀) − log S′(isoform 实体) |

- **固定参数(全部条件):** ε = 0.2,ρ = 1,截断 363.0757 µm,最多 50,000 次迭代,停止阈值 1e-11;我们的 cost 用 r₀ = 50 µm,β = 1。
- 原版 COMMOT 使用同一份输入和同一面板(与实验二扩大版的 COMMOT 参照相同)。
- **≥ 15,000 个 spot 的数据(只有 Slide-seqV2):** 原版 COMMOT 只传入截断以内的距离(稀疏矩阵)。COMMOT 官方代码本身支持这种输入,
  问题完全相同;单元测试在合成数据上验证了稀疏与稠密两种方式给出相同的运输方案(位置相同,运输量差 ≤ 1e-14)。
- 求解器全部为 CPU(本地试跑:Slide-seqV2 我们的条件约 1,000 万个元素、15–17 s;COMMOT 108 s)。

## 4. 评价(与实验二相同)

- 每个受体:接收信号与其下游靶基因平均表达的偏 Spearman 相关(控制受体表达)。
  靶基因来自 scSeqComm(小鼠 `TF_PPR_REACTOME_mouse` + `TF_TG_TRRUSTv2_RegNetwork_High_mouse`;人类 KEGG + REACTOME PPR + TRRUSTv2),前 10 个 TF。
- 每套数据的受体集合 = 四个条件下都有定义的受体。M = 该集合上的平均。

## 5. 判定

- **判定只用 18 套新数据,合并。** 4 套已看过的数据(实验二、实验二扩大版中已看过原始 S 的结果)只作描述。
- **统计量:** Δ = 18 套数据中所有受体的差值(条件 A − 条件 B)的平均(按受体数加权)。
- **95% 区间:两层 bootstrap**,2,000 次,`numpy.random.default_rng(1)`:先对**组织块**有放回抽样(`datasets.csv` 的 `cluster`;
  同一组织块的连续切片同属一个,例如 `m_cor1`/`m_cor2`、`h_brain1`/`h_brain2`),再在每个抽到的数据集内对受体有放回抽样。
- **标签:** 区间下限 > 0 为\"改进\",上限 < 0 为\"变差\",其余为\"不确定\"。同时报告各数据集平均差 > 0 的个数和符号检验 p(描述性)。
- **失败规则:** 某数据集任一条件求解报错 → 该数据集退出判定并报告;18 套中退出超过 25%(> 4.5 套)→ 判定记为\"无法判定\"。
  达到迭代上限只报告,不排除。
- **结论按标签直接陈述**,例如 D2 为\"改进\"即\"new S′ 比无 S 好\"。D1、D2 为\"改进\"**只**说明这组分数放进 cost 后 M 提高;
  因为没有打乱对照,不能说明提高来自 V12 对具体配对的判断(第 9 节)。

## 6. 门槛

1. **单元测试**(两步都先跑):`test_plm_ot_multi`(8 项,含 COMMOT 稀疏/稠密一致)、`test_sprime_ot`(15 项,含端到端)、
   `test_exp2x`、`test_stage2_s`、`test_stage2_ppi`。写计划时本地 48 项全部通过。
2. **分数门槛**(第 1 步):2.1。
3. **canonical 门槛**(第 1 步):2.2。
4. **回归门槛**(第 2 步,在其他条件之前):4 套已看过的数据,\"无 S\" 逐受体与已提交的受体表比较(`datasets.csv` 的 `reference`),
   受体集合相同、差 ≤ 1e-12;否则停止。

## 7. 预先记录的预期

- 实验二扩大版(乳腺癌 + seqFISH+ 合并):原始 S − 无 S = +0.0061 [0.0038, 0.0085];无 S − COMMOT 在四套数据上为 +0.0104、+0.0156、+0.0067、+0.0019。
  预期 D1、D4 在新数据上多半也为正。
- 实验二:后部切片原始 S 改进 +0.0082,前部 +0.0003(不确定)。
- isoform 打分测试中 V12 不能区分 isoform(FGFR IIIb/IIIc 的 S′ 都在 0.486–0.514)。所以 new S′ 多数情况下约为 1/n,
  −log S′ ≈ log n(n = 组合数;人类数据 n 可达 136,log 136 = 4.91,而距离项在截断处为 2.11)。预期 new S′ 会明显减少组合多的配对的运输量;
  对 M 的影响方向事先不确定。

## 8. 执行(在 `isoform_commot/` 目录下,顺序不能变)

1. 提交本计划、`datasets.csv` 和代码。
2. 第 1 步冒烟:`bash reports/plm_ot_multi_01/run_multi_prepare.sh --smoke --runs analysis_multi_prep_smoke --checkpoint … --base-model …`
   (只准备 slideseq、m_kidney、h_heart 三套新数据;每个物种打 6 对;门槛只记录不执行)。
3. 第 1 步正式:`--runs analysis_multi_prep --results reports/plm_ot_multi_01/scores`;提交 `scores/`。
4. 第 2 步冒烟:`bash reports/plm_ot_multi_01/run_multi.sh --smoke --runs analysis_multi_smoke --jobs 8`(前两套数据,200 次迭代,不解释)。
5. 第 2 步正式:`--runs analysis_multi_main --results reports/plm_ot_multi_01/summary --jobs 8`;提交 `summary/`。
6. Claude Science 读结果写 `results.md`。

环境:commot-research(数据、打分以外的全部步骤);plminteract(`plm_score.py`)。第 1 步需要访问 cf.10xgenomics.com、zenodo.org、rest.uniprot.org。

## 9. 已知局限

1. **没有打乱对照(用户决定)。** 实验二中,同类型内打乱的 V12 分数让 M 提高得和真实分数一样多(后部 100/100、前部 99/100 的打乱高于无 S)。
   所以本实验的 D1、D2 即使为\"改进\",也不能归因于 V12 对具体配对的判断。
2. **new S′ 的 π 未知**(均匀假设);V12 在 isoform 层面没有通过区分测试,S′ 主要反映组合个数。
3. 17 套 Visium 不在 COMMOT 论文中;Slide-seqV2 的坐标换算是推断值,且只贡献 4 个受体。
4. 连续切片(同一组织块)不是独立样本,已在 bootstrap 中按组织块处理;不同 Visium 样本的测序深度、组织类型差别很大。
5. 原版 COMMOT 这里是纯 collective 设置、同一面板(CellChatDB v2),不是 COMMOT 默认的四种设置混合和 v1 库(与实验二扩大版 A 线相同)。
6. 评价依赖 scSeqComm 的靶基因,是间接指标。

## 10. 写计划时已经看过的东西(透明记录)

- 实验二、实验二扩大版、实验四以及 isoform 测试的全部结果。
- COMMOT Zenodo 存档各文件的目录和 notebook(数据规模、参数);下载并检查了 Slide-seqV2 与 STARmap 两个文件。
- 本地用替身环境(假 V12 分数)完整跑通了 Slide-seqV2 的第 1 步与第 2 步冒烟,得到第 1.3 节的配对数、受体数和运行时间。
  这些 M 值来自假分数,没有意义,也没有被用来做任何设计选择。
- 17 套 Visium 没有在本地下载(10x 服务器拒绝了本地环境的请求),只核对了样本编号和文件路径格式。
