# new S′、原版 COMMOT、不加 S:13 套没用过的数据(sprime_new_01)

**状态:预注册计划。** 2026-11-30 定稿。本文件、`datasets.csv` 和代码提交后才运行第 1 步(数据与 GPU 打分);
第 1 步的结果提交后才运行第 2 步(OT 与评价)。两个脚本的正式运行都检查这些文件已提交且没有改动。

**依据与用户决定(2026-11-30):**
- 用户指定比较三个条件:**isoform 层 new S′**、**原版 COMMOT**、**不加 S(只改距离 cost)**;在**没用过的数据集**上验证。
- 用户指定:实验在服务器上由 VS Code 插件执行,**PLM 打分和我们的 OT 用 GPU**。
- 用户选择 S′ = isoform 层(导师的公式),不是配体层归一化。
- 本计划取代 `ligand_norm_01`(1/k 的确认性检验):该计划只在会话分支提交过(5dee56d),服务器上从未运行、没有下载任何数据,
  按用户决定撤回。
- 这是 `plm_ot_multi_01` 中 D2(new S′ − 无 S)、D5(new S′ − COMMOT)和"无 S − COMMOT"在新数据上的确认性重复。
  原始 S 条件不跑(用户只要求三个条件)。

## 0. 判定

| 判定 | 比较 | 对应 `plm_ot_multi_01` |
|---|---|---|
| D1 | new S′ − 原版 COMMOT | D5 |
| D2 | new S′ − 无 S | D2 |
| D3 | 无 S − 原版 COMMOT | 描述性的"无 S − COMMOT" |

三项都是预注册判定,不做多重比较校正(与 `plm_ot_multi_01` 相同)。

描述性:按物种、按保存方式(FFPE / 新鲜冷冻)分组;前 5 / 前 20 个 TF;各数据集的 M 和总运输量;
本次 13 套与 `plm_ot_multi_01` 18 套新数据合并(那 18 套的结果已经看过,只作描述)。

## 1. 数据(`datasets.csv`,13 套,任何实验都没有用过)

### 1.1 清单

10x 公开 Visium,Space Ranger 1.3.0,登记在 `multi_data.py` 的 `VISIUM_NEW`。选择规则:10x 公开的全转录组 Visium 中,
不在 `plm_ot_multi_01` 的 22 套里(那 22 套正是 scanpy `visium_sge` 列出的全部样本);靶向面板(Targeted_*)不用。

**核对(2026-11-30):** 云端环境放行 10x 后,26 个文件地址全部返回 HTTP 200,内容为二进制(h5 7.5–26.5 MB,
spatial.tar.gz 4.4–16.1 MB);13 套都已在云端下载、登记,并用 `multi_data.py prepare-visium` 准备成功(只为确认文件能读,
见第 10 节)。下表的数字来自这次准备。两个文件的 SHA256 记录在 `datasets.csv`(`sha256_h5`、`sha256_spatial`);服务器上会重新下载,SHA256 不同的数据集按 1.3 节排除。

| 代号 | 10x 样本 | 物种 | 保存 | 组织块 | spot | 基因 | 配对(扩散 / 接触) | 配体 / 受体 | 相邻间距 µm | 去掉的 0 计数 spot |
|---|---|---|---|---|---|---|---|---|---|---|
| `hf_breast` | Visium_FFPE_Human_Breast_Cancer | 人 | FFPE | human_ffpe_breast | 2,518 | 17,943 | 322 / 251 | 253 / 280 | 100.2 | 0 |
| `hf_prostate` | Visium_FFPE_Human_Prostate_Cancer | 人 | FFPE | human_ffpe_prostate_cancer | 4,371 | 17,943 | 333 / 259 | 238 / 264 | 100.2 | 0 |
| `hf_prostate_if` | Visium_FFPE_Human_Prostate_IF | 人 | FFPE | human_ffpe_prostate_cancer | 3,460 | 17,943 | 358 / 273 | 247 / 266 | 100.2 | 0 |
| `hf_prostate_normal` | Visium_FFPE_Human_Normal_Prostate | 人 | FFPE | human_ffpe_prostate_normal | 2,543 | 17,943 | 239 / 213 | 197 / 215 | 100.2 | 0 |
| `hf_prostate_acinar` | Visium_FFPE_Human_Prostate_Acinar_Cell_Carcinoma | 人 | FFPE | human_ffpe_prostate_acinar | 3,043 | 17,943 | 367 / 329 | 285 / 303 | 100.3 | 0 |
| `hf_ovarian` | Visium_FFPE_Human_Ovarian_Cancer | 人 | FFPE | human_ffpe_ovarian | 3,455 | 17,943 | 390 / 305 | 302 / 326 | 100.4 | 0 |
| `hf_cervical` | Visium_FFPE_Human_Cervical_Cancer | 人 | FFPE | human_ffpe_cervical | 2,781 | 17,943 | 372 / 212 | 237 / 246 | 100.4 | 0 |
| `hf_intestinal` | Visium_FFPE_Human_Intestinal_Cancer | 人 | FFPE | human_ffpe_intestinal | 2,660 | 17,943 | 463 / 341 | 316 / 344 | 100.3 | 0 |
| `h_breast3` | Visium_Human_Breast_Cancer | 人 | 新鲜冷冻 | human_ff_breast_130 | 4,898 | 36,601 | 180 / 133 | 150 / 164 | 100.2 | 0 |
| `mf_brain` | Visium_FFPE_Mouse_Brain | 小鼠 | FFPE | mouse_ffpe_brain | 2,264 | 19,465 | 396 / 333 | 262 / 303 | 100.2 | 0 |
| `mf_brain_if` | Visium_FFPE_Mouse_Brain_IF | 小鼠 | FFPE | mouse_ffpe_brain | 2,438 | 19,465 | 382 / 324 | 249 / 295 | 100.2 | 0 |
| `mf_kidney` | Visium_FFPE_Mouse_Kidney | 小鼠 | FFPE | mouse_ffpe_kidney | 3,124 | 19,465 | 349 / 248 | 237 / 261 | 100.3 | 0 |
| `m_olfactory` | Visium_Mouse_Olfactory_Bulb | 小鼠 | 新鲜冷冻 | mouse_olfactory_bulb | 1,185 | 32,285 | 243 / 264 | 194 / 223 | 100.1 | 0 |

- IF 染色切片与对应的 H&E 切片归入同一组织块(可能来自同一组织块;合并是保守的做法)。共 11 个组织块。
- FFPE 是探针法测序,基因数比新鲜冷冻少;按 1.2 节的同一规则处理,不另作调整。

### 1.2 准备规则(与 `plm_ot_multi_01` 1.2 节相同)

- 计数 → normalize_total(目标 = 中位总计数)+ log1p;总计数为 0 的 spot 去掉(记录个数)。
- 该物种的 CellChatDB v2(`75253cd`),分泌型 → 扩散,细胞接触 → 接触;COMMOT 过滤规则(每个亚基在 ≥ 5% 的 spot 中检出);
  复合物取亚基最小值。
- 坐标换成 µm(`spot_diameter_fullres` = 65 µm);相邻 spot 中心距必须为 100 µm(±2%);接触 = 自身 + 六边形相邻。
- 靶基因库:小鼠 `data/scseqcomm`,人 `data/scseqcomm_human`。
- 下载用 curl(curl 自己的默认请求标识),`register-visium` 检查格式并记录 SHA256(`plm_ot_multi_01` 修订 01 的方法)。

### 1.3 可用性

下载、登记、SHA256 核对(1.1 节)或准备失败的数据集写入 `scores/availability.json`,在任何打分和 OT 之前排除。
**可用的 < 8 套或 < 6 个组织块时停在第 1 步**,不打分、不跑 OT。

## 2. 分数(规则与 `plm_ot_multi_01` 第 2 节相同,只是面板不同)

### 2.1 原始 S(基因层)

- 按物种把**本实验可用数据集**的面板合在一起打分(不与旧数据合并):PLM-interact humanV12
  (`danliu1226/PLM-interact-650M-humanV12`,revision `2d0e7fb3…`),两种输入顺序取平均;复合物取全部亚基对的最大值;全长,不截断。
- 无分数的配对(亚基没有 UniProt 映射)取同类型已打分配对的中位数。
- 蛋白映射:`proteins.py map --synonyms --allow-unresolved`(与 `plm_ot_multi_01` 相同)。

### 2.2 new S′(isoform 层)

- S′(i_p, j_q) = S(i_p, j_q) / Σ_{p′,q′} S(i_p′, j_q′),分母是同一 LR 基因对的全部 isoform 组合。
- isoform:该基因 UniProt reviewed 条目中有序列的 isoform(Displayed、Described),一个 isoform 只取一个编号;
  canonical 序列必须与基因层所用序列的 SHA256 相同。
- 单基因实体且有 ≥ 2 个 isoform 才拆分;复合物不拆。isoform 实体预算 = 基因预算 × 1/n(均匀 π,假设)。
- 某基因对有组合缺分数时,该基因对的 S′ 全部取 1/n。受体收到的信号 = 其所有 isoform 实体之和。

### 2.3 GPU

- 打分在 plminteract 环境的 GPU 上运行(`plm_score.py` 自动使用 CUDA;`scores.meta.json` 记录 device)。
  第 1 步开始时检查该环境能看到 GPU,看不到就停止。

## 3. OT 条件(每套数据 3 个)

| 条件 | 实现 | 设备 | cost |
|---|---|---|---|
| 原版 COMMOT | `commot_baseline.py --weights 1 0 0 0`(COMMOT 官方 `cot_sparse`,commit d117445) | CPU(官方代码,不改) | COMMOT 自己的 |
| 无 S | `sprime_ot.py run --case collapse_no_ppi --device cuda` | GPU(inject-gpu) | log(1 + d/r₀) |
| new S′ | `sprime_ot.py run --case iso_sprime --device cuda` | GPU(inject-gpu) | log(1 + d/r₀) − log S′ |

- 固定参数(全部条件):ε = 0.2,ρ = 1,截断 363.0757 µm,最多 50,000 次迭代,停止阈值 1e-11;r₀ = 50 µm,β = 1。
- 原版 COMMOT 使用同一份输入和同一面板;本次 13 套都少于 15,000 个 spot,COMMOT 用稠密距离矩阵(与 `plm_ot_multi_01` 相同)。
- GPU 求解器是 `gpu_unot.py`(官方求解器逐行移植,float64,同样的停止规则和同样的质量 / KKT 检查),
  在 `stage2_inject_01`、`stage2_ppi_03` 中使用过;本实验另设两道 GPU 门槛(第 6 节)。

## 4. 评价与统计(与 `plm_ot_multi_01` 第 4、5 节相同)

- 每个受体:接收信号与下游靶基因平均表达的偏 Spearman(控制受体表达),前 10 个 TF。
- 每套数据的受体集合 = 三个条件下都有定义的受体;M = 该集合上的平均。
- Δ = 全部数据集所有受体的差值(A − B)的平均(按受体数加权)。
- 95% 区间:两层 bootstrap,2,000 次,`numpy.random.default_rng(1)`:先对组织块有放回抽样,再在抽到的数据集内对受体有放回抽样
  (`plm_ot_multi.pooled`,代码不变)。
- 标签:下限 > 0 为"改进",上限 < 0 为"变差",其余为"不确定"。同时报告各数据集平均差 > 0 的个数和符号检验 p(描述性)。

### 4.4 失败与无法判定

- 某数据集任一条件求解报错 → 该数据集退出判定并报告。
- 退出后剩下的数据 < 8 套或 < 6 个组织块 → 全部判定记为"无法判定"。
- 达到迭代上限只报告,不排除。

## 5. 结论(按标签直接陈述)

- D1"改进"即"new S′ 比原版 COMMOT 好";D2"改进"即"new S′ 比无 S 好";D3"改进"即"只改距离 cost 就比原版 COMMOT 好"。
  "变差"、"不确定"同理。
- **D2 为"改进"只说明 new S′ 放进 cost 后 M 提高,不能说明提高来自 V12 对具体 isoform 的判断。** 理由(已知,事先写明):
  本实验没有打乱对照和"组合数"对照(用户决定只跑三个条件);`plm_ot_multi_01` 5.1 节显示多数基因对只有 1 个组合(S′ = 1),
  其余基因对的 −log S′ 主要反映组合数;V12 在 isoform 区分测试中没有通过(FGFR 10 对中 4 对顺序正确;
  isoform 排序基准 hit@1 0.370,低于"最长 isoform"规则的 0.384)。

## 6. 门槛

1. **单元测试**(两步都先跑):`test_sprime_new`(7 项)、`test_sprime_ot`、`test_plm_ot_multi`、`test_stage2_s`(第 1 步另加
   `test_stage2_ppi`)。写计划时本地全部通过。
2. **分数门槛**(第 1 步,每个物种,基因层和 isoform 层各一次):两条序列在本次和 `plm_ot_multi_01` 中**完全相同**(SHA256)
   的序列对,本次 GPU 打分与已提交分数逐对比较,两种输入顺序的差都 ≤ 1e-4;至少比较 20 对;否则停止。
   (序列在 UniProt 更新过的对跳过并报告。)
3. **canonical 门槛**(第 1 步,`sprime_ot.py import` 内置):只由 canonical 序列组成的序列对,isoform 打分与基因层打分之差 ≤ 1e-4。
4. **GPU 门槛 1**(第 2 步,在任何条件之前):`gpu_unot.py equivalence`,后部切片输入、无 S 的 cost、ε = 0.2、ρ = 1、
   截断 363.0757 µm,固定 500 次迭代,GPU 与官方 CPU 求解器的运输量最大相对差 ≤ 1e-9。
5. **GPU 门槛 2**(第 2 步):在后部切片上用 GPU 重跑 `collapse_no_ppi` 和 `iso_sprime`(用 `plm_ot_multi_01` 已提交的分数),
   逐受体与 `plm_ot_multi_01/summary/post_receptor_partial_spearman.csv` 的 `no_s`、`new_sprime` 列比较:
   表中每个受体都必须有定义,差 ≤ 1e-6。
   1e-6 而不是 1e-12 的原因:GPU 与 CPU 的浮点运算顺序不同,停止判据每 10 次迭代检查一次,两边可能在相邻的检查点停止;
   这种差别在偏 Spearman 上预计远小于 1e-6,而本实验关心的效应在 1e-3 量级。
6. 任一门槛失败即停止,另写修订。

## 7. 执行(在服务器 `isoform_commot/` 目录下,由 VS Code 插件执行,顺序不能变)

1. 合并本分支并提交;确认本计划、`datasets.csv`、`sprime_new.py`、`test_sprime_new.py`、`multi_data.py` 和两个脚本已提交。
2. 第 1 步冒烟:`bash reports/sprime_new_01/run_prepare.sh --smoke --runs analysis_spn_prep_smoke --checkpoint models/plm_650m_humanV12/pytorch_model.bin --base-model models/esm2_t33_650M_UR50D`
   (2 套数据,每个物种打 6 对;门槛只记录、不执行)。
3. 第 1 步正式:`--runs analysis_spn_prep --results reports/sprime_new_01/scores`(其余参数同上);提交 `scores/`。
4. 第 2 步冒烟:`bash reports/sprime_new_01/run.sh --smoke --runs analysis_spn_smoke --jobs 8 --gpu-jobs 2`
   (前 2 套数据,200 次迭代;GPU 门槛 2 不执行;不解释任何数值)。
5. 第 2 步正式:`--runs analysis_spn_main --results reports/sprime_new_01/summary --jobs 8 --gpu-jobs 2`;提交 `summary/`。
6. Claude 读结果写 `results.md`。

环境:commot-research(下载、准备、映射、门槛、原版 COMMOT、汇总);plminteract(GPU 打分);inject-gpu(GPU 上的 OT)。
第 1 步需要访问 cf.10xgenomics.com 和 rest.uniprot.org。
用时参考:`plm_ot_multi_01` 第 1 步(22 套,GPU 打分)77 分钟,第 2 步(88 次求解)8 分钟;本实验数据更少,预计相近或更短。

## 8. 预先记录的预期(`plm_ot_multi_01`,18 套新数据,同样参数)

| 比较 | Δ | 95% 区间 | 为正的数据集 |
|---|---|---|---|
| new S′ − COMMOT(本次 D1) | +0.0089 | [0.0056, 0.0130] | 17 / 18 |
| new S′ − 无 S(本次 D2) | +0.0041 | [0.0023, 0.0059] | 18 / 18 |
| 无 S − COMMOT(本次 D3) | +0.0048 | [0.0022, 0.0080] | 14 / 18 |

- 那 18 套中没有 FFPE 样本;本次 11 / 13 套是 FFPE,方向和大小事先不确定。
- `sprime_paper_01` 在 COMMOT 论文自己的 3 套数据上,spot 层 new S′ − COMMOT 为 +0.0044 [0.0032, 0.0056]。

## 9. 已知局限

1. **没有打乱对照和组合数对照**(用户决定);D2 的解释受限,见第 5 节。
2. 新数据全部是 10x Visium 1.3.0,其中 11 套是 FFPE;没有其他平台。
3. isoform 比例 π 用均匀假设(Visium 测不到 isoform)。
4. 评价依赖 scSeqComm 的靶基因,是间接指标;`stage2_section8` 发现这套评价对距离设计不敏感(打乱坐标后仍保留约 80%)。
5. 原版 COMMOT 在 CPU(官方代码)、我们的条件在 GPU 上求解;两者的求解器差别由第 6 节两道门槛控制。
6. 只用一组参数(ε = 0.2、ρ = 1)。

## 10. 写计划时已经看过的东西(透明记录)

- `plm_ot_multi_01`、`sprime_paper_01`、`stage2_ppi_03`、`stage2_inject_01`、isoform 测试和 `ppiscreen_01` 的结果。
- 13 套新数据:在云端下载、登记并运行了 `prepare-visium`(只为确认 1.3.0 文件能被现有代码读取),看到了 1.1 节表中的
  spot 数、配对数、受体数。**没有跑任何 OT,没有计算任何指标,没有打分。**
- 本地用合成小数据(`test_stage2_s.toy` 等)跑通了第 2 步的冒烟和正式两种模式(GPU 换成 CPU)、两道回归门槛和 `--resume`;
  这些数值没有意义,也没有被用来做任何设计选择。
