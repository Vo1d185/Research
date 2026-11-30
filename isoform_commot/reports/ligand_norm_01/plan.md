# 按配体受体数归一化(S = 1/k)在没用过的数据上的确认性检验(ligand_norm_01)

**状态:预注册计划。** 2026-11-30 定稿。本文件、`datasets.csv` 和代码(`ligand_norm.py`、`multi_data.py`)提交后才运行
第 1 步(下载与准备);第 1 步的结果提交后才运行第 2 步(OT 与评价)。两个脚本的正式运行都检查这些文件已提交且没有改动。

**依据与用户决定(2026-11-30):**
- 用户选定方向 B:把"改进来自按配体归一化的形式,1/k 有同样效果"做成确认性检验,**在没看过的数据集上验证**。
- 至今关于 1/k 的证据全部是描述性或探索性的(第 8 节):实验二扩大版(`stage2_ppi_03`)把 1/k 列为描述性对照;
  `bindpred_ot_01` 在两张鼠脑切片上报告过 1/k − 无 S;`plm_ot_multi_01` 没有跑 1/k。
- 本实验**不用任何 PLM 分数**,也不涉及 isoform。

## 0. 问题与判定

cost:C = log(1 + d/r₀) − log S。只改变 S。k_L = 该数据集面板(`lr.csv`)中配体 L 的受体数,与 `stage2_s.py` 的 `uniform` 完全相同。

| 代号 | 比较 | 回答的问题 | 地位 |
|---|---|---|---|
| **H1** | `uniform` − `no_ppi` | S = 1/k 是否比不加 S 更好 | **主要判定(唯一的确认性主问题)** |
| H2 | `uniform` − `const` | 改进是否不只是"所有配对一起降低运输量" | 次要判定 |
| H3 | `uniform` 对 `perm`(打乱 k) | 是否必须是**该配体自己的** k | 次要判定 |
| H4 | `uniform` − 原版 COMMOT | 是否比原版 COMMOT 好 | 次要判定 |

描述性:`const` − `no_ppi`、`no_ppi` − COMMOT;按物种、按保存方式(FFPE / 新鲜冷冻)分组;各数据集的结果;总运输量;
前 5 / 前 20 个 TF 时的 H1;22 套旧数据上的 H1、H2、`const` − `no_ppi`。

次要判定不做多重比较校正,结论中注明它们是次要的。

## 1. 数据(`datasets.csv`)

### 1.1 判定用的新数据(13 套,任何实验都没有用过)

10x 公开 Visium,Space Ranger 1.3.0,登记在 `multi_data.py` 的 `VISIUM_LNORM`:

| 代号 | 10x 样本 | 物种 | 保存方式 | 组织块(cluster) |
|---|---|---|---|---|
| `hf_breast` | Visium_FFPE_Human_Breast_Cancer | 人 | FFPE | human_ffpe_breast |
| `hf_prostate` | Visium_FFPE_Human_Prostate_Cancer | 人 | FFPE | human_ffpe_prostate_cancer |
| `hf_prostate_if` | Visium_FFPE_Human_Prostate_IF | 人 | FFPE | human_ffpe_prostate_cancer |
| `hf_prostate_normal` | Visium_FFPE_Human_Normal_Prostate | 人 | FFPE | human_ffpe_prostate_normal |
| `hf_prostate_acinar` | Visium_FFPE_Human_Prostate_Acinar_Cell_Carcinoma | 人 | FFPE | human_ffpe_prostate_acinar |
| `hf_ovarian` | Visium_FFPE_Human_Ovarian_Cancer | 人 | FFPE | human_ffpe_ovarian |
| `hf_cervical` | Visium_FFPE_Human_Cervical_Cancer | 人 | FFPE | human_ffpe_cervical |
| `hf_intestinal` | Visium_FFPE_Human_Intestinal_Cancer | 人 | FFPE | human_ffpe_intestinal |
| `h_breast3` | Visium_Human_Breast_Cancer | 人 | 新鲜冷冻 | human_ff_breast_130 |
| `mf_brain` | Visium_FFPE_Mouse_Brain | 小鼠 | FFPE | mouse_ffpe_brain |
| `mf_brain_if` | Visium_FFPE_Mouse_Brain_IF | 小鼠 | FFPE | mouse_ffpe_brain |
| `mf_kidney` | Visium_FFPE_Mouse_Kidney | 小鼠 | FFPE | mouse_ffpe_kidney |
| `m_olfactory` | Visium_Mouse_Olfactory_Bulb | 小鼠 | 新鲜冷冻 | mouse_olfactory_bulb |

- 选择规则:10x 公开的全转录组 Visium 中,不在 `plm_ot_multi_01` 的 22 套里(那 22 套正是 scanpy `visium_sge` 列出的全部样本)。
  靶向面板(Targeted_*)不用:基因太少,测不到靶基因。
- **IF 染色切片与对应的 H&E 切片归入同一组织块。** 它们可能来自同一组织块;合并是保守的做法(bootstrap 时一起抽)。
- **样本编号是写计划时凭记忆列出的。** 云端环境连不上 10x 网站,无法逐个核对;服务器下载失败的样本按 1.2 节排除。
- FFPE 样本是探针法测序,基因数比新鲜冷冻样本少;这是平台差别,按 1.3 节的同一规则处理,不另作调整。

### 1.2 可用性与排除(第 1 步,在任何 OT 之前)

- 下载与登记方法与 `plm_ot_multi_01` 修订 01 相同:curl(curl 自己的默认请求标识)下载,`multi_data.py register-visium`
  检查文件格式并记录 SHA256;之后每一步都核对。
- 下载、登记或准备失败的样本写入 `prep/availability.json`,**在任何 OT 之前排除**。
- **最低数量:** 可用的新数据 ≥ 8 套,且来自 ≥ 6 个组织块。不够时停在第 1 步,不跑 OT;
  可以另写修订补充新的候选样本(此时还没有任何结果,补充不受结果影响)。

### 1.3 准备规则(与 `plm_ot_multi_01` 1.2 节相同)

- 计数 → normalize_total(目标 = 中位总计数)+ log1p;总计数为 0 的 spot 去掉(记录个数)。
- 该物种的 CellChatDB v2(`75253cd`),分泌型 → 扩散,细胞接触 → 接触;COMMOT 过滤规则(每个亚基在 ≥ 5% 的 spot 中检出);
  复合物取亚基最小值。
- 坐标换成 µm(`spot_diameter_fullres` = 65 µm);相邻 spot 中心距必须为 100 µm(±2%);接触 = 自身 + 六边形相邻。
- 靶基因库:小鼠 `data/scseqcomm`,人 `data/scseqcomm_human`(与 `plm_ot_multi_01` 相同)。

### 1.4 旧数据(22 套,只作描述和门槛)

`plm_ot_multi_01` 的 22 套数据,使用服务器上已准备好的输入,不重新准备。
其中 18 套的"无 S"结果已经看过,4 套(post、ant、breast、seqfish)的 1/k 结果也已经看过,所以只作描述。

## 2. 固定参数(全部条件)

ε = 0.2,ρ = 1,扩散截断 363.0757 µm,r₀ = 50 µm,最多 50,000 次迭代,停止阈值 1e-11,CPU 求解器(`research.solve_sparse`)。
与 `plm_ot_multi_01`、`stage2_ppi_03` 的 A 线完全相同。

## 3. 条件

| 条件 | S | 新数据 | 旧数据 |
|---|---|---|---|
| `no_ppi` | 1 | 是 | 是 |
| `uniform` | 1/k_L | 是 | 是 |
| `const` | exp(配对平均的 log(1/k_L)),所有配对取同一个值 | 是 | 是 |
| `perm_001` … `perm_050` | 1/k,但 k 在配体之间打乱(种子 1–50) | 是 | 否 |
| `ref_commot` | 原版 COMMOT(`commot_baseline.py --weights 1 0 0 0`,同一输入、同一面板、同一 ε/ρ/截断) | 是 | 否 |

- **`const` 的含义:** −log S 在配对上的平均值与 `uniform` 相同,但不区分配体。
  ρ = 1 的非平衡 OT 中,cost 整体升高本身就会减少总运输量(`plm_ot_multi_01` 5.2 节);`const` 用来把这部分效应分出来。
- **`perm` 的规则:** 每个配体一个 k 值;在"类型组合"相同的配体之间打乱(只有扩散配对的配体一组,只有接触配对的一组,两种都有的一组),
  `numpy.random.default_rng(种子)`。每个配体自己的所有配对仍取同一个 S。这样保留 k 值的分布和类型结构,只打断"k 属于哪个配体"。
- ε = 0.2 时 Gibbs 核中 S 以 1/ε = 5 次方进入:1/k 让受体数为 k 的配体的核整体乘以 k⁻⁵。

## 4. 评价与统计

### 4.1 指标(与 `plm_ot_multi_01` 第 4 节相同)

- 每个受体:接收信号与下游靶基因平均表达的偏 Spearman(控制受体表达),前 10 个 TF。
- 每套数据的共同受体集合 = 该数据集所有条件(新数据含 `ref_commot` 和全部有效的 `perm`)下偏 Spearman 都有定义的受体。
  M = 该集合上的平均。

### 4.2 H1、H2、H4

- Δ = 全部新数据所有共同受体的差值(条件 A − 条件 B)的平均(按受体数加权)。
- 95% 区间:两层 bootstrap,2,000 次,`numpy.random.default_rng(1)`:先对组织块有放回抽样,再在抽到的数据集内对受体有放回抽样
  (`plm_ot_multi.pooled`,与 `plm_ot_multi_01` 完全相同)。
- 标签:下限 > 0 为"改进",上限 < 0 为"变差",其余为"不确定"。同时报告各数据集平均差 > 0 的个数和符号检验 p(描述性)。

### 4.3 H3(置换检验,规则同 `stage2_ppi_03` 的 D1)

- 每套新数据:z = (M_uniform − perm 的 M 均值) / perm 的 M 标准差;Z_obs = 各数据集 z 之和。
- 每个种子 k:Z_k = 各数据集 (M_perm_k − 均值) / 标准差 之和(所有数据集用同一组种子)。
- p = (1 + #{Z_k ≥ Z_obs}) / (1 + N)。p ≤ 0.05 为"k 的配体对应关系起作用",否则为"未显示"。N = 50 时最小 p = 0.0196。
- 某个种子在任一新数据集上求解失败,该种子在所有数据集上都去掉(N 相应减少,报告)。
  某数据集的 50 次打乱结果完全相同(标准差为 0)时,该数据集不参与 H3(报告)。

### 4.4 失败与无法判定

- 新数据集的 `no_ppi`、`uniform`、`const`、`ref_commot` 任一求解报错 → 该数据集退出全部判定并报告。
- 退出后剩下的新数据 < 8 套或 < 6 个组织块 → 全部判定记为"无法判定"。
- 达到迭代上限只报告,不排除。

## 5. 结论(按标签直接陈述)

| H1 | H2 | H3 | 结论 |
|---|---|---|---|
| 改进 | 改进 | k 起作用 | 按配体受体数归一化在新数据上改进了推断,且改进来自逐配体的分配、并且必须是该配体自己的 k |
| 改进 | 改进 | 未显示 | 改进来自逐配体的分配,但不能说明必须是该配体自己的 k |
| 改进 | 不确定或变差 | 任意 | 1/k 有改进,但不能排除只是总运输量下降的效果 |
| 不确定 | 任意 | 任意 | 1/k 的改进没有在新数据上复现 |
| 变差 | 任意 | 任意 | 1/k 在新数据上让结果变差 |

H4 单独陈述("比原版 COMMOT 好 / 差 / 无法区分")。所有结论都只针对本评价(靶基因偏 Spearman)。

## 6. 门槛

1. **单元测试**(两步都先跑):`test_ligand_norm`(9 项,包括与 `stage2_s.py` 的 `no_ppi`、`uniform` 逐受体相同 ≤ 1e-12)、
   `test_stage2_s`、`test_plm_ot_multi`。写计划时本地 29 项全部通过。
2. **回归门槛**(第 2 步,在其他条件之前):
   - 22 套旧数据:本脚本的 `no_ppi` 与 `plm_ot_multi_01/summary/<数据>_receptor_partial_spearman.csv` 的 `no_s` 列逐受体比较,
     表中每个受体都必须有定义,差 ≤ 1e-12;
   - post、ant、breast、seqfish:本脚本的 `uniform` 与 `stage2_ppi_03/summary/a_line/<数据>_receptor_partial_spearman.csv`
     的 `uniform` 列比较,规则同上。
   - 任一失败即停止。

## 7. 执行(在 `isoform_commot/` 目录下,顺序不能变)

1. 提交本计划、`datasets.csv`、`ligand_norm.py`、`test_ligand_norm.py`、`multi_data.py` 和两个脚本。
2. 第 1 步冒烟:`bash reports/ligand_norm_01/run_prepare.sh --smoke --runs analysis_lnorm_prep_smoke`(只下载并准备 2 套)。
3. 第 1 步正式:`--runs analysis_lnorm_prep --results reports/ligand_norm_01/prep`;提交 `prep/`。
   如果 `prep/data_report.json` 的 `enough_for_decision` 为 false,停下来汇报(1.2 节)。
4. 第 2 步冒烟:`bash reports/ligand_norm_01/run.sh --smoke --runs analysis_lnorm_smoke --jobs 8`
   (1 套新数据、1 套旧数据,200 次迭代,2 个打乱;不解释任何数值)。
5. 第 2 步正式:`--runs analysis_lnorm_main --results reports/ligand_norm_01/summary --jobs 8`;提交 `summary/`。
6. 结果由 Claude 读取并写 `results.md`。

环境:commot-research。第 1 步需要访问 cf.10xgenomics.com。
规模:新数据约 13 × 53 = 689 次求解 + 13 次 COMMOT,旧数据 66 次求解;按 `plm_ot_multi_01` 的速度(88 次求解 495 秒,8 个进程)
估计 1–2 小时。

## 8. 预先记录的预期

已有的 1/k − 无 S(全部为描述性或探索性,同样的 ε = 0.2、ρ = 1、β = 1):

| 数据 | 来源 | Δ | 95% 区间 |
|---|---|---|---|
| post | bindpred_ot_01 | +0.0124 | [0.0059, 0.0207] |
| ant | bindpred_ot_01 | +0.0080 | [0.0034, 0.0133] |
| breast | stage2_ppi_03 | +0.0018 | [−0.0002, 0.0039] |
| seqfish | stage2_ppi_03 | +0.0171 | [0.0134, 0.0210] |
| 四套合并 | stage2_ppi_03 | +0.0099 | [0.0078, 0.0122] |

- 预期 H1 多半为正,但效应大小可能小于上表:人类数据上原始 S 的增益在 `plm_ot_multi_01` 中就小得多(人 12 套 +0.0008,区间含 0)。
- 之前带 S 的条件都让总运输量减少约一半(`plm_ot_multi_01` 5.2 节),所以 H2 的方向事先不确定。
- `stage2_inject_01` 的合成数据上,1/k 在 β = 1 时合并指标为 −0.0955(敏感性设置),即在那个人为规则下没有帮助。
  真实数据与合成数据的结果方向不一致,这也是需要确认性检验的原因。

## 9. 已知局限

1. 新数据全部是 10x Visium(1.3.0),其中 11 套是 FFPE;没有其他平台。FFPE 的基因数少,面板和受体数会比新鲜冷冻样本小。
2. 样本编号凭记忆列出,部分可能下载失败;最低数量规则见 1.2 节。
3. 评价依赖 scSeqComm 的靶基因,是间接指标;`stage2_section8` 已经发现这套评价对距离设计不敏感(打乱坐标后仍保留约 80%)。
4. 只用一组参数(ε = 0.2、ρ = 1)。ρ = 10 时 1/k 的作用可能不同(`stage2_inject_01` 4.4 节:边际约束强时 S 只能重新分配运输量)。
5. k 由该数据集过滤后的面板决定,不同数据集同一配体的 k 可能不同。
6. 1/k 只是一个结构性的权重,没有生物学上的受体选择信息;H1 成立也不说明任何具体配对的判断。

## 10. 写计划时已经看过的东西(透明记录)

- `stage2_ppi_03`、`bindpred_ot_01`、`plm_ot_multi_01`、`stage2_inject_01` 的全部结果(第 8 节的数字来自它们)。
- 13 套新数据:没有下载,没有看过任何数值,只列出了样本编号。
- 本地用合成小数据(`test_stage2_s.toy`)完整跑通了第 2 步(冒烟与正式两种模式、门槛、`--resume`);这些数值没有意义,
  没有被用来做任何设计选择。
