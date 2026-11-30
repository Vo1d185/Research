# ligand_norm_01:按配体受体数归一化(S = 1/k)在新数据上的确认性检验

计划:[plan.md](plan.md)(先提交,再运行)。数据表:[datasets.csv](datasets.csv)。

| 文件 | 作用 | 环境 |
|---|---|---|
| `../../ligand_norm.py` | 条件(no_ppi / uniform / const / perm)、求解与评价、门槛、汇总 | commot-research |
| `../../test_ligand_norm.py` | 单元测试(9 项;含与 `stage2_s.py` 逐受体相同 ≤ 1e-12) | commot-research |
| `../../multi_data.py` | 新增 `VISIUM_LNORM`(13 个 10x 1.3.0 样本)和 `prepare-visium --plan`;原 `VISIUM` 未改 | commot-research |
| `run_prepare.sh` | 第 1 步:下载、登记、准备 13 套新数据;检查 22 套旧数据的输入还在(不跑 OT) | commot-research |
| `run.sh` | 第 2 步:单元测试、回归门槛、全部条件、原版 COMMOT、汇总 | commot-research |

已有文件只调用,没有改动:`stage2.py`、`stage2_s.py`、`plans.py`、`research.py`、`commot_baseline.py`、`exp2x.py`、
`exp2x_data.py`、`plm_ot_multi.py`。不用 PLM,不用 GPU。

## 给 VS Code 插件的指令

**第 0 步**(合并代码后)

> 在 isoform_commot/ 下确认 reports/ligand_norm_01/plan.md、datasets.csv、run_prepare.sh、run.sh,以及 ligand_norm.py、
> test_ligand_norm.py、multi_data.py 都已提交且没有未提交的改动,记下提交号。
> 在 commot-research 环境运行 `python -m unittest test_ligand_norm test_stage2_s test_plm_ot_multi`,汇报通过的项数。

**第 1 步**

> 按 plan.md 第 7 节第 2、3 项执行 run_prepare.sh:先冒烟,检查通过条件,再正式运行。
> 不修改 plan.md、datasets.csv 和代码;出错就停下,报告错误输出和对应的日志文件。
> 完成后提交 reports/ligand_norm_01/prep/。汇报:
> - prep/availability.json 中每套数据是否可用及原因;
> - prep/data_report.json 中每套新数据的 spots、pairs、receptors、spacing_um,以及 new_available、new_clusters_available、enough_for_decision;
> - 如果 enough_for_decision 为 false,停在这里,不要运行第 2 步;
> - 用时和提交号。

**第 2 步**(第 1 步提交之后)

> 按 plan.md 第 7 节第 4、5 项执行 run.sh:先冒烟,检查通过条件,再正式运行(中断后加 --resume)。
> 不修改 plan.md 和代码;门槛失败就停下并报告。
> 完成后提交 reports/ligand_norm_01/summary/。汇报:
> - gates/ 下每个门槛的 passed、max_abs_diff、missing_here;
> - decisions.json 中 decision 部分:undetermined、datasets、clusters,H1/H2/H4 的 delta、ci95、label、datasets_positive,H3 的 p、label、n_perm;
> - excluded 列表;
> - run_info.json 的用时和提交号。
> 只汇报数字,不写解释。
