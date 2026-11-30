# sprime_new_01:new S′、原版 COMMOT、不加 S,在 13 套没用过的数据上

计划:[plan.md](plan.md)(先提交,再运行);修订 01:[amendment_01.md](amendment_01.md)(UniProt 缓存门槛)。数据表:[datasets.csv](datasets.csv)。

| 文件 | 作用 | 环境 |
|---|---|---|
| `../../sprime_new.py` | UniProt 门槛(修订 01)、分数门槛(与已提交分数比较)、GPU 回归门槛、汇总(D1–D3)、数据集列表 | commot-research |
| `../../test_sprime_new.py` | 单元测试(11 项) | commot-research |
| `../../multi_data.py` | 新增 `VISIUM_NEW`(13 个 10x 1.3.0 样本)和 `prepare-visium --plan`;原 `VISIUM` 未改 | commot-research |
| `run_prepare.sh` | 第 1 步:下载、准备、基因层与 isoform 层 V12 打分(GPU)、分数门槛;不跑 OT | commot-research + plminteract |
| `run.sh` | 第 2 步:GPU 门槛、原版 COMMOT(CPU)、无 S 与 new S′(GPU)、汇总 | commot-research + inject-gpu |

已有文件只调用,没有改动:`sprime_ot.py`、`gpu_unot.py`、`stage2_ppi.py`、`proteins.py`、`plm_score.py`、`stage2_s.py`、
`commot_baseline.py`、`exp2x.py`、`plm_ot_multi.py`。

## 给 VS Code 插件的指令

**第 0 步**(合并代码后)

> 在 isoform_commot/ 下确认 reports/sprime_new_01/plan.md、datasets.csv、run_prepare.sh、run.sh,以及 sprime_new.py、
> test_sprime_new.py、multi_data.py 都已提交且没有未提交的改动,记下提交号。
> 在 commot-research 环境运行 `python -m unittest test_sprime_new test_sprime_ot test_plm_ot_multi test_stage2_s test_stage2_ppi`,
> 汇报通过的项数。再分别在 plminteract 和 inject-gpu 环境运行
> `python -c "import torch; print(torch.cuda.is_available(), torch.cuda.get_device_name(0))"`,汇报输出。

**第 1 步**

> 先读 amendment_01.md。正式运行前把 data/sprime_new_uniprot 改名为 data/sprime_new_uniprot_smoke(如果存在)。
> 按 plan.md 第 7 节第 2、3 项执行 run_prepare.sh:先冒烟,检查通过条件,再正式运行。
> 不修改 plan.md、datasets.csv 和代码;出错或门槛失败就停下,报告错误输出和对应的日志文件。
> 完成后提交 reports/sprime_new_01/scores/。汇报:
> - scores/availability.json 中每套数据是否可用及原因;
> - scores/data_report.json 中每套数据的 spots、pairs、receptors,以及 scoring 部分;
> - scores/gates/ 下 4 个 seq_gate 文件的 compared、skipped_sequence_changed、max_abs_diff、passed;plm_gpu.txt 的内容;
> - scores/gates/uniprot_mouse.json、uniprot_human.json 的 accessions、missing、same_protein_map、passed;
> - 每个物种 combo/score_report.json 中 canonical_gate 的结果;
> - 用时和提交号。

**第 2 步**(第 1 步提交之后)

> 按 plan.md 第 7 节第 4、5 项执行 run.sh:先冒烟,检查通过条件,再正式运行(中断后加 --resume)。
> 不修改 plan.md 和代码;门槛失败就停下并报告。
> 完成后提交 reports/sprime_new_01/summary/。汇报:
> - summary/gates/ 下 gpu_env.txt、gpu_equivalence.json(max_rel_diff、passed)、两个 gpu_regression 文件(max_abs_diff、missing_here、passed);
> - decisions.json 中 decision 部分:undetermined、datasets、clusters,D1/D2/D3 的 delta、ci95、label、datasets_positive;
> - excluded 列表;每套数据三个条件的 device、niter 和 cap_reached(per_dataset.status);
> - run_info.json 的用时和提交号。
> 只汇报数字,不写解释。
