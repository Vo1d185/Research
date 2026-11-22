# sprime_ot_01:new S′ 进入 OT(执行说明)

计划:[`plan.md`](plan.md)(先提交,再运行)。代码:`sprime_ot.py`、`test_sprime_ot.py`。所有命令在 `isoform_commot/` 下运行。

## 前提(服务器上应已存在,来自实验二)

- 输入:`stage2_input_post/`、`stage2_input_ant/`;基因导出:`stage2_genes_post_v2/`、`stage2_genes_ant/`;靶基因库:`data/scseqcomm/`
- 已提交:`reports/stage2_ppi_01/scores/`(基因层分数、蛋白映射、序列对分数)、`reports/stage2_ppi_02/summary/`(对比用受体表)
- 模型:`models/plm_650m_humanV12/pytorch_model.bin`、`models/esm2_t33_650M_UR50D`;COMMOT 求解器 `vendor/`(`fetch_solver.py`)
- 网络:第 1 步要访问 `rest.uniprot.org`

## 顺序

```bash
cd /home/liu/Research/isoform_commot
# 0. 确认计划已提交且无改动
git log -1 --format=%H -- reports/sprime_ot_01/plan.md && git diff --quiet HEAD -- reports/sprime_ot_01/plan.md && echo plan-clean

# 1. 第 1 步冒烟(UniProt 完整取一次并保存到 data/sprime_uniprot/;只给 6 对打分)
bash reports/sprime_ot_01/run_sprime_prepare.sh --smoke --runs analysis_sprime_prep_smoke \
    --checkpoint models/plm_650m_humanV12/pytorch_model.bin --base-model models/esm2_t33_650M_UR50D

# 2. 第 1 步正式 -> reports/sprime_ot_01/scores/ ,然后提交 scores/
bash reports/sprime_ot_01/run_sprime_prepare.sh --runs analysis_sprime_prep --results reports/sprime_ot_01/scores \
    --checkpoint models/plm_650m_humanV12/pytorch_model.bin --base-model models/esm2_t33_650M_UR50D
git add reports/sprime_ot_01/scores && git commit -m "sprime_ot_01: step 1 isoforms + V12 scores (plan <hash>)"

# 3. 第 2 步冒烟(只跑后部,200 次迭代,不解释)
bash reports/sprime_ot_01/run_sprime.sh --smoke --runs analysis_sprime_smoke --jobs 7

# 4. 第 2 步正式 -> reports/sprime_ot_01/summary/ ,然后提交 summary/
bash reports/sprime_ot_01/run_sprime.sh --runs analysis_sprime_main --results reports/sprime_ot_01/summary --jobs 7
git add reports/sprime_ot_01/summary && git commit -m "sprime_ot_01: step 2 results (plan <hash>)"
```

## 停止条件(脚本会自动停)

- 单元测试没有全部通过。
- 第 1 步:canonical 序列与实验二的 SHA256 不同;canonical 门槛(与实验二的序列对分数之差 > 1e-4)。
- 第 2 步:回归门槛(`collapse_no_ppi`、`collapse_raw` 与实验二受体表之差 > 1e-12,或受体集合不同)。

停下时不要改代码或计划重跑,把日志(`analysis_*/run.log`、`analysis_*/logs/`)交回来。

## 汇报时请附上

- 两步的 `run.log` 末尾、`scores/combo/score_report.json` 中的 `canonical_gate` 与组合数、`summary/gates/*.json`
- `summary/decisions.json` 中 `per_slice.*.M`、`decisions`、`conclusion`、`confirmed`
- 各条件的迭代次数、是否到上限(`summary/cases/*.json`)
- 每一步的 commit 号
