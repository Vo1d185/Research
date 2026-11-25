# sprime_paper_01:new S′ 进入 OT,COMMOT 论文的数据、参数和两种评测(执行说明)

计划:[`plan.md`](plan.md)(先提交,再运行);修订:[`amendment_01.md`](amendment_01.md)(UniProt 取数对网络中断重试)。正式运行要求两者都已提交且未改动。代码:`sprime_paper.py`、`test_sprime_paper.py`(新);
`exp2x.py`、`exp2x_data.py`、`sprime_ot.py`、`commot_baseline.py`、`gpu_unot.py` 沿用,不改动。所有命令在 `isoform_commot/` 下运行。

## 前提(服务器上应已存在,都来自实验二扩大版)

- B 线输入:`stage2_input_xb_post/`、`stage2_input_xb_breast/`、`stage2_input_xb_seqfish/`
- 已提交的 B 线分数与结果:`reports/stage2_ppi_03/scores/{mouse_B,human_B}/`、`reports/stage2_ppi_03/summary/b_line/`
- Zenodo 存档:`data/zenodo_7272562/`(`downstream_gene_correlation.zip`、`visium-mouse-brain.zip`、
  `visium-human-breast_cancer.zip`、`seqfishplus-mouse-sscortex.zip`);论文输出文件解压目录 `data/paper_outputs/`
  (B 线 `prepare-b` 用的同一个目录;不在时会从存档重新解压,并按 SHA256 核对)
- 模型:`models/plm_650m_humanV12/pytorch_model.bin`、`models/esm2_t33_650M_UR50D`;COMMOT 求解器 `vendor/`
- 环境:`commot-research`(CPU)、`plminteract`(V12 打分,GPU)、`inject-gpu`(我们的 OT,GPU)
- 网络:rest.uniprot.org(isoform 取数)

## 顺序

```bash
cd /home/liu/Research/isoform_commot
git log -1 --format=%H -- reports/sprime_paper_01/ && \
  git diff --quiet HEAD -- reports/sprime_paper_01/plan.md reports/sprime_paper_01/amendment_01.md && echo plan-clean

# 1. 第 1 步冒烟(每个物种打 6 对;canonical 门槛只记录;0c 门槛照常)
bash reports/sprime_paper_01/run_paper_prepare.sh --smoke --runs analysis_paper_prep_smoke \
    --checkpoint models/plm_650m_humanV12/pytorch_model.bin --base-model models/esm2_t33_650M_UR50D

# 2. 第 1 步正式 -> reports/sprime_paper_01/scores/ ,提交
bash reports/sprime_paper_01/run_paper_prepare.sh --runs analysis_paper_prep --results reports/sprime_paper_01/scores \
    --checkpoint models/plm_650m_humanV12/pytorch_model.bin --base-model models/esm2_t33_650M_UR50D
git add reports/sprime_paper_01/scores && git commit -m "sprime_paper_01: step 1 scores (plan <hash>)"

# 3. 第 2 步冒烟(只 seqfish,完整迭代,门槛照常)
bash reports/sprime_paper_01/run_paper.sh --smoke --runs analysis_paper_smoke --gpu-env inject-gpu

# 4. 第 2 步正式 -> reports/sprime_paper_01/summary/ ,提交
bash reports/sprime_paper_01/run_paper.sh --runs analysis_paper_main --results reports/sprime_paper_01/summary \
    --jobs 3 --gpu-env inject-gpu --gpu-jobs 3
git add reports/sprime_paper_01/summary && git commit -m "sprime_paper_01: step 2 results (plan <hash>)"
```

中断后加 `--resume` 重跑第 2 步(已完成的部分跳过)。`--test-nitermax` 只用于本地代码检查,正式运行会拒绝。

## 停止条件(脚本自动停)

- 单元测试没有全部通过。
- 第 1 步:B 线输入的 SHA256 与已提交打分记录不同;0c 未复现(对数不同或均值差 > 0.001);canonical 门槛不通过(> 1e-4)。
- 第 2 步:GPU 门槛不通过;回归门槛不通过(平均绝对差 > 5e-5 或最大绝对差 > 1e-2,或 LR 对集合不同);任何一个求解报错。

停下时不要改代码或计划重跑,把 `analysis_*/run.log` 和 `analysis_*/logs/` 交回来。

## 汇报时请附上

- 第 1 步:`scores/gates/cluster_ref_*.json`、`scores/cluster/*/cluster_eval.json`(聚类数、过滤后对数、scanpy 版本)、
  `scores/{mouse_B,human_B}/combo/score_report.json` 中的 `canonical_gate`、`n_combos`、`n_combos_unscored`;用时
- 第 2 步:`summary/decisions.json` 中 8 项判定的 `pooled`(delta、ci95、label)和 `per_dataset`;`summary/gates/regression_*.json`;
  `summary/spot_level.csv`、`summary/cluster_level.csv`;各条件的迭代次数与是否到上限(`summary/cases/*.json`、
  `summary/cases/*_commot_summary.csv`);两步的运行时间、每一步的 commit 号
