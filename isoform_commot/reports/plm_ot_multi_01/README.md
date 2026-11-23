# plm_ot_multi_01:PLM 进入 OT,22 套数据(执行说明)

计划:[`plan.md`](plan.md);数据清单:[`datasets.csv`](datasets.csv)(两者先提交,再运行)。
代码:`multi_data.py`(新数据下载与准备)、`sprime_ot.py`(isoform 拆分、S′、OT 条件)、`plm_ot_multi.py`(门槛与判定)、
`commot_baseline.py`(新增 `--sparse-distance`,默认行为不变)、`exp2x_data.py`(登记 Slide-seqV2 文件的 MD5)。
所有命令在 `isoform_commot/` 下运行。

## 前提(服务器上应已存在)

- 实验二 / 实验二扩大版的输入:`stage2_input_post/`、`stage2_input_ant/`、`stage2_input_x_breast/`、`stage2_input_x_seqfish/`
  及对应的 `stage2_genes_*`;靶基因库 `data/scseqcomm/`、`data/scseqcomm_human/`;CellChatDB `data/cellchatdb/`、`data/cellchatdb_human/`
- 已提交的结果:`reports/stage2_ppi_01/`、`stage2_ppi_02/`、`stage2_ppi_03/`(分数门槛和回归门槛要用)
- 模型:`models/plm_650m_humanV12/pytorch_model.bin`、`models/esm2_t33_650M_UR50D`;COMMOT 求解器 `vendor/`
- 网络:cf.10xgenomics.com、zenodo.org、rest.uniprot.org
- 命令行 `curl`(10x 文件用 curl 下载,见 [`amendment_01.md`](amendment_01.md))

修订:[`amendment_01.md`](amendment_01.md)(10x 文件的下载方式;更正计划第 0 节关于 sprime_ot_01 的说明);
[`amendment_02.md`](amendment_02.md)(分数门槛:Klk6–F2r、Cd96–Pvr 的映射变化,列在 [`score_gate_exempt.csv`](score_gate_exempt.csv))。
正式运行要求这三个文件已提交且未改动。

## 顺序

```bash
cd /home/liu/Research/isoform_commot
git log -1 --format=%H -- reports/plm_ot_multi_01/ && \
  git diff --quiet HEAD -- reports/plm_ot_multi_01/plan.md reports/plm_ot_multi_01/datasets.csv \
    reports/plm_ot_multi_01/amendment_01.md reports/plm_ot_multi_01/amendment_02.md \
    reports/plm_ot_multi_01/score_gate_exempt.csv && echo plan-clean

# 1. 第 1 步冒烟(3 套新数据;每个物种打 6 对;门槛只记录)
bash reports/plm_ot_multi_01/run_multi_prepare.sh --smoke --runs analysis_multi_prep_smoke \
    --checkpoint models/plm_650m_humanV12/pytorch_model.bin --base-model models/esm2_t33_650M_UR50D

# 2. 第 1 步正式 -> reports/plm_ot_multi_01/scores/ ,提交
bash reports/plm_ot_multi_01/run_multi_prepare.sh --runs analysis_multi_prep --results reports/plm_ot_multi_01/scores \
    --checkpoint models/plm_650m_humanV12/pytorch_model.bin --base-model models/esm2_t33_650M_UR50D
git add reports/plm_ot_multi_01/scores && git commit -m "plm_ot_multi_01: step 1 data + scores (plan <hash>)"

# 3. 第 2 步冒烟(前两套数据,200 次迭代,不解释)
bash reports/plm_ot_multi_01/run_multi.sh --smoke --runs analysis_multi_smoke --jobs 8

# 4. 第 2 步正式 -> reports/plm_ot_multi_01/summary/ ,提交
bash reports/plm_ot_multi_01/run_multi.sh --runs analysis_multi_main --results reports/plm_ot_multi_01/summary --jobs 8
git add reports/plm_ot_multi_01/summary && git commit -m "plm_ot_multi_01: step 2 results (plan <hash>)"
```

中断后加 `--resume` 重跑第 2 步(已完成的条件跳过)。

## 停止条件(脚本自动停)

- 单元测试没有全部通过。
- 第 1 步:分数门槛(4 套已看过数据的原始 S 与已提交值之差 > 1e-4,或有分数的配对集合不同;`score_gate_exempt.csv` 列出的配对除外,见修订 02);canonical 门槛(> 1e-4);canonical 序列与基因层打分所用序列不同。
- 第 2 步:回归门槛(4 套已看过数据的\"无 S\"与已提交受体表之差 > 1e-12,或受体集合不同)。

某套新数据下载或准备失败**不会**停止,会记入 `scores/availability.json`;第 2 步某个条件求解失败也不会停止,会在汇总中列为排除。
停下时不要改代码或计划重跑,把 `analysis_*/run.log` 和 `analysis_*/logs/` 交回来。

## 汇报时请附上

- 第 1 步(修订 02):两个物种 `protein_map.csv` 中 `via synonym` 的映射、`proteins_candidates.csv` 中被拒绝的映射
- 第 1 步:`scores/availability.json`、`scores/data_report.json`、`scores/gates/*.json`、`scores/{mouse,human}/combo/score_report.json` 中的 `canonical_gate`
- 第 2 步:`summary/decisions.json` 中 `undetermined`、`excluded`、`pooled.decision_new` 的 D1–D5、`summary/M_per_dataset.csv`
- 各条件的迭代次数与是否到上限(`summary/cases/*.json`)、两步的运行时间、每一步的 commit 号
