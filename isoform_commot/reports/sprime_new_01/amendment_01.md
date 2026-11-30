# sprime_new_01 修订 01(第 1 步冒烟之后、正式运行之前提交)

写于 2026-11-30。冒烟只检查流程(2 套数据,每个物种 6 对);没有跑任何 OT,没有计算任何指标。
本修订不改变数据集、打分规则、OT 条件、评价、判定标准和门槛阈值。

## 1. 发生了什么

执行方在冒烟之后、正式运行之前发现:`run_prepare.sh` 第 5 步写的是
`[[ -f "$u/fetch.json" ]] || sprime_ot.py fetch …`。冒烟已经在 `data/sprime_new_uniprot/` 下写好了 `fetch.json`,
但它只覆盖冒烟那 2 套数据的基因(小鼠 323 个,来自 `m_olfactory`;人 444 个,来自 `hf_breast`)。
正式运行会跳过下载,直接使用这份缓存;另外 11 套数据多出来的基因在 `isoforms.csv` 里查不到,`members_table` 会把它们
当成"不拆分",S′ 静默地少算一大块 isoform,而且原计划没有任何门槛能发现。

## 2. 修改

1. **冒烟使用自己的 UniProt 目录:** `--smoke` 时 UniProt 目录为 `<runs>/uniprot`,不再写入 `data/sprime_new_uniprot`。
2. **UniProt 门槛(新增,第 1 步第 5 步,每个物种):** `sprime_new.py uniprot-gate` 检查
   - `fetch.json` 的 `status` 为 complete;
   - `fetch.json` 记录的 `protein_map_sha256` 等于本次运行的 `gene/protein_map.csv`;
   - `isoforms.csv` 与 `fetch.json` 记录的 SHA256 相同;
   - 本次 `protein_map.csv` 中的每个 accession 都出现在 `isoforms.csv` 中。

   任一不满足即停止。结果写入 `scores/gates/uniprot_<物种>.json`。
3. UniProt 目录存在但没有 `fetch.json`(下载中断)时停止,不复用、不覆盖(与 `sprime_paper_01` 修订 01 相同的规则)。
4. 单元测试新增 4 项(`test_sprime_new` 共 11 项)。两个脚本的正式运行都检查本文件已提交且没有改动。

## 3. 正式运行前的操作(执行方)

把冒烟留下的 `data/sprime_new_uniprot` 改名为 `data/sprime_new_uniprot_smoke`(该目录不在 git 中,改名可随时恢复),
然后按计划第 7 节第 3 项原样运行。新的门槛保证:即使没有改名,正式运行也会在第 5 步停下,而不是静默使用这份缓存。

## 4. 同一问题已经出现在 plm_ot_multi_01 中(核对已提交文件得到的事实)

`plm_ot_multi_01` 的 `run_multi_prepare.sh` 用的是同一句逻辑。已提交文件显示:

| | 小鼠 | 人 |
|---|---|---|
| `isoforms/fetch.json` 记录的来源 | `analysis_multi_prep_smoke/scores/mouse/gene/protein_map.csv`,2026-11-23 02:35 | 冒烟的人类 protein_map,02:56 |
| 正式运行开始 | 2026-11-23 10:55 | 同左 |
| `fetch.json` 的 protein_map SHA256 等于已提交的 protein_map | 否 | 否 |
| protein_map 中的 accession 不在 `isoforms.csv` 中 | 94 / 611 | 261 / 650 |
| 有单基因一侧不在 isoform 列表中的基因对 | 102 / 1201(8%) | 446 / 997(45%) |

也就是说,`plm_ot_multi_01` 的 new S′ 只对冒烟数据集(Slide-seqV2、m_kidney、h_heart)出现过的基因做了 isoform 拆分;
其余基因一律按"只有 1 个 isoform"处理。人类数据受影响最大。

`sprime_paper_01` 不受影响:它的 `fetch.json` 来自已提交的 protein_map(SHA256 相同),0 个 accession 缺失。

对本计划的影响:
- **第 8 节的预期数字**来自 `plm_ot_multi_01`,是在不完整的 isoform 列表上算的,只能作为粗略参照。
- **GPU 门槛 2** 仍然有效:它检查的是"GPU 重算是否等于已提交的 CPU 计算"(同样的输入,包括同样的 isoform 列表),
  是求解器的等价性检查,不涉及 isoform 列表是否完整。
- **第 0 节"本次 13 套与 `plm_ot_multi_01` 18 套新数据合并"的描述性汇总取消**:两边的 S′ 不是同一个定义。
  `run.sh` 不再传入 `plm_ot_multi_01` 的结果。
- 分数门槛(isoform 层)比较的是两次运行中序列完全相同的序列对,不受影响。

是否重跑 `plm_ot_multi_01` 的 new S′ 不在本计划范围内,由用户另行决定。
