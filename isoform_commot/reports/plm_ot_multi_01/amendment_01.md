# plm_ot_multi_01 修订 01(在任何正式运行之前提交)

写于第 1 步冒烟之后、第 1 步正式运行之前。冒烟只检查流程,没有产生任何结果;本修订不改变数据集、分数、OT 条件、评价、判定标准和门槛。

## 1. 10x Visium 文件的下载方式

- 现象(第 1 步冒烟,代码 613d479):m_kidney、h_heart 两套数据的下载都返回 HTTP 403。服务器上核对:同样的地址用 curl 默认请求返回 200,用 Python 的 HTTP 客户端(`Python-urllib/3.12`)返回 403。即 cf.10xgenomics.com 拒绝 Python 客户端。
- 修改:第 1 步脚本 `run_multi_prepare.sh` 的下载环节对 17 套 Visium 改为:
  1. `multi_data.py urls --key <key>` 给出两个文件的地址和文件名(与原 `fetch-visium` 相同的地址);
  2. 文件不存在时用 `curl -fsSL --retry 3 --retry-delay 10` 下载到 `<文件>.part`,成功后改名;HTTP 错误时不留下文件。curl 使用它自己的默认请求标识,不设置、不伪装其他客户端的标识;
  3. `multi_data.py register-visium --key <key> --folder <目录>` 登记:检查 `.h5` 的 HDF5 文件头、`spatial.tar.gz` 中有 `scalefactors_json.json` 和 tissue positions 文件;第一次登记把两个文件的 SHA256、地址、下载方式写入 `source.json`,之后每次核对,不一致即失败。已存在的文件不会被覆盖或修改。
- 之后的读取(`read_visium`)与原计划相同,按 `source.json` 核对 SHA256。
- 某套数据下载或登记失败,与原计划一样记入 `availability`,不停止;排除比例超过 25% 时按计划记为"无法判定"。
- 原 `fetch-visium` 子命令保留但不再被脚本调用。Slide-seqV2(Zenodo)的下载不变。
- 新增单元测试 3 项(`test_register`、`test_register_rejects_error_page`、`test_urls`)。

## 2. 更正计划第 0 节关于 sprime_ot_01 的说明

计划写"sprime_ot_01 未提交、未运行",与实际不符。实际情况:sprime_ot_01 的计划已提交(402e015),第 1 步冒烟运行过,失败在一个 isoform 对应多个 UniProt 编号的问题上(日志中为 P61793)。该问题已在 `sprime_ot.py` 的 `alt_products`(每个 isoform 只取一个编号)中修正,本计划的冒烟中没有再出现。sprime_ot_01 没有正式运行,没有产生结果,被本计划取代这一点不变。

## 3. 冒烟中已知、预期内的现象

- 冒烟中 canonical 门槛只记录、不执行。冒烟每个物种只打 6 对,其中没有只由 canonical 序列组成的序列对,所以 `n_keys = 0`、`passed = false`。正式运行时该门槛照计划执行。
- 冒烟用时 73 分钟(单元测试 11 秒、下载 6.5 分钟、准备 0.5 分钟、原始 S 打分 26.5 分钟、isoform 取数加打分 39 分钟)。正式运行打分对数多得多,用时会长很多。
