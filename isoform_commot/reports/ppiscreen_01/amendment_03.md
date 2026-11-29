# ppiscreen_01 修订 03:补回 features()、只用 relaxed 模型、TIMER 自动探测

写于 2026-11-29,在第 2 步的 features 阶段之前。**plan.md 的判定线、数据、参数、闸门一律不动。**
第 2 步的 ECD 折叠已完成(未提交):20/20 个任务各 5 个 relaxed pdb + 5 个 scores json,无 INCOMPLETE,
产物在 `~/scratch/ppiscreen_01/fold_ecd/`;脚本随后停在 `features: command not found`(退出码 127)。
已提交的只有 `9811c14`(修订 02 + 第 1 步计时)。

## 1. `features()` 丢失(修订 02 的疏漏)

修订 02 重写 `run_ppiscreen.sh` 的头部时,把 `fold()` 拆成 `msa()` + `fold()`,但替换的那一段同时包含了
`features()`,该函数被一并删掉,于是第 2 步在调用它时报 `command not found`。这是打包方的错误,不是服务器问题。
现已补回,并一并修正两处设计缺陷(下面第 2、3 节)。

## 2. 只对 relaxed 模型提特征

**问题。** `get_features.py` 用 `Path(working_directory).glob('*.pdb')` 扫整个目录,
ColabFold 的输出里同时有 `*_relaxed_rank_*.pdb` 和 `*_unrelaxed_rank_*.pdb`,两者都会被提特征(10 行)。
PPIscreenML 是在 AMBER relaxed 模型上训练并发表的,它自带的测试数据文件名也都是 `_relaxed_`。
实测 unrelaxed 模型的分数明显偏低(0.27–0.62,relaxed 为 0.72–0.89),混入会污染"5 个模型取 max"。

此前 `score` 只保留 5 个 relaxed,靠的是 `File_name.str.split('_relaxed_')` 对 unrelaxed 文件名切不开、
得到的 `pair_id` 与 manifest 对不上而被左连接丢弃——结果正确但属于巧合,而且是静默的。两处都改成显式:

- **脚本层**:新增 `stage_relaxed()`,在每个任务目录下建 `relaxed/` 子目录,
  把 5 个 relaxed pdb 和 5 个 scores json 以符号链接放进去,`get_features.py` 只对该子目录运行。
  `relaxed/` 必须可写,因为 `rosetta_features` 会在工作目录下建 `temp/`。
  链接数不等于 5 即报 `stage_relaxed <目录>: relaxed=<n>, 期望 5` 并退出。
- **打分层**:`score` 在读入特征表后显式按文件名过滤
  (含 `_relaxed_` 且不含 `_unrelaxed_`),被排除的行数记入 `scores_report.json` 的
  `models_excluded_not_relaxed`;任一 pair 的 relaxed 模型超过 5 个即报错退出。

特征表的路径随之变为 `<fold 根目录>/<pair>/relaxed/<pair>_features.csv`,三个步骤的 `score --features`
通配符已同步更新。

**另一处改动:调 `get_features.py` 而不是 `get_classification.py`。** 后者会在同一个环境里加载 XGBoost 权重,
而权重只在 `ppiscreen` 环境(xgboost 3.0.5)里通过了 check-model 复现闸门。现在 pyRosetta 环境只负责提特征,
打分一律回 `ppiscreen` 环境做,两边不必都装 xgboost,也不会出现两套版本打出两种分数。
`get_features.py` 的四个参数与 `get_classification.py` 相同,输出同一张特征表。

新增 `ROSETTA_PY`(默认 `$HOME/.conda/envs/ppiscreen-rosetta/bin/python`),不可执行即停。

## 3. TIMER 自动探测

`/usr/bin/time -v` 在这台机器上不存在(该路径是 BSD time 或缺失)。改为:先试 `/usr/bin/time -v`,
再试 `gtime`,都没有就置空并打印一行告警,不再因为计时器缺失而中断正式运行。
手动指定仍然有效,例如 `TIMER="$HOME/.conda/envs/gnutime/bin/time -v"`。

## 4. JOBS=3 的实测吞吐(ECD,20 个任务)

| 量 | 值 |
|---|---|
| 显存峰值 | 12,302 MiB / 49,140 MiB(5 秒采样 566 次),GPU 平均利用率 69.5% |
| 单任务墙钟 | 最小 4.4、中位 7.1、最大 8.1、平均 6.7 分钟 |
| 吞吐 | 20 个任务 47 分钟 = **2.35 分钟/复合物** |
| 单模型预测 | 中位 45.2 秒(单跑时 18 秒,差额为并发争用) |
| 单模型 relax | 中位 21.5 秒,最大 44.5 秒(100 个模型) |
| ECD MSA | 20/20,每个约 7.5 分钟,总计约 1 小时 55 分(不占 GPU) |

单任务约 4.2 GB 的估计成立,3 并发峰值 12.3 GB,离 48 GB 还远。吞吐比串行快约 2 倍,
ECD 规模的 GPU 成本约 2.35 分钟/复合物,比修订 02 第 4 节按 4.7 分钟估的再低一半。
全长的单位成本仍待第 2 步实测。显存还有余量,但 `JOBS` 暂不上调:利用率已 69.5%,再加并发收益递减。

## 5. 不改的事

判定线 G1(≥ 8/10 且中位 abs(ΔS) ≥ 0.10,以 ECD 为准)、G2(hit@1 的 95% 区间下界 > 0.384)、P1–P6;
cost 形式、r₀、ε、ρ、β、S 下限 1e-3、5 个模型取 max、不做双向顺序平均——全部原样。
已完成的 20 个 ECD 折叠不重跑;`fold()` 见到 5 个 relaxed 即跳过。

测试增至 **21 个**(新增:unrelaxed 行被显式排除、单个 pair 超过 5 个 relaxed 模型即报错)。
`features()`、`stage_relaxed()` 已在本地用桩程序验证:relaxed 隔离(5 个链接、0 个 unrelaxed)、
特征表行数为 5、断点续跑跳过、relaxed 不足 5 个即退出、`ROSETTA_PY` 不可执行即退出。
