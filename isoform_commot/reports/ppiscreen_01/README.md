# ppiscreen_01 运行说明

计划:`plan.md`(先提交,再跑)。脚本:`../../ppiscreen.py`、`../../test_ppiscreen.py`。

## 1. 环境

三个环境,互不干扰:

| 环境 | 用途 | 装什么 |
|---|---|---|
| `ppiscreen` | 打分、评测、出表 | `python=3.11 pandas numpy` + `pip install "xgboost<3.1" biopandas pytest` |
| `ppiscreen-rosetta` | 提特征(他们的 `get_classification.py`) | pyRosetta + `biopandas numpy pandas xgboost<3.1` |
| `colabfold` | 折叠 | localcolabfold |

**xgboost 必须 < 3.1。** 发表的权重是旧版二进制格式,3.1 以后直接拒绝加载,报
"The binary format has been deprecated in 1.6 and removed in 3.1"。本地用 2.1.4 验证通过。

**pyRosetta 需要学术许可**(免费,但要先注册拿账号):
https://els2.comotion.uw.edu/product/pyrosetta ,安装见 https://www.pyrosetta.org/downloads 。
这一步只在"提特征"时用到,打分和评测不需要它。

```bash
conda create -n ppiscreen python=3.11 pandas numpy -y
conda activate ppiscreen && pip install "xgboost<3.1" biopandas pytest

git clone https://github.com/victoria-mischley/PPIScreenML.git ~/tools/PPIScreenML
cd ~/tools/PPIScreenML && git rev-parse HEAD        # 记进 results.md
```

## 2. 冒烟

```bash
cd ~/Research/isoform_commot
conda activate ppiscreen
PPISCREENML_REPO=~/tools/PPIScreenML python -m pytest test_ppiscreen.py -q     # 19 个测试
```

其中两个测试需要 clone(`check-model` 的复现闸门与特征列顺序检查),没有 `PPISCREENML_REPO` 时自动跳过。

## 2b. GPU relax 的必备设置(修订 02)

服务器驱动是 CUDA 12.4,localcolabfold 里的 OpenMM 自带 nvrtc 12.9,直接用 `--use-gpu-relax` 会报
`CUDA_ERROR_UNSUPPORTED_PTX_VERSION`。唯一有效的办法是预加载 12.4 的 nvrtc(`LD_LIBRARY_PATH` 无效,
因为 `libOpenMMCUDA.so` 的 `DT_RPATH $ORIGIN/..` 先被搜到):

```bash
export NVRTC_PRELOAD=$HOME/tools/nvrtc-cu12-12.4/nvidia/cuda_nvrtc/lib/libnvrtc.so.12
```

`run_ppiscreen.sh` 的 `fold()` 会自动带上它。这个库装在两个环境之外,不改动任何环境;
不设该变量即恢复原状。详见 `amendment_02.md`。

并发:单任务显存峰值约 4.2 GB,48 GB 的卡可以 `JOBS=3 bash run_ppiscreen.sh 2`,默认 `JOBS=1`。

## 2c. pyRosetta 环境(修订 03)

特征提取必须在装了 pyRosetta 的环境里跑,打分回 `ppiscreen` 环境:

```bash
conda create -n ppiscreen-rosetta python=3.11 -y
conda activate ppiscreen-rosetta && pip install biopandas numpy pandas
# pyRosetta 见 https://www.pyrosetta.org/downloads(学术许可需先注册)
export ROSETTA_PY=$HOME/.conda/envs/ppiscreen-rosetta/bin/python
```

`features()` 调的是 `get_features.py` 而不是 `get_classification.py`,所以这个环境**不需要 xgboost**;
权重只在 `ppiscreen` 环境里验证过,打分一律在那里做。

计时器:`/usr/bin/time -v` 不存在时脚本会自动找 `gtime`,也可手动
`export TIMER="$HOME/.conda/envs/gnutime/bin/time -v"`。

## 3. 正式运行

`bash reports/ppiscreen_01/run_ppiscreen.sh <步号>`,一步一步来,每步跑完提交一次。
第 1 步(计时)跑完请把 `timing.json` 发我,预算确认后再跑第 2 步。

## 4. 三个外部步骤的接口

1. **折叠**:`ppiscreen.py make-fasta` 产出每个对一个 `.fasta`(两条链用 `:` 分隔)和 `manifest.csv`。
   ColabFold 的输出目录名必须等于 `pair_id`。
2. **提特征**:在 `ppiscreen-rosetta` 环境里,进到 `~/tools/PPIScreenML/PPIscreenML`,
   `python get_classification.py --working_directory <某个 pair 的 ColabFold 输出目录>
   --protein1_chains_input A --protein2_chains_input B --csv_name <pair_id>`。
   它会在该目录里写 `<pair_id>_features.csv`。我们只用这个特征表,它自己的 results csv 不用。
3. **打分**:`ppiscreen.py score --features <所有 *_features.csv> --repo <clone> --manifest <manifest.csv>
   --output scores.csv`。打分逻辑与他们发表的完全一致(第 0 步已核对到 1e-8),另外补上
   pair_id 对应、5 个模型取 max、缺模型记 0、以及权重 SHA256 与 xgboost 版本的记录。
