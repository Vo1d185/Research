# ppiscreen_01 修订 02:GPU relax 的 nvrtc 版本冲突、MSA 复用、预算修正

写于 2026-11-29,在第 2 步正式运行之前。**plan.md 的判定线、数据、参数、闸门一律不动。**
本修订只改执行方式(`run_ppiscreen.sh`),以及记录运行环境里必须固定下来的一条 `LD_PRELOAD`。

第 1 步的计时已完成(未提交):驱动 NVIDIA-SMI 550.135 / CUDA 12.4,ColabFold 1.6.3(eb061aa),
localcolabfold commit 3431d3c,jax 0.10.1,openmm 8.3.1.dev-6e13f13;`ppiscreen` 环境 pandas 3.1.0、numpy 2.4.6。

## 1. GPU relax 的 nvrtc 版本冲突

**现象。** `--use-gpu-relax` 时 OpenMM 报 `CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)`,
随后 `ValueError: Minimization failed after 100 attempts`,产出 0 个 relaxed 模型。
环境里的 libnvrtc 是 12.9.86(三处:`lib/`、`targets/x86_64-linux/lib/`、
`site-packages/nvidia/cuda_nvrtc/lib/`,最后一处由 `jax[cuda12]` 带入),驱动只到 12.4。

**试过且无效的三条。**

| 路径 | 结果 | 原因 |
|---|---|---|
| OpenMM 走 OpenCL(`OPENMM_DEFAULT_PLATFORM=OpenCL`) | 不可用 | 该 build 只注册了 Reference / CPU / CUDA,没有 OpenCL |
| `LD_LIBRARY_PATH` 指向 12.4 的 nvrtc | 失败,0 个 relaxed | `libOpenMMCUDA.so` 经 `DT_RPATH $ORIGIN/..` 找 nvrtc,该路径先于 `LD_LIBRARY_PATH` |
| `OPENMM_CUDA_COMPILER=/usr/local/cuda-12.1/bin/nvcc` | 失败,0 个 relaxed | OpenMM 8.3 忽略该变量,始终用自带 nvrtc |

**采用的办法:`LD_PRELOAD`。** 只有它能抢在 `DT_RPATH` 之前。

    LD_PRELOAD=/home/liu/tools/nvrtc-cu12-12.4/nvidia/cuda_nvrtc/lib/libnvrtc.so.12

- 库为 `nvidia-cuda-nvrtc-cu12` 12.4.127,
  sha256 `466d6f14d6cfde99838a132cfa7a23f90ba08acfadaa4d9e4c9defe1277f7bf1`,
  用 `pip install --no-deps --target ~/tools/nvrtc-cu12-12.4` 装在**两个环境之外**;
  pixi 环境和 `ppiscreen` 环境都未改动,`pyproject.toml` 未触碰,jax 仍用它自己的 12.9。
- 只在 relax 那一步的进程里生效,不设即恢复原状。
- `LD_LIBRARY_PATH=<env>/lib` 保持原样(系统 libstdc++ 的既有问题)。
- **结果不受影响**:同一任务、同一种子、同一 MSA 下,逐模型 pLDDT 与未预加载时相差 ≤ 0.2、ipTM ≤ 0.001,
  属 GPU 浮点噪声;relaxed 模型 5 个、scores json 5 个,退出码 0。

`run_ppiscreen.sh` 新增变量 `NVRTC_PRELOAD`(默认即上述路径),`CF_FLAGS` 保持
`--amber --use-gpu-relax --num-models 5 --num-recycle 3 --model-type alphafold2_multimer_v3` 不变。
换机器复现时必须同时记录驱动 CUDA 版本、环境内 libnvrtc 版本和这条 `LD_PRELOAD`,否则复现不出来。

## 2. MSA 与预测拆成两阶段

第 1 步测得单个 590 残基复合物约 12 分钟,其中 **MSA 7.0–7.4 分钟跑在远端 MMseqs2 服务器上,不占我们的 GPU**;
预测 5 个模型 2.7–2.9 分钟(单模型约 18 秒,首个含约 65 秒编译),GPU relax 1.85 分钟(每模型 9.7–33.5 秒)。

因此 `fold()` 拆成两个函数:

- `msa <fasta 目录> <MSA 根目录>`:`colabfold_batch --msa-only`,不占 GPU,可与别的事并行;
- `fold <MSA 根目录> <输出根目录>`:从 `.a3m` 预测并 relax,带 `LD_PRELOAD`,逐任务写 `run.log` 与 `time.txt`。

`fold` 跑完逐任务检查 relaxed pdb 与 scores json 是否都是 5 个,不足即停并打印 `INCOMPLETE <pair>`。
已完成的任务(已有 5 个 relaxed)自动跳过,可断点续跑。两个函数已在本地用桩程序验证:
MSA 产出、`LD_PRELOAD` 透传、断点续跑、以及"不足 5 个即退出 1"四项均符合预期。

## 3. 并发

实测单任务显存峰值 **4,245 MiB**(48 GB 卡)。先前 47 GB 的读数是失败 relax 的假象:
100 次失败的 OpenMM 尝试每次泄漏约 600 MB。预测阶段稳定在约 3.8 GB。
`run_ppiscreen.sh` 增加 `JOBS`(默认 1,逐个跑)。要并发时用 `JOBS=3 bash run_ppiscreen.sh 2`。
并发只影响吞吐,不影响任何结果。

## 4. 预算修正(plan.md 第 4 节的估计作废,判定线不变)

计划里按"每个复合物 20–40 分钟"估的 150–300 GPU 小时**偏高**,因为把 MSA 算进了 GPU 时间。
按实测,GPU 成本 = 预测 + relax ≈ 4.7 分钟(590 残基):

| 步 | 复合物数 | 规模 | GPU 估计 |
|---|---|---|---|
| 2 G1 ECD | 20 | ~585 残基 | 约 1.6 小时 |
| 2 G1 全长 | 20 | ~1,029 残基 | 待测,按平方级放大约 5 小时 |
| 3 G2 | ≤ 160 | ECD 为主 | 约 13 小时 |
| 5 OT(post) | ≤ 250 | 全长,含复合物 | 约 60 小时 |
| 合计 | ≤ 450 | | **约 80 GPU 小时**(单卡连续 3–4 天;`JOBS=3` 更短) |

MSA 另计约 54 小时墙钟(不占 GPU,可并发)。G2 与 OT 的规模**不缩减**。
全长的单位成本在第 2 步会实测到,届时若 OT 的估计超过 120 GPU 小时再回来讨论。

## 5. 不改的事

- 判定线 G1(≥ 8/10 且中位 abs(ΔS) ≥ 0.10)、G2(hit@1 的 95% 区间下界 > 0.384)、P1–P6 原样。
- cost 形式、r₀、ε、ρ、β、S 下限 1e-3、5 个模型取 max、不做双向顺序平均,全部原样。
- 仍然 **5 个模型全部 relax 并打分**。若全长的 relax 成本高到不可接受,改为只 relax 排名第一的模型
  属于方法变更,必须另出修订并写进 results.md,不得默默改。

## 6. 待办

`isoform_lr_bench_01` 的冻结基准在历史里(commit `e59befe`,无删除提交),但不在当前工作区。
第 3 步开始前需从该提交恢复 `isoform_commot/reports/isoform_lr_bench_01/` 与 `isoform_lr_bench.py`,
并核对 `dataset/benchmark.csv.gz` 的 sha256 为
`d3738f564f48fa5792e7e0ee0d2e7f2e5246407a83e754a975cdca3f84bedb3b`。
