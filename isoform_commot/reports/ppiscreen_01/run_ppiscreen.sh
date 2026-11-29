#!/usr/bin/env bash
# ppiscreen_01:按 reports/ppiscreen_01/plan.md 执行。用法:bash run_ppiscreen.sh <步号>
# 步号:0 复现闸门 | 1 计时 | 2 G1(FGFR) | 3 G2(Tier-H) | 5 OT(post) | 6 汇总
set -euo pipefail

ROOT="${ROOT:-$HOME/Research/isoform_commot}"
REPO="${PPISCREENML_REPO:-$HOME/tools/PPIScreenML}"
OUT="$ROOT/reports/ppiscreen_01"
WORK="${WORK:-$HOME/scratch/ppiscreen_01}"          # 折叠输出,体积大,不进仓库
ZENODO_ZIP="${ZENODO_ZIP:-}"                        # only step 5 needs it; checked there
INPUT_POST="${INPUT_POST:-$HOME/Research/work/stage2_input_xb_post}"
SPRIME_RUNS="${SPRIME_RUNS:-$HOME/Research/work/sprime_paper_01/runs}"   # 已提交的 post 结果
CF_FLAGS=(--amber --use-gpu-relax --num-models 5 --num-recycle 3 --model-type alphafold2_multimer_v3)
# amendment_02: OpenMM 8.3 自带 nvrtc 12.9,驱动是 CUDA 12.4,GPU relax 报
# CUDA_ERROR_UNSUPPORTED_PTX_VERSION。libOpenMMCUDA.so 经 DT_RPATH $ORIGIN/.. 找 nvrtc,
# 该路径先于 LD_LIBRARY_PATH,所以只有 LD_PRELOAD 能换掉它。库装在环境之外,两个环境都未改动。
NVRTC_PRELOAD="${NVRTC_PRELOAD:-$HOME/tools/nvrtc-cu12-12.4/nvidia/cuda_nvrtc/lib/libnvrtc.so.12}"
JOBS="${JOBS:-1}"                                   # 预测阶段的并发数;峰值约 4.2 GB/任务
TIMER="${TIMER:-/usr/bin/time -v}"                  # GNU time;留空即不计时
mkdir -p "$OUT" "$WORK"
cd "$ROOT"

a3m_of () { ls "$1"/*.a3m 2>/dev/null | head -1; }

msa () {                        # msa <fasta 目录> <MSA 根目录>:只取 MSA,不占 GPU
  mkdir -p "$2"
  for f in "$1"/*.fasta; do
    p=$(basename "$f" .fasta)
    [ -n "$(a3m_of "$2/$p")" ] && continue
    mkdir -p "$2/$p"
    colabfold_batch --msa-only "$f" "$2/$p"
  done
}

fold () {                       # fold <MSA 根目录> <输出根目录>:从 a3m 预测 + GPU relax
  mkdir -p "$2"
  local cmds="$2/.cmds"; : > "$cmds"
  for d in "$1"/*/; do
    p=$(basename "$d")
    a3m=$(a3m_of "$d") || true
    [ -z "${a3m:-}" ] && { echo "no a3m for $p" >&2; exit 1; }
    [ "$(ls "$2/$p"/*_relaxed_rank_*.pdb 2>/dev/null | wc -l)" -eq 5 ] && continue
    mkdir -p "$2/$p"
    printf 'LD_PRELOAD=%q %s colabfold_batch %s %q %q > %q 2> %q\0' \
      "$NVRTC_PRELOAD" "$TIMER" "${CF_FLAGS[*]}" "$a3m" "$2/$p" "$2/$p/run.log" "$2/$p/time.txt" >> "$cmds"
  done
  if [ -s "$cmds" ]; then xargs -0 -P "$JOBS" -n 1 bash -c < "$cmds"; fi
  local bad=0
  for d in "$1"/*/; do
    p=$(basename "$d")
    n=$(ls "$2/$p"/*_relaxed_rank_*.pdb 2>/dev/null | wc -l)
    j=$(ls "$2/$p"/*_scores_rank_*.json 2>/dev/null | wc -l)
    [ "$n" -eq 5 ] && [ "$j" -eq 5 ] || { echo "INCOMPLETE $p relaxed=$n json=$j" >&2; bad=1; }
  done
  [ "$bad" -eq 0 ] || { echo "停下报告:有任务不足 5 个 relaxed 模型" >&2; exit 1; }
}

case "${1:?step}" in
0)  python ppiscreen.py check-model --repo "$REPO" --output "$OUT/check_model.json"
    PPISCREENML_REPO="$REPO" python -m pytest test_ppiscreen.py -q
    ;;
1)  python ppiscreen.py make-fasta --pairs "$OUT/fgfr_pairs.csv" --output "$WORK/fasta_timing" --ecd
    msa  "$WORK/fasta_timing" "$WORK/msa_timing"
    fold "$WORK/msa_timing"   "$WORK/timing"
    grep -H -E "Elapsed|Maximum resident|Exit status" "$WORK"/timing/*/time.txt | tee "$OUT/timing.txt"
    echo "报告 timing.txt 后再跑第 2 步"
    ;;
2)  python ppiscreen.py make-fasta --pairs "$OUT/fgfr_pairs.csv" --output "$WORK/fasta_ecd"  --ecd
    python ppiscreen.py make-fasta --pairs "$OUT/fgfr_pairs.csv" --output "$WORK/fasta_full"
    for v in ecd full; do
      msa  "$WORK/fasta_$v" "$WORK/msa_$v"
      fold "$WORK/msa_$v"   "$WORK/fold_$v"
      features "$WORK/fold_$v"
      python ppiscreen.py score --repo "$REPO" --features "$WORK/fold_$v"/*/*_features.csv \
        --manifest "$WORK/fasta_$v/manifest.csv" --output "$OUT/scores/fgfr_$v.csv"
      python ppiscreen.py eval-fgfr --scores "$OUT/scores/fgfr_$v.csv" \
        --contrasts "$OUT/fgfr_contrasts.csv" --output "$OUT/fgfr_$v.json"
    done
    ;;
3)  python ppiscreen.py make-fasta --pairs "$OUT/tierh_pairs.csv" --output "$WORK/fasta_tierh" --ecd
    msa  "$WORK/fasta_tierh" "$WORK/msa_tierh"
    fold "$WORK/msa_tierh"   "$WORK/fold_tierh"
    features "$WORK/fold_tierh"
    python ppiscreen.py score --repo "$REPO" --features "$WORK/fold_tierh"/*/*_features.csv \
      --manifest "$WORK/fasta_tierh/manifest.csv" --output "$OUT/scores/tierh.csv"
    python ppiscreen.py eval-rank --scores "$OUT/scores/tierh.csv" \
      --contrasts "$OUT/tierh_subset.csv" --output "$OUT/tierh.json"
    ;;
5)  : "${ZENODO_ZIP:?step 5 needs ZENODO_ZIP (the COMMOT archive zip)}"
    python ppiscreen.py make-fasta --pairs "$OUT/post_pairs.csv" --output "$WORK/fasta_post"
    msa  "$WORK/fasta_post" "$WORK/msa_post"
    fold "$WORK/msa_post"   "$WORK/fold_post"
    features "$WORK/fold_post"
    python ppiscreen.py score --repo "$REPO" --features "$WORK/fold_post"/*/*_features.csv \
      --manifest "$WORK/fasta_post/manifest.csv" --output "$OUT/scores/post.csv"
    python ppiscreen.py to-s --scores "$OUT/scores/post.csv" --pairs "$OUT/post_pairs.csv" \
      --reference "$OUT/S_post_v12.csv" --output "$OUT/S_post.csv"
    python ppiscreen.py run-gene --input "$INPUT_POST" --scores "$OUT/S_post.csv" \
      --zenodo-zip "$ZENODO_ZIP" --output "$WORK/runs/post/ours" --device cuda --nitermax 200
    rm -rf "$WORK/runs/post/ours/ours_ppiscreen"
    python ppiscreen.py run-gene --input "$INPUT_POST" --scores "$OUT/S_post.csv" \
      --zenodo-zip "$ZENODO_ZIP" --output "$WORK/runs/post/ours" --device cuda
    python sprime_paper.py eval-c --input "$INPUT_POST" --cluster-eval "$WORK/cluster_eval_post.npz" \
      --zenodo-zip "$ZENODO_ZIP" --source "$WORK/runs/post/ours/ours_ppiscreen/signal.npz" \
      --output "$WORK/runs/post/cluster/ours_ppiscreen.csv"
    ;;
6)  for c in ours_raw ours_no_ppi; do
      mkdir -p "$WORK/runs/post/ours/$c" "$WORK/runs/post/cluster"
      cp "$SPRIME_RUNS/post/ours/$c/per_lr.csv" "$WORK/runs/post/ours/$c/per_lr.csv"
      cp "$SPRIME_RUNS/post/cluster/$c.csv"     "$WORK/runs/post/cluster/$c.csv"
    done
    mkdir -p "$WORK/runs/post/commot_eval"
    cp "$SPRIME_RUNS/post/commot_eval/commot_rerun_per_lr.csv" "$WORK/runs/post/commot_eval/"
    cp "$SPRIME_RUNS/post/cluster/commot_rerun.csv"            "$WORK/runs/post/cluster/"
    python ppiscreen.py summarise --runs "$WORK/runs" --dataset post --output "$OUT/summary"
    ;;
*)  echo "unknown step $1"; exit 1 ;;
esac
