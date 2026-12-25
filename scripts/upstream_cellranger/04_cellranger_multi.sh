#!/usr/bin/env bash
set -euo pipefail

# Submit one Cell Ranger v8.0.1 multi job per 10x Flex pool.

CONFIG_DIR="${CONFIG_DIR:-./config/cellranger_multi}"
OUT_DIR="${CELLRANGER_OUT_DIR:-./results/cellranger_multi}"
CELLRANGER_BIN="${CELLRANGER_BIN:-cellranger}"
SLURM_PARTITION="${SLURM_PARTITION:-}"
mkdir -p "$OUT_DIR"

DEP_ARGS=()
if [[ -n "${FASTQC_JOBID:-}" ]]; then
  DEP_ARGS=(--dependency="afterok:${FASTQC_JOBID}")
fi

PART_ARGS=()
if [[ -n "$SLURM_PARTITION" ]]; then
  PART_ARGS=(-p "$SLURM_PARTITION")
fi

submit() {
  local job_name="$1" cpus="$2" mem="$3" localmem_gb="$4" time="$5"
  local run_id="$6" csv="$7"
  local wrap_cmd
  wrap_cmd=$(cat <<WRAP
set -euo pipefail
VER=\$('$CELLRANGER_BIN' --version 2>&1)
echo "cellranger --version: \$VER"
if [[ "\$VER" != *cellranger-8.0.1* ]]; then
  echo "FATAL: expected Cell Ranger v8.0.1, got: \$VER" >&2
  exit 1
fi
'$CELLRANGER_BIN' multi --id=$run_id --csv=$csv --localcores=\$SLURM_CPUS_PER_TASK --localmem=$localmem_gb
WRAP
)
  sbatch --job-name="$job_name" --ntasks=1 --cpus-per-task="$cpus" --mem="$mem" \
    --time="$time" "${PART_ARGS[@]}" --chdir="$OUT_DIR" "${DEP_ARGS[@]}" \
    --wrap="$wrap_cmd"
}

submit "RR1316" 16 512gb 480 4-00:00:00  RR1316 "${CONFIG_DIR}/RR1316_config.csv"
submit "RR0104" 16 512gb 480 4-00:00:00  RR0104 "${CONFIG_DIR}/RR0104_config.csv"
submit "RR0508" 10 256gb 230 4-00:00:00  RR0508 "${CONFIG_DIR}/RR0508_config.csv"
submit "RR0912" 16 256gb 230 10-00:00:00 RR0912 "${CONFIG_DIR}/RR0912_config.csv"

echo "Submitted 4 Cell Ranger multi jobs; output directory: ${OUT_DIR}"
