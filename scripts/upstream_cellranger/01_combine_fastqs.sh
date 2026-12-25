#!/usr/bin/env bash
set -euo pipefail

# Verify pool FASTQ pairs and create the RR1316 symlink expected by Cell Ranger multi.
RAW_DATA_DIR="${RAW_DATA_DIR:-./data/raw_data}"
RR1316_DIR="${RR1316_DIR:-${RAW_DATA_DIR}/RR1316}"

check_exists() {
  local f="$1"
  if [ ! -s "$f" ]; then
    echo "ERROR: missing or empty FASTQ: $f" >&2
    exit 1
  fi
  echo "Found: $f"
}

# Pools RR0104, RR0508, RR0912
check_exists "${RAW_DATA_DIR}/RR0104_S1_L001_R1_001.fastq.gz"
check_exists "${RAW_DATA_DIR}/RR0104_S1_L001_R2_001.fastq.gz"
check_exists "${RAW_DATA_DIR}/RR0508_S4_L001_R1_001.fastq.gz"
check_exists "${RAW_DATA_DIR}/RR0508_S4_L001_R2_001.fastq.gz"
check_exists "${RAW_DATA_DIR}/RR0912_S2_L001_R1_001.fastq.gz"
check_exists "${RAW_DATA_DIR}/RR0912_S2_L001_R2_001.fastq.gz"

# Pool RR1316 (delivered as RR001; symlinked under RR1316 for Cell Ranger fastq_id discovery)
mkdir -p "$RR1316_DIR"
for suffix in R1 R2; do
  src="${RAW_DATA_DIR}/RR001_S1_L001_${suffix}_001.fastq.gz"
  dst="${RR1316_DIR}/RR1316_S1_L001_${suffix}_001.fastq.gz"
  if [ ! -e "$dst" ]; then
    check_exists "$src"
    ln -s "$src" "$dst"
    echo "Linked $dst -> $src"
  fi
  check_exists "$dst"
done

echo "Done."
