#!/usr/bin/env bash
set -euo pipefail

# Run FastQC (v0.11.9) on the four Flex pool FASTQ pairs.

#SBATCH --ntasks=10
#SBATCH --mem=256gb
#SBATCH --time=2-00:00:00
#SBATCH --job-name=fastqc

RAW_DATA_DIR="${RAW_DATA_DIR:-./data/raw_data}"
RR1316_DIR="${RR1316_DIR:-${RAW_DATA_DIR}/RR1316}"
OUT_DIR="${FASTQC_OUT_DIR:-./results/fastqc}"
mkdir -p "$OUT_DIR"

THREADS="${SLURM_NTASKS:-8}"
fastqc -t "$THREADS" --outdir "$OUT_DIR" \
  "${RR1316_DIR}/RR1316_S1_L001_R1_001.fastq.gz" \
  "${RR1316_DIR}/RR1316_S1_L001_R2_001.fastq.gz" \
  "${RAW_DATA_DIR}/RR0104_S1_L001_R1_001.fastq.gz" \
  "${RAW_DATA_DIR}/RR0104_S1_L001_R2_001.fastq.gz" \
  "${RAW_DATA_DIR}/RR0508_S4_L001_R1_001.fastq.gz" \
  "${RAW_DATA_DIR}/RR0508_S4_L001_R2_001.fastq.gz" \
  "${RAW_DATA_DIR}/RR0912_S2_L001_R1_001.fastq.gz" \
  "${RAW_DATA_DIR}/RR0912_S2_L001_R2_001.fastq.gz"
