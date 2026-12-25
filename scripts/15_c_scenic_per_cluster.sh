#!/bin/bash
#SBATCH --job-name=scenic_per_cluster
#SBATCH --output=logs/scenic_per_cluster_%a.out
#SBATCH --error=logs/scenic_per_cluster_%a.err
#SBATCH --array=0-5
#SBATCH --time=08:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=8

set -euo pipefail
: "${SLURM_ARRAY_TASK_ID:?Submit as the documented SLURM array (0-5)}"
if [[ ! "$SLURM_ARRAY_TASK_ID" =~ ^[0-5]$ ]]; then
    echo "Invalid cluster array index; expected 0-5" >&2
    exit 1
fi

CLUSTERS=(C0 C1 C2 C3 C4 C5)
CLUSTER=${CLUSTERS[$SLURM_ARRAY_TASK_ID]}

EOS_BASE="${EOS_ATLAS_BASE:-.}"
BASE="${EOS_BASE}/scenic_per_cluster"
CLUSTER_DIR="${BASE}/${CLUSTER}"
PYTHON="${PYTHON:-python}"
PYSCENIC="${PYSCENIC:-pyscenic}"

# SCENIC resources
SCENIC_DB_DIR="${SCENIC_DB_DIR:-./scenic_db}"
TF_LIST="${SCENIC_TF_LIST:-${SCENIC_DB_DIR}/allTFs_mm.txt}"
RANKING_DB="${SCENIC_RANKING_DB:-${SCENIC_DB_DIR}/mm10__refseq-r80__10kb_up_and_down_tss.mc9nr.genes_vs_motifs.rankings.feather}"
MOTIF_ANN="${SCENIC_MOTIF_ANN:-${SCENIC_DB_DIR}/motifs-v9-nr.mgi-m0.001-o0.0.tbl}"

INPUT_LOOM="${CLUSTER_DIR}/input.loom"
ADJ_CSV="${CLUSTER_DIR}/adj.csv"
REG_CSV="${CLUSTER_DIR}/regulons.csv"
AUC_CSV="${CLUSTER_DIR}/auc_matrix.csv"

echo "========================================"
echo "pySCENIC per-cluster: ${CLUSTER}"
echo "========================================"
echo "Input: ${INPUT_LOOM}"

# --- Step 1: GRN (GRNBoost2) ---
echo "Step 1: GRN..."
if [ ! -f "$ADJ_CSV" ]; then
    $PYSCENIC grn \
        --seed 42 \
        --num_workers 8 \
        --output "$ADJ_CSV" \
        --method grnboost2 \
        "$INPUT_LOOM" "$TF_LIST"
    echo "  GRN done: $ADJ_CSV"
else
    echo "  GRN exists, skipping"
fi

# --- Step 2: cisTarget ---
echo "Step 2: cisTarget..."
if [ ! -f "$REG_CSV" ]; then
    $PYSCENIC ctx \
        "$ADJ_CSV" "$RANKING_DB" \
        --annotations_fname "$MOTIF_ANN" \
        --expression_mtx_fname "$INPUT_LOOM" \
        --output "$REG_CSV" \
        --num_workers 8 \
        --mode "dask_multiprocessing"
    echo "  ctx done: $REG_CSV"
else
    echo "  ctx exists, skipping"
fi

# --- Step 3: AUCell ---
echo "Step 3: AUCell..."
export CLUSTER="${CLUSTER}"
export CLUSTER_DIR="${CLUSTER_DIR}"
if [ ! -f "$AUC_CSV" ]; then
    $PYTHON << 'PYEOF'
import os, sys
import pandas as pd
from pyscenic.aucell import aucell
from pyscenic.utils import load_motifs
from pyscenic.prune import df2regulons

base = os.environ["CLUSTER_DIR"]
reg_csv = f"{base}/regulons.csv"
input_loom = f"{base}/input.loom"
auc_csv = f"{base}/auc_matrix.csv"

import numpy as np
import h5py

# Load expression matrix directly via h5py (bypasses loompy numpy2.0 np.string_ bug)
with h5py.File(input_loom, "r") as f:
    mat      = f["matrix"][:]                          # genes x cells
    genes    = [g.decode() if isinstance(g, bytes) else str(g) for g in f["row_attrs"]["Gene"][:]]
    barcodes = [b.decode() if isinstance(b, bytes) else str(b) for b in f["col_attrs"]["CellID"][:]]
ex_mtx = pd.DataFrame(mat.T.astype(np.float32), index=barcodes, columns=genes)

print(f"  Expression: {ex_mtx.shape}")

try:
    motifs = load_motifs(reg_csv)
    regulons = df2regulons(motifs)
    print(f"  Regulons: {len(regulons)}")
except Exception as e:
    print(f"  Failed to load regulons: {e}")
    sys.exit(1)

if not regulons:
    print("  ERROR: No regulons found in regulons.csv")
    sys.exit(1)

# AUCell (deterministic seed)
auc_mtx = aucell(ex_mtx, regulons, num_workers=8, seed=42)
auc_mtx.to_csv(auc_csv)
print(f"  Saved AUCell: {auc_csv}")
PYEOF
    echo "  AUCell done: $AUC_CSV"
else
    echo "  AUCell exists, skipping"
fi

echo ""
echo "Done: ${CLUSTER}"
