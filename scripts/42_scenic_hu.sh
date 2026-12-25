#!/bin/bash
#SBATCH --job-name=scenic_hu
#SBATCH --output=logs/scenic_hu_%a.out
#SBATCH --error=logs/scenic_hu_%a.err
#SBATCH --array=0-2
#SBATCH --time=08:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=8

set -euo pipefail
: "${SLURM_ARRAY_TASK_ID:?Submit as SLURM array (0-2: eWAT, scWAT, BAT)}"
if [[ ! "$SLURM_ARRAY_TASK_ID" =~ ^[0-2]$ ]]; then
    echo "Invalid depot array index; expected 0-2" >&2
    exit 1
fi

DEPOTS=(eWAT scWAT BAT)
DEPOT=${DEPOTS[$SLURM_ARRAY_TASK_ID]}

BASE="${EOS_ATLAS_BASE:-.}"
HU_RDS="${HU_EOS_RDS:-${BASE}/reference/hu_adipose_eos.rds}"
HU_BASE="${BASE}/scenic/hu_scenic"
DEPOT_DIR="${HU_BASE}/${DEPOT}"
mkdir -p "${DEPOT_DIR}"

PYTHON="${PYTHON:-python}"
RSCRIPT="${RSCRIPT:-Rscript}"
PYSCENIC="${PYSCENIC:-pyscenic}"

# SCENIC resources
SCENIC_DB_DIR="${SCENIC_DB_DIR:-./scenic_db}"
TF_LIST="${SCENIC_TF_LIST:-${SCENIC_DB_DIR}/allTFs_mm.txt}"
RANKING_DB="${SCENIC_RANKING_DB:-${SCENIC_DB_DIR}/mm10__refseq-r80__10kb_up_and_down_tss.mc9nr.genes_vs_motifs.rankings.feather}"
MOTIF_ANN="${SCENIC_MOTIF_ANN:-${SCENIC_DB_DIR}/motifs-v9-nr.mgi-m0.001-o0.0.tbl}"

INPUT_LOOM="${DEPOT_DIR}/input.loom"
ADJ_CSV="${DEPOT_DIR}/adj.csv"
REG_CSV="${DEPOT_DIR}/regulons.csv"
AUC_CSV="${DEPOT_DIR}/auc_matrix.csv"

echo "========================================"
echo "pySCENIC per-depot (Hu healthy adipose): ${DEPOT}"
echo "========================================"

export DEPOT="${DEPOT}"
export DEPOT_DIR="${DEPOT_DIR}"
export HU_RDS="${HU_RDS}"

# --- Step 0: Export depot-specific raw counts & valid Loom v3 -----------------
echo "Step 0: Creating loom for ${DEPOT} (raw counts, Loom v3 spec)..."
if [ ! -f "$INPUT_LOOM" ]; then
    $RSCRIPT - << 'REOF'
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})
depot <- Sys.getenv("DEPOT")
depot_dir <- Sys.getenv("DEPOT_DIR")
hu_rds <- Sys.getenv("HU_RDS")
if (!file.exists(hu_rds)) stop("Missing Hu reference RDS: ", hu_rds)

hu <- readRDS(hu_rds)
if (inherits(hu[["RNA"]], "Assay5")) hu[["RNA"]] <- JoinLayers(hu[["RNA"]])

depot_col <- NULL
for (col in colnames(hu@meta.data)) {
  vals <- as.character(unique(hu@meta.data[[col]]))
  if (any(c("BAT", "eWAT", "scWAT") %in% vals)) { depot_col <- col; break }
}
if (is.null(depot_col)) stop("Could not identify depot column (BAT/eWAT/scWAT) in Hu object")

cells_keep <- colnames(hu)[as.character(hu@meta.data[[depot_col]]) == depot]
if (length(cells_keep) == 0) stop("No cells found for depot: ", depot)
sub <- subset(hu, cells = cells_keep)
raw <- GetAssayData(sub, layer = "counts")

writeMM(raw, file.path(depot_dir, "matrix.mtx"))
writeLines(rownames(raw), file.path(depot_dir, "features.tsv"))
writeLines(colnames(raw), file.path(depot_dir, "barcodes.tsv"))
cat(sprintf("  Exported %s raw counts: %d genes x %d cells\n", depot, nrow(raw), ncol(raw)))
REOF

    $PYTHON << 'PYEOF'
import os
import numpy as np
import scipy.io
import h5py

depot_dir = os.environ["DEPOT_DIR"]
mat = scipy.io.mmread(os.path.join(depot_dir, "matrix.mtx")).tocsr().toarray().astype(np.float32)
with open(os.path.join(depot_dir, "features.tsv")) as f:
    genes = [line.strip() for line in f if line.strip()]
with open(os.path.join(depot_dir, "barcodes.tsv")) as f:
    barcodes = [line.strip() for line in f if line.strip()]

loom_path = os.path.join(depot_dir, "input.loom")
n_genes, n_cells = mat.shape
str_dt = h5py.string_dtype(encoding="utf-8")

with h5py.File(loom_path, "w") as f:
    f.create_dataset("matrix", data=mat,
                     chunks=(min(64, n_genes), min(64, n_cells)),
                     compression="gzip", compression_opts=2)
    ra = f.create_group("row_attrs")
    ra.create_dataset("Gene", data=genes, dtype=str_dt)
    ca = f.create_group("col_attrs")
    ca.create_dataset("CellID", data=barcodes, dtype=str_dt)
    f.create_group("layers")
    f.create_group("col_graphs")
    f.create_group("row_graphs")
    ag = f.create_group("attrs")
    ag.create_dataset("CreationDate", data="2026-01-01", dtype=str_dt)
    ag.create_dataset("LOOM_SPEC_VERSION", data="3.0.0", dtype=str_dt)

print(f"  Created Loom v3: {loom_path} ({n_genes} genes x {n_cells} cells)")
PYEOF
    echo "  Loom done: $INPUT_LOOM"
else
    echo "  Loom exists, skipping"
fi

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
    echo "  cisTarget done: $REG_CSV"
else
    echo "  cisTarget exists, skipping"
fi

# --- Step 3: AUCell ---
echo "Step 3: AUCell..."
if [ ! -f "$AUC_CSV" ]; then
    $PYTHON << 'PYEOF'
import os
import sys
import numpy as np
import pandas as pd
import h5py
from pyscenic.utils import load_motifs
from pyscenic.prune import df2regulons
from pyscenic.aucell import aucell

depot_dir = os.environ["DEPOT_DIR"]
reg_csv = os.path.join(depot_dir, "regulons.csv")
input_loom = os.path.join(depot_dir, "input.loom")
auc_csv = os.path.join(depot_dir, "auc_matrix.csv")

with h5py.File(input_loom, "r") as f:
    mat = f["matrix"][:]
    genes = [g.decode() if isinstance(g, bytes) else str(g) for g in f["row_attrs"]["Gene"][:]]
    barcodes = [b.decode() if isinstance(b, bytes) else str(b) for b in f["col_attrs"]["CellID"][:]]
ex_mtx = pd.DataFrame(mat.T.astype(np.float32), index=barcodes, columns=genes)
print(f"  Expression: {ex_mtx.shape}")

motifs = load_motifs(reg_csv)
regulons = df2regulons(motifs)
print(f"  Regulons: {len(regulons)}")
if not regulons:
    print("  ERROR: No regulons found", file=sys.stderr)
    sys.exit(1)

auc_mtx = aucell(ex_mtx, regulons, num_workers=8, seed=42)
auc_mtx.to_csv(auc_csv)
print(f"  Saved AUCell: {auc_csv} ({auc_mtx.shape[0]} cells x {auc_mtx.shape[1]} regulons)")
PYEOF
    echo "  AUCell done: $AUC_CSV"
else
    echo "  AUCell exists, skipping"
fi

echo ""
echo "Done: ${DEPOT}"
