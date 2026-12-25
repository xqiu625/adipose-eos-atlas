#!/usr/bin/env python3
"""
16_b_scenic_eos_mac_heatmap.py
Combined Eosinophil + Macrophage regulon heatmap (Fig. 5A).

Reads per-cluster pySCENIC outputs (scenic_per_cluster/C0..C5/auc_matrix.csv
and pruned cisTarget regulons.csv), selects top cluster-specific regulons,
scores macrophages on the exact same pruned regulon objects using pySCENIC
AUCell (matching metric & gene sets), and plots row-wise Z-scored AUCell means.

"""

import os
import warnings
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from pyscenic.utils import load_motifs
from pyscenic.prune import df2regulons
from pyscenic.aucell import aucell

warnings.filterwarnings("ignore")

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.dpi": 300,
})

ZSCORE_CMAP = LinearSegmentedColormap.from_list(
    "blue_white_red", ["#2166ac", "#f7f7f7", "#b2182b"]
)

BASE       = os.environ.get("EOS_ATLAS_BASE", ".")
SCENIC     = os.path.join(BASE, "scenic")
SCENIC_PC  = os.path.join(BASE, "scenic_per_cluster")
FIG_DIR    = os.path.join(SCENIC, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

EOS_CLUSTERS = ["C0", "C1", "C2", "C3", "C4", "C5"]
MAC_SUBTYPES = ["M1", "M2_Functional", "M2_Surface"]
MAC_RENAME   = {"Mac_M1": "M1", "Mac_M2_Func": "M2_Functional", "Mac_M2_Surf": "M2_Surface"}
MAC_DISPLAY  = {"M1": "M1", "M2_Functional": "M2\nFunct.", "M2_Surface": "M2\nSurf."}

RANDOM_SEED      = 42
ZSCORE_CAP       = 2.5
MIN_EOS_AUC      = 0.05
MIN_REGULON_SIZE = 10
TOP_PER_CLUSTER  = 5
NUM_WORKERS      = int(os.environ.get("SLURM_CPUS_PER_TASK", "8"))


def extract_tf(col_name: str) -> str:
    return col_name.split("(")[0].strip()


print("=" * 60)
print("16_b_scenic_eos_mac_heatmap.py (per-cluster AUCell)")
print("=" * 60)

# =============================================================================
# Step 1: Load per-cluster Eos AUCell matrices and pruned cisTarget regulons
# =============================================================================
print("\nStep 1: Loading per-cluster Eos AUCell matrices & pruned regulons...")
eos_auc_by_cl = {}
pruned_regulons = {}   # (cl, tf) -> pySCENIC Regulon object

for cl in EOS_CLUSTERS:
    auc_path = os.path.join(SCENIC_PC, cl, "auc_matrix.csv")
    reg_path = os.path.join(SCENIC_PC, cl, "regulons.csv")
    if not os.path.exists(auc_path):
        raise FileNotFoundError(
            f"Missing per-cluster AUCell matrix: {auc_path} (run 15_c_scenic_per_cluster.sh first)"
        )
    df = pd.read_csv(auc_path, index_col=0)
    df.columns = [extract_tf(c) for c in df.columns]
    df = df.T.groupby(level=0).max().T
    eos_auc_by_cl[cl] = df
    print(f"  {cl}: {df.shape[0]} cells x {df.shape[1]} TFs")

    if not os.path.exists(reg_path):
        raise FileNotFoundError(f"Missing pruned cisTarget regulons: {reg_path}")
    motifs = load_motifs(reg_path)
    for reg in df2regulons(motifs):
        tf = extract_tf(reg.name)
        key = (cl, tf)
        if key not in pruned_regulons or len(reg.genes) > len(pruned_regulons[key].genes):
            pruned_regulons[key] = reg

# Compute per-cluster mean AUCell on TFs scored across all 6 clusters
# (unscored cluster-TF combinations are not fabricated as zero)
shared_eos_tfs = sorted(set.intersection(*(set(df.columns) for df in eos_auc_by_cl.values())))
print(f"  TFs scored in all {len(EOS_CLUSTERS)} clusters: {len(shared_eos_tfs)}")

eos_mean_df = pd.DataFrame({
    cl: eos_auc_by_cl[cl][shared_eos_tfs].mean()
    for cl in EOS_CLUSTERS
})

# =============================================================================
# Step 2: Select top cluster-specific regulons (>= MIN_REGULON_SIZE pruned targets)
# =============================================================================
print("\nStep 2: Selecting top cluster-specific regulons...")
selected_rows = []
for cl in EOS_CLUSTERS:
    candidates = []
    for tf in shared_eos_tfs:
        reg = pruned_regulons.get((cl, tf))
        if reg is None or len(reg.genes) < MIN_REGULON_SIZE:
            continue
        vals = eos_mean_df.loc[tf, EOS_CLUSTERS]
        if vals.idxmax() != cl or vals[cl] < MIN_EOS_AUC:
            continue
        sorted_vals = sorted(vals.values, reverse=True)
        uniqueness = sorted_vals[0] - sorted_vals[1]
        candidates.append((tf, float(vals[cl]), float(uniqueness), len(reg.genes)))
    candidates.sort(key=lambda x: x[2], reverse=True)
    for tf, max_auc, uniq, n_genes in candidates[:TOP_PER_CLUSTER]:
        selected_rows.append({
            "tf": tf,
            "max_cluster": cl,
            "max_auc": max_auc,
            "uniqueness": uniq,
            "n_targets": n_genes,
        })

if not selected_rows:
    raise RuntimeError("No cluster-specific regulons passed selection thresholds.")

top_df = pd.DataFrame(selected_rows).drop_duplicates("tf")
selected_tfs = top_df["tf"].tolist()
selected_reg_objs = [
    pruned_regulons[(row["max_cluster"], row["tf"])].rename(row["tf"])
    for _, row in top_df.iterrows()
]

print(f"  Selected {len(top_df)} regulons:")
for cl in EOS_CLUSTERS:
    sub = top_df[top_df["max_cluster"] == cl]
    if len(sub):
        print(f"    {cl}: {', '.join(f'{r.tf}({r.n_targets})' for r in sub.itertuples())}")

# =============================================================================
# Step 3: Score macrophages with pySCENIC AUCell on the exact same pruned regulons
# =============================================================================
print("\nStep 3: Scoring macrophages with pySCENIC AUCell...")
mac_h5ad_path = os.path.join(SCENIC, "mac_for_scenic_scoring.h5ad")
mac_meta_path = os.path.join(BASE, "mac_subtyped_metadata.csv")
if not os.path.exists(mac_h5ad_path):
    raise FileNotFoundError(
        f"Missing macrophage counts h5ad: {mac_h5ad_path} (run 14_scenic_export.R first)"
    )

mac_adata = sc.read_h5ad(mac_h5ad_path)
X_mac = mac_adata.X.toarray() if sp.issparse(mac_adata.X) else np.asarray(mac_adata.X)
mac_ex_mtx = pd.DataFrame(
    X_mac.astype(np.float32),
    index=mac_adata.obs_names.astype(str),
    columns=mac_adata.var_names.astype(str),
)
print(f"  Mac expression: {mac_ex_mtx.shape[0]} cells x {mac_ex_mtx.shape[1]} genes")

mac_auc_df = aucell(mac_ex_mtx, selected_reg_objs, num_workers=NUM_WORKERS, seed=RANDOM_SEED)
mac_scored_csv = os.path.join(SCENIC, "mac_aucell_scored.csv")
mac_auc_df.to_csv(mac_scored_csv)
print(f"  Saved macrophage AUCell scores: {mac_scored_csv}")

if os.path.exists(mac_meta_path):
    mac_meta = pd.read_csv(mac_meta_path, index_col=0)
    subtype_col = "mac_subtype" if "mac_subtype" in mac_meta.columns else mac_meta.columns[0]
    common_mac = mac_meta.index.intersection(mac_auc_df.index)
    mac_auc_df = mac_auc_df.loc[common_mac]
    mac_auc_df["subtype"] = mac_meta.loc[common_mac, subtype_col].map(
        lambda x: MAC_RENAME.get(x, x)
    ).values
elif "mac_subtype" in mac_adata.obs.columns:
    mac_auc_df["subtype"] = mac_adata.obs.loc[mac_auc_df.index, "mac_subtype"].map(
        lambda x: MAC_RENAME.get(x, x)
    ).values
else:
    raise ValueError("Macrophage subtype annotations not found in metadata CSV or h5ad.")

mac_mean_df = mac_auc_df.groupby("subtype")[selected_tfs].mean()
present_mac = [s for s in MAC_SUBTYPES if s in mac_mean_df.index]
mac_mean_df = mac_mean_df.loc[present_mac]
mac_mean_df.index = [MAC_DISPLAY.get(s, s) for s in mac_mean_df.index]

# =============================================================================
# Step 4: Row-wise Z-score across Eos + Mac (same AUCell metric) and plot
# =============================================================================
print("\nStep 4: Plotting combined heatmap (Fig. 5A)...")
eos_heat = eos_mean_df.loc[selected_tfs, EOS_CLUSTERS].T
combined_raw = pd.concat([eos_heat, mac_mean_df])   # groups x TFs

mat = combined_raw.T                                # TFs x groups
row_mean = mat.mean(axis=1)
row_std  = mat.std(axis=1).replace(0, 1)
plot_data = ((mat.T - row_mean) / row_std).T.clip(-ZSCORE_CAP, ZSCORE_CAP)

target_counts = dict(zip(top_df["tf"], top_df["n_targets"]))
row_labels = [f"{tf}({target_counts[tf]})" for tf in selected_tfs]
plot_data.index = row_labels

n_rows = len(row_labels)
n_cols = plot_data.shape[1]
n_eos  = len(EOS_CLUSTERS)

cell_h, cell_w = 0.38, 0.55
left_pad, right_pad, top_pad, bot_pad = 1.8, 1.2, 0.7, 1.0
fig_h = n_rows * cell_h + top_pad + bot_pad
fig_w = n_cols * cell_w + left_pad + right_pad

fig, ax = plt.subplots(figsize=(fig_w, fig_h))
ax_left   = left_pad / fig_w
ax_bottom = bot_pad  / fig_h
ax_width  = (n_cols * cell_w) / fig_w
ax_height = (n_rows * cell_h) / fig_h
ax.set_position([ax_left, ax_bottom, ax_width, ax_height])

im = ax.imshow(plot_data.values, cmap=ZSCORE_CMAP, aspect="auto",
               vmin=-ZSCORE_CAP, vmax=ZSCORE_CAP)

x_tick_labels = []
for lbl in plot_data.columns:
    if lbl == "M1":
        x_tick_labels.append("M1")
    elif "Funct" in lbl or "Surf" in lbl:
        x_tick_labels.append("M2")
    else:
        x_tick_labels.append(lbl)

ax.set_xticks(range(n_cols))
ax.set_xticklabels(x_tick_labels, fontsize=10, fontweight="bold")
ax.set_yticks(range(n_rows))
ax.set_yticklabels(row_labels, fontsize=9, ha="right")
ax.tick_params(axis="both", length=0)
ax.axvline(x=n_eos - 0.5, color="black", linewidth=2.0)


def data_x_to_fig(x_data: float) -> float:
    return ax_left + (x_data + 0.5) / n_cols * ax_width


line_y  = ax_bottom - 0.35 / fig_h
label_y = ax_bottom - 0.65 / fig_h
fig.add_artist(plt.Line2D([data_x_to_fig(-0.5), data_x_to_fig(n_eos - 0.5)],
                          [line_y, line_y], transform=fig.transFigure,
                          color="black", linewidth=1.2, clip_on=False))
fig.text(data_x_to_fig((n_eos - 1) / 2), label_y, "Eosinophils",
         ha="center", va="top", fontsize=10, transform=fig.transFigure)

if n_eos < n_cols:
    fig.add_artist(plt.Line2D([data_x_to_fig(n_eos - 0.5), data_x_to_fig(n_cols - 0.5)],
                              [line_y, line_y], transform=fig.transFigure,
                              color="black", linewidth=1.2, clip_on=False))
    fig.text(data_x_to_fig(n_eos + (n_cols - n_eos - 1) / 2), label_y, "Mac",
             ha="center", va="top", fontsize=10, transform=fig.transFigure)
    sublabel_y = ax_bottom - 0.22 / fig_h
    if n_cols >= n_eos + 3:
        fig.text(data_x_to_fig(n_eos + 1), sublabel_y, "Funct.",
                 ha="center", va="top", fontsize=8, transform=fig.transFigure)
        fig.text(data_x_to_fig(n_eos + 2), sublabel_y, "Surf.",
                 ha="center", va="top", fontsize=8, transform=fig.transFigure)

ax.set_title("Eos Subcluster Unique Regulons (AUCell)", fontsize=13,
             fontweight="bold", pad=10)

cbar_ax = fig.add_axes([ax_left + ax_width + 0.05 / fig_w,
                        ax_bottom + ax_height * 0.2,
                        0.03 / fig_w * fig_h,
                        ax_height * 0.6])
cbar = fig.colorbar(im, cax=cbar_ax)
cbar.set_label("Z-score (AUCell)", fontsize=9)
cbar.set_ticks([-2, -1, 0, 1, 2])
cbar.ax.tick_params(labelsize=8)

out_pdf = os.path.join(FIG_DIR, "Fig5_regulon_heatmap_eos_mac.pdf")
fig.savefig(out_pdf, dpi=300, bbox_inches="tight")
plt.close(fig)
print(f"  Saved: {out_pdf}")

top_df.to_csv(os.path.join(SCENIC, "eos_unique_regulons_per_cluster.csv"), index=False)
print("\n16b complete.")
