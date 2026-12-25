#!/usr/bin/env python3
"""
42_b_regulon_compare_aucell.py
Cross-dataset regulon similarity dendrogram (Fig. 5D) using pySCENIC AUCell
from both datasets (Qiu per-cluster C0-C5 and Hu per-depot eWAT/scWAT/BAT).
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import pdist
import warnings
warnings.filterwarnings("ignore")

plt.rcParams.update({"font.family": "sans-serif", "pdf.fonttype": 42,
                     "ps.fonttype": 42, "savefig.dpi": 300})

BASE       = os.environ.get("EOS_ATLAS_BASE", ".")
SCENIC_DIR = os.path.join(BASE, "scenic_per_cluster")
HU_SCENIC  = os.path.join(BASE, "scenic", "hu_scenic")
FIG_DIR    = os.path.join(BASE, "scenic", "figures")
os.makedirs(FIG_DIR, exist_ok=True)

EOS_CLUSTERS = ["C0", "C1", "C2", "C3", "C4", "C5"]
TOP_PER_CLUSTER = 3

# Ubiquitous / broadly expressed TFs excluded from cluster-specificity selection
EXCLUDE = {
    "Erf", "Pura", "Zbtb14", "Rfx5", "Smad3", "Jund", "Bclaf1",
    "Crem", "Atf4", "Etv5", "Zbtb7b", "Sp3", "Elk1", "Cebpb", "Max",
    "Atf3", "Ikzf1", "Atf1", "Cux1", "Stat6", "Elk3"
}

print("=" * 60)
print("42_b_regulon_compare_aucell.py")
print("  Both datasets scored with pySCENIC AUCell")
print("=" * 60)

def extract_tf(col_name):
    return col_name.split("(")[0].strip()

# =============================================================================
# 1. Load our per-cluster AUCell
# =============================================================================
print("\nStep 1: Loading Qiu AUCell data...")

eos_auc_parts = []
eos_group_parts = []
for cl in EOS_CLUSTERS:
    auc_path = os.path.join(SCENIC_DIR, cl, "auc_matrix.csv")
    if os.path.exists(auc_path):
        df = pd.read_csv(auc_path, index_col=0)
        df.columns = [extract_tf(c) for c in df.columns]
        df = df.T.groupby(level=0).max().T
        eos_auc_parts.append(df)
        eos_group_parts.append(pd.Series(cl, index=df.index))
        print(f"  {cl}: {df.shape[0]} cells x {df.shape[1]} regulons")
    else:
        raise FileNotFoundError(f"Missing auc_matrix.csv for cluster {cl}: {auc_path}")

# Combine regulons shared across all clusters
qiu_auc = pd.concat(eos_auc_parts, join="inner")
if qiu_auc.shape[1] == 0:
    raise ValueError("No shared regulons found across eosinophil clusters.")
qiu_group = pd.concat(eos_group_parts)
print(f"  Total Qiu: {len(qiu_auc)} cells, {qiu_auc.shape[1]} regulons "
      f"scored in all {len(EOS_CLUSTERS)} clusters")

# =============================================================================
# 2. Load Hu per-depot AUCell (produced by 42_scenic_hu.sh)
# =============================================================================
print("\nStep 2: Loading Hu per-depot AUCell data...")
hu_auc_parts = []
hu_group_parts = []
for depot in ["eWAT", "scWAT", "BAT"]:
    auc_path = os.path.join(HU_SCENIC, depot, "auc_matrix.csv")
    if not os.path.exists(auc_path):
        raise FileNotFoundError(
            f"Missing auc_matrix.csv for Hu depot {depot} ({auc_path}). "
            f"Run 42_scenic_hu.sh first."
        )
    df = pd.read_csv(auc_path, index_col=0)
    df.columns = [extract_tf(c) for c in df.columns]
    df = df.T.groupby(level=0).max().T
    hu_auc_parts.append(df)
    hu_group_parts.append(pd.Series(f"Hu_{depot}", index=df.index))
    print(f"  Hu_{depot}: {df.shape[0]} cells x {df.shape[1]} regulons")

hu_auc = pd.concat(hu_auc_parts, join="inner")
if hu_auc.shape[1] == 0:
    raise ValueError("Zero regulons survive intersection across all Hu depots.")
hu_group = pd.concat(hu_group_parts)
print(f"  Total Hu: {len(hu_auc)} cells, {hu_auc.shape[1]} regulons")
print(f"  Depots: {hu_group.value_counts().to_dict()}")

# =============================================================================
# 3. Find shared regulons and select top per cluster
# =============================================================================
print("\nStep 3: Finding shared regulons...")

shared_all = sorted(set(qiu_auc.columns) & set(hu_auc.columns))
print(f"  Shared regulons between datasets: {len(shared_all)}")

# Compute Qiu cluster means on shared regulons
cluster_means = {}
for cl in EOS_CLUSTERS:
    mask = qiu_group == cl
    cluster_means[cl] = qiu_auc.loc[mask, shared_all].mean()
mean_df = pd.DataFrame(cluster_means)

# Select top per cluster
selected_tfs = {}
for cl in EOS_CLUSTERS:
    scores = []
    for tf in shared_all:
        if tf in EXCLUDE:
            continue
        max_val = mean_df.loc[tf, cl]
        if max_val < 0.02:
            continue
        if cl != mean_df.columns[np.argmax(mean_df.loc[tf].values)]:
            continue
        sorted_vals = sorted(mean_df.loc[tf].values, reverse=True)
        uniqueness = sorted_vals[0] - sorted_vals[1] if len(sorted_vals) >= 2 else sorted_vals[0]
        scores.append((tf, max_val, uniqueness))
    scores.sort(key=lambda x: x[2], reverse=True)
    for tf, _, _ in scores[:TOP_PER_CLUSTER]:
        selected_tfs[tf] = cl

print(f"\nSelected {len(selected_tfs)} shared regulons:")
for cl in EOS_CLUSTERS:
    tfs = [tf for tf, c in selected_tfs.items() if c == cl]
    if tfs:
        print(f"  {cl}: {', '.join(tfs)}")

sel_list = list(selected_tfs.keys())

# =============================================================================
# 4. Dendrogram (Fig. 5D)
# =============================================================================
print("\nStep 4: Generating dendrogram (Fig. 5D)...")

group_means = {}
for cl in EOS_CLUSTERS:
    mask = qiu_group == cl
    group_means[cl] = qiu_auc.loc[mask, sel_list].mean()

for depot_label in ["Hu_eWAT", "Hu_scWAT", "Hu_BAT"]:
    mask = hu_group == depot_label
    group_means[depot_label] = hu_auc.loc[mask, sel_list].mean()

mean_mat = pd.DataFrame(group_means).T
mean_z = (mean_mat - mean_mat.mean()) / mean_mat.std().replace(0, 1)

dist = pdist(mean_z.values, metric="correlation")
Z = linkage(dist, method="average")

fig, ax = plt.subplots(figsize=(10, 6))
dend = dendrogram(Z, labels=mean_z.index.tolist(), ax=ax,
                  leaf_font_size=12, leaf_rotation=0,
                  above_threshold_color="grey")

for lbl in ax.get_xticklabels():
    txt = lbl.get_text()
    lbl.set_color("#4DAF4A" if txt.startswith("Hu") else "#E63946")
    lbl.set_fontweight("bold")

ax.set_ylabel("1 - Correlation", fontsize=12)
ax.set_title("Regulon-Based Similarity (AUCell, both datasets)",
             fontsize=14, fontweight="bold")

ax.legend(handles=[
    Line2D([0], [0], marker='o', color='w', markerfacecolor='#E63946',
           markersize=10, label='Qiu (HFD Adipose)'),
    Line2D([0], [0], marker='o', color='w', markerfacecolor='#4DAF4A',
           markersize=10, label='Hu (Healthy Adipose)')
], loc="upper right", fontsize=10, frameon=False)

out_dend = os.path.join(FIG_DIR, "42b_aucell_dendrogram_qiu_hu.pdf")
fig.savefig(out_dend, dpi=300, bbox_inches="tight")
plt.close(fig)
print(f"  Saved: {out_dend}")
print("  Leaf order:", [mean_z.index[i] for i in dend["leaves"]])

# =============================================================================
# 5. Summary
# =============================================================================
print("\n========== Summary ==========")
print(f"Qiu regulons: {qiu_auc.shape[1]}")
print(f"Hu regulons: {hu_auc.shape[1]}")
print(f"Shared: {len(shared_all)}")
print(f"Selected for dendrogram: {len(selected_tfs)}")

print("\n42b complete.")
