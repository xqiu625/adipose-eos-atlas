#!/usr/bin/env bash
set -euo pipefail

# Write Cell Ranger multi configuration CSVs for the four 10x Flex pools (BC001-BC004).
# Reference: mm10-2020-A; Mouse Transcriptome Probe Set v1.0.1.

CONFIG_DIR="${CONFIG_DIR:-./config/cellranger_multi}"
RAW_DATA_DIR="${RAW_DATA_DIR:-./data/raw_data}"
RR1316_DIR="${RR1316_DIR:-${RAW_DATA_DIR}/RR1316}"
REF_GENOME="${REF_GENOME:-./reference/refdata-gex-mm10-2020-A}"
PROBE_SET="${PROBE_SET:-./reference/Chromium_Mouse_Transcriptome_Probe_Set_v1.0.1_mm10-2020-A.csv}"

mkdir -p "$CONFIG_DIR"

## RR1316
cat > "${CONFIG_DIR}/RR1316_config.csv" <<EOF
[gene-expression]
reference,${REF_GENOME}
probe-set,${PROBE_SET}
create-bam,true

[libraries]
fastq_id,fastqs,feature_types
RR1316,${RR1316_DIR},Gene Expression

[samples]
sample_id,probe_barcode_ids,description
13,BC001,KO Male HFD
14,BC002,KO Male HFD
15,BC003,KO Female HFD
16,BC004,KO Female HFD
EOF
echo "Wrote ${CONFIG_DIR}/RR1316_config.csv"

## RR0104
cat > "${CONFIG_DIR}/RR0104_config.csv" <<EOF
[gene-expression]
reference,${REF_GENOME}
probe-set,${PROBE_SET}
create-bam,true

[libraries]
fastq_id,fastqs,feature_types
RR0104,${RAW_DATA_DIR},Gene Expression

[samples]
sample_id,probe_barcode_ids,description
1,BC001,WT Male HFD
2,BC002,WT Female HFD
3,BC003,KO Male HFD
4,BC004,KO Female HFD
EOF
echo "Wrote ${CONFIG_DIR}/RR0104_config.csv"

## RR0508
cat > "${CONFIG_DIR}/RR0508_config.csv" <<EOF
[gene-expression]
reference,${REF_GENOME}
probe-set,${PROBE_SET}
create-bam,true

[libraries]
fastq_id,fastqs,feature_types
RR0508,${RAW_DATA_DIR},Gene Expression

[samples]
sample_id,probe_barcode_ids,description
5,BC001,WT Female HFD Infected
6,BC002,WT Female HFD Infected
7,BC003,KO Female HFD Infected
8,BC004,KO Female HFD Infected
EOF
echo "Wrote ${CONFIG_DIR}/RR0508_config.csv"

## RR0912
cat > "${CONFIG_DIR}/RR0912_config.csv" <<EOF
[gene-expression]
reference,${REF_GENOME}
probe-set,${PROBE_SET}
create-bam,true

[libraries]
fastq_id,fastqs,feature_types
RR0912,${RAW_DATA_DIR},Gene Expression

[samples]
sample_id,probe_barcode_ids,description
9,BC001,WT Male HFD
10,BC002,WT Male HFD
11,BC003,WT Female HFD
12,BC004,WT Female HFD
EOF
echo "Wrote ${CONFIG_DIR}/RR0912_config.csv"

echo "Done: 4 multiconfig CSVs written to ${CONFIG_DIR}"
