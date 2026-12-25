#!/usr/bin/env bash
set -euo pipefail

root="${1:-${MOSAIC_ROOT:-.}/data/raw/ucec_cptac}"
base="https://zenodo.org/api/records/8394329/files"
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$root"

files=(
  'mssm-all_cancers-clinical-clinical_Pan-cancer.May2022.tsv.gz'
  'bcm-ucec-transcriptomics-UCEC-gene_rsem_removed_circRNA_tumor_normal_UQ_log2(x+1)_BCM.txt.gz'
  'bcm-ucec-proteomics-UCEC_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt.gz'
  'bcm-ucec-miRNA-UCEC_miRNAseq_mature_miRNA_RPM_log2_Tumor.txt.gz'
)

for name in "${files[@]}"; do
  curl --fail --location --retry 4 --continue-at - \
    --output "$root/$name" "$base/$name/content"
done

cp "$script_dir/../data_manifests/cptac_ucec_md5.txt" "$root/MD5SUMS.expected"
(cd "$root" && md5sum -c MD5SUMS.expected)
du -sh "$root"
