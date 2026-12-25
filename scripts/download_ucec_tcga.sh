#!/usr/bin/env bash
set -euo pipefail

root="${1:-${MOSAIC_ROOT:-.}/data/raw/ucec_tcga}"
media_base="https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/ucec_tcga_pan_can_atlas_2018"
raw_base="https://raw.githubusercontent.com/cBioPortal/datahub/master/public/ucec_tcga_pan_can_atlas_2018"
mkdir -p "$root"

files=(
  LICENSE
  README.md
  data_clinical_patient.txt
  data_clinical_sample.txt
  data_mrna_seq_v2_rsem.txt
  data_methylation_hm450.txt
  data_rppa.txt
)

for name in "${files[@]}"; do
  case "$name" in
    LICENSE|README.md) url="$raw_base/$name" ;;
    *) url="$media_base/$name" ;;
  esac
  curl --fail --location --retry 4 --continue-at - \
    --output "$root/$name" "$url"
done

(cd "$root" && sha256sum "${files[@]}" > SHA256SUMS)
printf 'Downloaded %s files to %s\n' "${#files[@]}" "$root"
du -sh "$root"
