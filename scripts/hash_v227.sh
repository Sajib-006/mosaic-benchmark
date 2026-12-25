#!/bin/bash
# usage: hash_v227.sh ROOT OUT   Hashes the v227 input files (sha256). One line per file. Skips missing files with a MISSING line.
R=$1; O=$2; cd $R
: > $O
for f in data/raw/bench_v192/xena/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz \
  data/raw/bench_v192/xena/pancanMiRs_EBadjOnProtocolPlatformWithoutRepsWithUnCorrectMiRs_08_04_16.xena.gz \
  data/raw/v223/tcga/TCGA-RPPA-pancan-clean.txt \
  data/raw/v223/tcga/mc3.v0.2.8.PUBLIC.maf.gz \
  data/raw/v223/tcga/merged_sample_quality_annotations.tsv \
  data/raw/v223/tcga/TCGA-CDR-SupplementalTableS1.xlsx \
  data/raw/v227/all_thresholded.by_genes_whitelisted.tsv \
  data/raw/v223/tcga/all_thresholded.by_genes_whitelisted.tsv \
  data/raw/bench_v192/xena/pancan_meth450.xena.gz ; do
  if [ -f "$f" ]; then echo "$(sha256sum "$f" | cut -d' ' -f1)  $f  $(stat -c %s "$f") bytes md5=$(md5sum "$f" | cut -d' ' -f1)" >> $O; else echo "MISSING  $f" >> $O; fi
done
echo HASH_END >> $O
