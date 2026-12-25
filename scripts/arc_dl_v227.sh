#!/bin/bash
R=/projects/apruden_lab/sajib_mosaic; cd $R; mkdir -p data/raw/v223/tcga logs
D=data/raw/v223/tcga
get() { # uuid file md5
  f=$D/$2
  if [ -f $f.done ] && [ "$(md5sum $f | cut -d' ' -f1)" = "$3" ]; then echo skip $2; return; fi
  for t in 1 2 3 4 5 6; do
    curl -sSL --retry 3 -C - -o $f https://api.gdc.cancer.gov/data/$1 && break; sleep 20; done
  g=$(md5sum $f | cut -d' ' -f1)
  echo "$2 got=$g want=$3"
  [ "$g" = "$3" ] && echo "$g  $2" > $f.done
}
get 1a7d7be8-675d-4e60-a105-19d4121bdebf merged_sample_quality_annotations.tsv 05ddd2270fb1fb24fbdc2fe9bf7384e5
get 7d64377f-2cea-4ee3-917f-8fcfbcd999e7 all_thresholded.by_genes_whitelisted.tsv 6d983890c5693a556621142eead3d3bb
get 1c8cfe5f-e52d-41ba-94da-f15ea1337efc mc3.v0.2.8.PUBLIC.maf.gz 639ad8f8386e98dacc22e439188aa8fa
echo DL_END
