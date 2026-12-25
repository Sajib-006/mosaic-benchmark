#!/bin/bash
# ARC login node, tmux: download the public TCGA sources used by the Deepmed2 build, check md5 against Deepmed2, then submit the build job. Resumable (curl -C -).
R=/projects/apruden_lab/sajib_mosaic; cd $R; mkdir -p data/raw/bench_v192/xena data/raw/bench_v192/meth logs
X=https://pancanatlas.xenahubs.net/download
get() { [ -s "$2" ] && grep -q "$(basename $2)" $R/docs/transfer_v222/srcmd5_v222.txt && (cd data/raw/bench_v192 && md5sum -c <(grep "$(basename $2)" $R/docs/transfer_v222/srcmd5_v222.txt) >/dev/null 2>&1) && return 0; for t in 1 2 3 4 5 6; do curl -sSL -C - --retry 3 -A "Mozilla/5.0" -o "$2" "$1" && return 0; sleep 20; done; return 1; }
for f in pancanMiRs_EBadjOnProtocolPlatformWithoutRepsWithUnCorrectMiRs_08_04_16.xena.gz EB%2B%2BAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz; do get $X/$f "data/raw/bench_v192/xena/$(echo $f | sed 's/%2B/+/g')"; echo got $f $(date); done
for s in luad lusc kirc ucec stad hnsc paad prad; do get https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/${s}_tcga_pan_can_atlas_2018/data_methylation_hm450.txt data/raw/bench_v192/meth/${s}_hm450.txt; echo got $s $(date); done
cd data/raw/bench_v192 && md5sum -c $R/docs/transfer_v222/srcmd5_v222.txt > $R/logs/v222_srcmd5_check.log 2>&1; cat $R/logs/v222_srcmd5_check.log; cd $R
if [ $(grep -c ": OK" logs/v222_srcmd5_check.log) = 10 ]; then
  j=$(sbatch --parsable -M tinkercliffs -A prudenlab -p normal_q --qos=tc_normal_short -t 8:00:00 scripts/arc_build_v222.slurm | cut -d';' -f1); echo "BUILD_JOB $j"; echo $j > logs/v222_build_submitted
else echo "MD5 MISMATCH: build not submitted"; fi
echo DL_END
