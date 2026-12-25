cd "${MOSAIC_ROOT:-.}"/data/raw/bench_v192
X=https://tcga-pancan-atlas-hub.s3.us-east-1.amazonaws.com/download
for f in pancanMiRs_EBadjOnProtocolPlatformWithoutRepsWithUnCorrectMiRs_08_04_16.xena.gz EB%2B%2BAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz TCGA_phenotype_denseDataOnlyDownload.tsv.gz Survival_SupplementalTable_S1_20171025_xena_sp TCGASubtype.20170308.tsv.gz; do wget -q -c -O xena/$(echo $f | sed "s/%2B/+/g") $X/$f; done
B=https://media.githubusercontent.com/media/cBioPortal/datahub/master/public
for s in kich kirc kirp lgg ucec stad coadread prad hnsc; do wget -q -c --header="User-Agent: Mozilla/5.0" -O meth/${s}_hm450.txt $B/${s}_tcga_pan_can_atlas_2018/data_methylation_hm450.txt; done
ls -la xena meth | awk "{print \$5, \$9}"
echo ALLDONE
