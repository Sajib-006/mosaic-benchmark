# FREEZE v220 (2026-11-18)

Fixed before any transfer fit and before any outside label is compared with any prediction. Prereg: docs/PREREG_v220_transfer.md (commit 78ece9c).

## Final task list

T3 (primary, 10 tasks): x_ucec_sub (87), x_stad_msi (149), x_hnsc_cdkn2a (107), x_hnsc_sox2 (107), x_hnsc_ccnd1 (107), x_paad_cdkn2a (140), x_ucec_grade (233), x_stad_grade (131), x_hnsc_grade (109), x_paad_grade (131). Classes: driver 4, epigenetic 2, expression 4.
T1 (mRNA only, descriptive): y_coad_cit (422), y_coad_cptac2 (105), y_stad_acrg (191), y_stad_lauren_acrg (292), y_stad_grade_acrg (233), y_brca_lob_metabric (1683), y_lgg_cgga_grade (426), y_lgg_idh_cgga (393), y_lgg_codel_cgga (391).

Map (FREEZE_v217, unchanged): driver ENET, epigenetic L2C, expression MRNA. Rows: LE, ENET, XGB, MRNA, L2C; reported not in the set: svm_rbf, late_stack, best_simple.
Statistic: mean regret of the named row over T3 tasks; exact class-shuffle test (3,150 shuffles for 4, 2, 4); one-sided; bar p below 0.05; testable with at least 6 tasks and 2 classes with 2 tasks. Metric: macro-F1. Scaling: moment matching (primary), quantile mapping (S6 only). Device: cuda on falcon A30 for XGB. Seed 2026. No change after this commit (PREREG 5.5).

## Label tables (sha256, written before any harmonised file existed)

```
edf57273bee3993c3580c02e9ecb84503d78c1472ddfb5aa5d8421f1c48eff14  labels/cna_profile_text_v220.json
d67af3909b01da33479978a94dba4902742437fbe2bf8a2369acacc76da1fdcc  labels/counts_v220.json
a9c0a4d815a6624905e519847d4e972d7e576e8acbe2a1242558597de7a35989  labels/s5_ucec_msi.tsv
e54abc6cba0a1ab32923fd4773e672ad4e8e0cd29790b51b4eddca3a13c578c2  labels/x_hnsc_ccnd1.tsv
c99ba5b8b091b9245d0ae098129ae6d101bb72386bbcdf1b30ae86a4601c357e  labels/x_hnsc_cdkn2a.tsv
444b2c401fec2f4011f0155b043a502c9e1ca3f67664c3655f5a405ff1a09487  labels/x_hnsc_grade.tsv
366052a587b4db3c9e88bc801e00729b791495993ceb0b087cfe1215ae0063e7  labels/x_hnsc_sox2.tsv
a5b6400242ac31fce4e86a7742c34276fed698ed5d715eb05f7f4273f496dab8  labels/x_paad_cdkn2a.tsv
6f10f190c353edefcca76d240698e1877e4cc873892b7ab42e7455224c56c9e4  labels/x_paad_grade.tsv
62d8c64219dece8208b6aec0fa862aa39b744529bd0bcce6cfb837c770008798  labels/x_stad_grade.tsv
250e77fe781900ba75d222841194b3794dee82d08c6b72f127ef06f3ab3c69f5  labels/x_stad_msi.tsv
5aa7bc435b59324fab34ee9fab042b2886db01720b9172f4e9004a5d7bbd8ea1  labels/x_ucec_grade.tsv
2763caa17bc66303e3bd2f4a01caf5e9e0cd1af9b3fcab9cc6b339a2d104a1bb  labels/x_ucec_sub.tsv
1d27dd1b75c7faf8cfd6d496e7be6035315e98bbd5d5b27282e2bee94c4bf37d  labels/y_brca_lob_metabric.tsv
5a3fae78746fcd09d84be3e82b45349664a271e71e5ee5e2bc7931537f00baef  labels/y_coad_cit.tsv
dff2d90314b55da0e0f5be794af68ce841df1317320dde19e6bdfecb837bff35  labels/y_coad_cptac2.tsv
d201e37765d6da0228353c2172b31053bb0ee36c2aacd7c07078c887c03c1d9f  labels/y_lgg_cgga_grade.tsv
602b9be7115327a13ecd5380e8d4be676ededeb2bd961afc100b7b8145032ef7  labels/y_lgg_codel_cgga.tsv
fbde10dcc1b7a5f795bbf61f2f2ffd6029bc96562d169d7a7b14f3b8f16c0cf3  labels/y_lgg_idh_cgga.tsv
2355e1411b5e1454053a4f2220d2b2cc83782c90a7d52922a0f0a52f09554f2e  labels/y_stad_acrg.tsv
b5f4e0d0001ef0e00004d32e946d2e072abefb2c7e36afe080e91b18bfe3aeb5  labels/y_stad_grade_acrg.tsv
f7d72dcc896619773dfc30ef9ece3dd6274df9db8245dda502d6f5c5b79fe43e  labels/y_stad_lauren_acrg.tsv
```

## Harmonised files (sha256)

```
13af68b33b689c2767d60582c57b818d42951471577fafa831a7a72f1ad5dcc8  acrg__r_stad_grade.npz
32eae32d851182853519555778b710f68448994f1a9deb8edae3506369ee27ae  acrg__r_stad_lauren.npz
31867e28369d5a969cee7247c828043120d21c836d28e9207da9bb4c9f368490  acrg__stad.npz
5b2c09c6ffc9a426ed88d4d1baf601e5203ea1448dbf0d38dc2f9cdbd8e25bed  cgga__d_lgg_codel.npz
32efbc2386073f7fa77867dc42a6ce3132c0c433aea6cc0e72327e866e0efdce  cgga__lgg.npz
a2137c0c8290c5264aa06644bf7be3f351cb26be8b3c7c8e50d7882172c1920a  cgga__m_lgg_idh.npz
585ac80a5a1d71de5d063d9b29a389b908205fbc4094198e50b48f8ce268207b  cptac2_colon__coadread.npz
b5a0defae86e7d747a01b076a00083d5f9ed664eb80506571544cf6a777e2d55  cptac3_hnsc__m_hnsc_ccnd1.npz
16ebc2125f5a68a25694c73daa8dd0761d71c0b677e281c2afe9c80dc390a6d2  cptac3_hnsc__m_hnsc_grade.npz
b5a0defae86e7d747a01b076a00083d5f9ed664eb80506571544cf6a777e2d55  cptac3_hnsc__r_hnsc_cdkn2a.npz
b5a0defae86e7d747a01b076a00083d5f9ed664eb80506571544cf6a777e2d55  cptac3_hnsc__r_hnsc_sox2.npz
2dbd14de3f1090520c401399af67912e55ce999a308581c3cba4a28243de42fd  cptac3_paad__d_paad_cdkn2a.npz
1bce01a28c6ac896327528789c12aa4331e48b044d28d41b13d85a5f2d8bde23  cptac3_paad__f_paad_grade.npz
bef620e6b1e648b699c184668a059c0e87965362cc6ce9ed084a021196b7de3c  cptac3_stad__r_stad_grade.npz
bf09a4e27d2f6f70599d490e52c2154c534f0fd0f800da2c72910a3c32677ee5  cptac3_stad__stad.npz
2413edd1d01fb12f110298ab1d67ce4bc3f462b0ea73f5130af51c5529e5abff  cptac3_ucec__r_ucec_grade.npz
9e7559cb28d5aab1290a16bf30402a3e38c122e0d2fc5fc68a901a61f9e96978  cptac3_ucec__ucec.npz
39c8fc4650a295a2f69c08aa343ee82244c4a3fb6af12ec898a8567d25f92aa2  gse39582__coadread.npz
201b7bf64acf72ccc7ee9cb6b0045daa2e8cdccae19ebaf4ed3fd1560fb6129d  metabric__r_brca_lobular.npz
```

## Shared features per (cohort, TCGA set) and duplicate check (largest outside-vs-TCGA mRNA correlation)

| pair | mRNA shared | meth shared | miRNA shared | max corr |
|---|---|---|---|---|
| acrg__r_stad_grade | 15565 | - | - | 0.736 |
| acrg__r_stad_lauren | 15565 | - | - | 0.723 |
| acrg__stad | 15565 | - | - | 0.733 |
| cgga__d_lgg_codel | 15725 | - | - | 0.810 |
| cgga__lgg | 15725 | - | - | 0.810 |
| cgga__m_lgg_idh | 15725 | - | - | 0.810 |
| cptac2_colon__coadread | 17407 | - | - | 0.598 |
| cptac3_hnsc__m_hnsc_ccnd1 | 17407 | 320529 | 629 | 0.581 |
| cptac3_hnsc__m_hnsc_grade | 17407 | 320528 | 629 | 0.581 |
| cptac3_hnsc__r_hnsc_cdkn2a | 17407 | 320529 | 629 | 0.581 |
| cptac3_hnsc__r_hnsc_sox2 | 17407 | 320529 | 629 | 0.581 |
| cptac3_paad__d_paad_cdkn2a | 17407 | 282715 | 629 | 0.635 |
| cptac3_paad__f_paad_grade | 17407 | 282715 | 629 | 0.636 |
| cptac3_stad__r_stad_grade | 16180 | 327769 | 636 | 0.765 |
| cptac3_stad__stad | 16180 | 327765 | 636 | 0.794 |
| cptac3_ucec__r_ucec_grade | 14951 | 315656 | 631 | 0.614 |
| cptac3_ucec__ucec | 14951 | 315655 | 631 | 0.605 |
| gse39582__coadread | 16041 | - | - | 0.647 |
| metabric__r_brca_lobular | 16885 | - | - | 0.640 |

## Reproduction check on TCGA fold 0 (CPU rows within 1e-6, XGB within 0.01 of the stored score)

| task | pass | largest CPU-row difference | XGB difference |
|---|---|---|---|
| x_hnsc_ccnd1 | True | 0.00e+00 | 0.0000 |
| x_hnsc_cdkn2a | True | 1.11e-16 | 0.0000 |
| x_hnsc_grade | False | 7.22e-03 | 0.0000 |
| x_hnsc_sox2 | True | 0.00e+00 | 0.0000 |
| x_paad_cdkn2a | False | 0.00e+00 | 0.0770 |
| x_paad_grade | True | 5.55e-17 | 0.0000 |
| x_stad_grade | True | 0.00e+00 | 0.0000 |
| x_stad_msi | True | 0.00e+00 | 0.0000 |
| x_ucec_grade | True | 5.55e-17 | 0.0000 |
| x_ucec_sub | True | 0.00e+00 | 0.0000 |

## Reproduction misses accepted (PREREG A8)

x_paad_cdkn2a XGB differs from the stored fold 0 by 0.077; a CPU rerun gives exactly the stored value (docs/transfer_v220/repro_cpu), so it is a device effect. x_hnsc_grade ENET differs by 0.0072; a CPU rerun reproduces ENET exactly, so it is a device effect too. All other rows of all 10 sets reproduce exactly. XGB stays on cuda for all transfer fits. No seed or solver change.

## Script sha256

- cd5b6625022846fab02b413322957b4541b2f0bbffdca83f3c75b71d8ae4e724  scripts/tasks_v220.py
- 53b22ea27ac3afb3bbbb8374fa430edcbdfcfb8f1d40b877d46601886a259e54  scripts/labels_transfer_v220.py
- 1f86e4c62ba88c9744844262280fd773962b521eb1944e6653d6c1c8b8fd4377  scripts/download_transfer_v220.py
- 73e46a0c5e816601ae9093c10312b696db1f7f1efa203ddd1eea0bcfb18caacb  scripts/harmonise_transfer_v220.py
- ece94ea60dcb92fd3acb60348333e4e4ebd114e6c53ffaf19b28ea5746d03e65  scripts/transfer_fit_v220.py
- 7f7750744480e45db5b5fbaa4afefa610b1af90f2cc0d9500748704c01c04edc  scripts/score_transfer_v220.py
- 4f84f72d2edfc972d098812948927cb12c24312734d1120baf593cac906bdc81  scripts/fig_v220.py
- f1cdda85fc501c58c7214e1bb2c1a17e47b8592e15aa912bf52260f34f7d7c24  scripts/report_v220.py
- 5e1f68cb3a4bf675a12f5ef2381d6b934e8219e88c52c63429457aca89caf19e  scripts/fake_smoke_v220.py
- 3aea4e86bbe3e53eea82fd1ed77fff25aeaf0de5b1962499ecaec4167194b8da  scripts/power_v220.py
- 1154c3602b3306cf230aa9f1f82fc655974e23e26b7105d29066ee1a1b474949  scripts/arc_harm_v220.slurm
- 39271d2f6a8c93fea8b7153707c74185ba75a39f8468d9766fcdb54289593c20  scripts/arc_repro_v220.slurm
- 4572dec635d9c39e811626ad224e18a20c00cc5afde45bfce55b1450aee66f70  scripts/arc_transfer_v220.slurm
- 6e2e791beeec902df866212193509405c5434234604515bd87de29de74464f3b  scripts/arc_t1_v220.slurm

Freeze commit hash: recorded in the ledger (E37) and in docs/FREEZE_v220.hash.
