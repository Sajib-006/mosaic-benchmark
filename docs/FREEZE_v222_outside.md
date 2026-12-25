# FREEZE v222 analysis 4, outside-TCGA equivalence test (2026-11-25)

Fixed before any transfer fit, any TCGA score of a new task beyond the fold-0 reproduction check, and any comparison of an outside label with a prediction. Plan: docs/PREREG_v222_standard.md (commit 0200494). Task list commit: b7400a6. Code commit: 891e107.

## Final task list (30 tasks, 7 cohorts; K0 met: True)

| task | cohort | label | TCGA n | outside n | classes scored (outside counts) |
|---|---|---|---|---|---|
| z_luad_tp53 | cptac3_luad | mut TP53 | 448 | 227 | {'mut': 109, 'wt': 118} |
| z_luad_kras | cptac3_luad | mut KRAS | 448 | 227 | {'mut': 68, 'wt': 159} |
| z_luad_egfr | cptac3_luad | mut EGFR | 448 | 227 | {'mut': 68, 'wt': 159} |
| z_luad_stk11 | cptac3_luad | mut STK11 | 448 | 227 | {'mut': 33, 'wt': 194} |
| z_luad_keap1 | cptac3_luad | mut KEAP1 | 448 | 227 | {'mut': 24, 'wt': 203} |
| z_luad_cdkn2adel | cptac3_luad | del CDKN2A | 448 | 226 | {'del': 34, 'not': 192} |
| z_lusc_cdkn2adel | cptac3_lusc | del CDKN2A | 356 | 107 | {'del': 23, 'not': 84} |
| z_lusc_sox2amp | cptac3_lusc | amp SOX2 | 356 | 107 | {'amp': 30, 'not': 77} |
| z_lusc_kmt2d | cptac3_lusc | mut KMT2D | 346 | 107 | {'mut': 23, 'wt': 84} |
| z_lusc_pik3caamp | cptac3_lusc | amp PIK3CA | 356 | 107 | {'amp': 26, 'not': 81} |
| z_kirc_pbrm1 | cptac3_kirc | mut PBRM1 | 257 | 221 | {'mut': 69, 'wt': 152} |
| z_kirc_setd2 | cptac3_kirc | mut SETD2 | 257 | 221 | {'mut': 28, 'wt': 193} |
| z_kirc_bap1 | cptac3_kirc | mut BAP1 | 257 | 221 | {'mut': 29, 'wt': 192} |
| z_kirc_grade | cptac3_kirc | grade  | 296 | 203 | {'G2': 114, 'G3': 68, 'G4': 21} |
| z_ucec_pten | cptac3_ucec | mut PTEN | 400 | 238 | {'mut': 186, 'wt': 52} |
| z_ucec_tp53 | cptac3_ucec | mut TP53 | 400 | 238 | {'mut': 60, 'wt': 178} |
| z_ucec_ctnnb1 | cptac3_ucec | mut CTNNB1 | 400 | 238 | {'mut': 65, 'wt': 173} |
| z_ucec_arid1a | cptac3_ucec | mut ARID1A | 400 | 238 | {'mut': 128, 'wt': 110} |
| z_ucec_pik3ca | cptac3_ucec | mut PIK3CA | 400 | 238 | {'mut': 101, 'wt': 137} |
| z_ucec_kras | cptac3_ucec | mut KRAS | 400 | 238 | {'mut': 64, 'wt': 174} |
| z_stad_tp53 | cptac3_stad | mut TP53 | 366 | 147 | {'mut': 65, 'wt': 82} |
| z_stad_arid1a | cptac3_stad | mut ARID1A | 366 | 147 | {'mut': 36, 'wt': 111} |
| z_stad_pik3ca | cptac3_stad | mut PIK3CA | 366 | 147 | {'mut': 29, 'wt': 118} |
| z_hnsc_fat1 | cptac3_hnsc | mut FAT1 | 490 | 105 | {'mut': 24, 'wt': 81} |
| z_hnsc_notch1 | cptac3_hnsc | mut NOTCH1 | 490 | 105 | {'mut': 27, 'wt': 78} |
| z_hnsc_cdkn2a | cptac3_hnsc | mut CDKN2A | 490 | 105 | {'mut': 26, 'wt': 79} |
| z_paad_tp53 | cptac3_paad | mut TP53 | 169 | 140 | {'mut': 95, 'wt': 45} |
| z_paad_smad4 | cptac3_paad | mut SMAD4 | 169 | 140 | {'mut': 22, 'wt': 118} |
| z_paad_kras | cptac3_paad | mut KRAS | 169 | 140 | {'mut': 116, 'wt': 24} |
| z_paad_cdkn2a | cptac3_paad | mut CDKN2A | 169 | 140 | {'mut': 29, 'wt': 111} |

Primary: y_t = log(MRNA outside macro-F1 / LE outside macro-F1), zero set to 0.01, mean over tasks, CR2 cluster standard error by cohort, df = cohorts - 1, TOST margin log(1/0.95), each side alpha 0.05; bar: TOST p below 0.05.
Rows: LE, ENET, XGB (cuda on falcon A30), MRNA, L2C; reported: svm_rbf, late_stack, best_simple. Scaling: moment matching (primary), quantile mapping (S4). Metric: macro-F1 over the outside classes kept. Seed 2026. No change after this commit (PREREG 5.9).

Interpretations made while building the list (all label-count rules, fixed before any omic file was read): kidney outside cases are GDC primary_diagnosis "Renal cell carcinoma, NOS" (the CPTAC-3 clear cell cohort; GDC has no clear-cell term), brain would be "Glioblastoma"; a class below its count limit is dropped and the task needs at least 2 classes left on each side, classes scored are those that pass on both sides; label taken from the manifest sample when the outside study lists it, else the first sorted sample; GBM, SKCM and LAML failed the TCGA complete-case rule (139 or fewer patients with 450K).

## Label tables (sha256)

Outside:
```
48218a85e0bb5063b9d198075e955106587004ece60563e55aa05c3be471f1b8  labels/counts_v222.json
0f861304e1c84362d7c9f9aa70ec105011e05d2b5d63befdb9c8c0061dc49e46  labels/z_hnsc_cdkn2a.tsv
8777d7f0ecb02e30b3672a4600a3a38b91d923b68c09b095ef4682fdf54d50b8  labels/z_hnsc_fat1.tsv
a8b695f0df43fedbb833ab7fb3cbba90b5fec34a3117747d15a1305c17fc30a5  labels/z_hnsc_notch1.tsv
af8b155691cb4f171078d408d89e96cbb9f32178dac4e85dc647a8f343e6eee0  labels/z_hnsc_pik3ca.tsv
5a86497e5ea3f36be0bd3f16c50bbd7d7bf6a305a1f553b9d7563a8c4df0eb11  labels/z_hnsc_tp53.tsv
1ad88bfccc7f2b712f0e1fc41795c65888e2e08b81fde8f380685703231d10bf  labels/z_kirc_bap1.tsv
b1068ceed19da9448d89c51f5e7b1f3d0c991bc70ba41f12ba22a4985a0d3341  labels/z_kirc_cdkn2adel.tsv
fdf9db332ea261d39d0da4865a3b24b37c936065df8b94e546903dc2c34704ac  labels/z_kirc_grade.tsv
cc2352999d503636c1e468121ebdbae9ba9d91c4b9eff25e9797550cdc7c64e7  labels/z_kirc_kdm5c.tsv
b1b1e95a02b6596a4d6ee506ff2c9b32e24ec56d2b0082de6b469218a800a20a  labels/z_kirc_pbrm1.tsv
91ac87406154717752a958837e40b8e08dd4ef6276f6b14f16dc57f79ffa33e8  labels/z_kirc_setd2.tsv
6a7293eff93b132a17acddca7f92725f4fa3b4fb6ddcadb3054d68c87799f911  labels/z_luad_cdkn2adel.tsv
8dd394eaaead43c95cded55dfa2aa068cdee84fa50bb8955e48b5ad1d7cfa947  labels/z_luad_egfr.tsv
c7abfd8ea5afca17356c2086f155c367cd5336d920ef9e6ba28dfb1d191c050c  labels/z_luad_keap1.tsv
640e88915cc8db09d821c4a25c4165f2a0ee03ae33fc3ab488f27522464e96dc  labels/z_luad_kras.tsv
a48a3c51de32910c6868505b3628531d2c0be2e3b4f1b2604bf2f28896ba77cf  labels/z_luad_nkx21amp.tsv
9105c583bf2f9e7c1e836a7af6d17b5688af98f85f80bc68803b79aca5a11f93  labels/z_luad_stk11.tsv
7cc17b8fff96fb02f184b94455a04e2a37ad8dd3969583616b84c0f7b2990e2d  labels/z_luad_tp53.tsv
b0c44638be94e59c95459df470213d3a5b8e0b1441c93e35d1e4a37ab94d617a  labels/z_lusc_cdkn2adel.tsv
3bd4d1e5054e7dfc37394997f5198c26b856d9e949a2b8648774d407682eec82  labels/z_lusc_kmt2d.tsv
8ddfff002163d962cddd69daa55da33c1cab92ce565bfd24523952665e8e9e29  labels/z_lusc_nfe2l2.tsv
88b22aec44ac8f54a04264644fa3714438554cab620840e03a955e6d5f8b6a80  labels/z_lusc_pik3caamp.tsv
421bfe1f10578b041803644b490be37b970d812a44a03ccad0b6504b5f677370  labels/z_lusc_sox2amp.tsv
9c358e5806b88ab90b4b33ad6bde1f608939ddb20898234f16e8010928e41e4e  labels/z_lusc_tp53.tsv
ba90f0d2a4ca24f1c9b46afaf8bcb92c040440da88bca9cf43bc0720ab1235cd  labels/z_paad_cdkn2a.tsv
0d55d8cbd249c6e2559d766c4cc44170966ab3130e1dddb23fb499ad38fa22c7  labels/z_paad_kras.tsv
2c40860276a6e7886ac3b5ebbc7813d8acb5a150f96e2495a9358c75225310eb  labels/z_paad_smad4.tsv
84265ec3aa9cd75383df6efdda20d969b1c93a3bd9796b71cf1c840fcc51a1f0  labels/z_paad_tp53.tsv
a490f8cb7d0b5345f314137454f4716ceec6676569349587d1c4cf848158a335  labels/z_stad_arid1a.tsv
55d060a7e4de291ece6c69d948178b2f3e95cf381f1c66eae0be985eb6a80e48  labels/z_stad_cdh1.tsv
7cd5fad768ac2ad0be012ac1b72d5373e04a236b9c0ca0535fc5f497b8cee6f4  labels/z_stad_pik3ca.tsv
6be12c6f5f13ab4fde5b40495e12a1f3a26702f5d8515677361e23bbe0e5ab77  labels/z_stad_tp53.tsv
be26b7810befa45ea5fe1b411328337b30314e02f3bf91942f96eed76ed08655  labels/z_ucec_arid1a.tsv
0c407744eca547ef87e6a889562a22fb8f403085d72b09b97a0bc345492f9edf  labels/z_ucec_ctnnb1.tsv
65f7c945b06501412207725182e5bf11db487b795eb3f9f8422c76e8f5e37abb  labels/z_ucec_kras.tsv
3233b447386e4705b7c4e4002afc06dbc4ca6f97137eb0aeca144411d27d1344  labels/z_ucec_pik3ca.tsv
469bcbbc33450542bffbbde63e4e8dc934806c0d2922ca2cf3fbc77139023936  labels/z_ucec_pten.tsv
5a47d7ba5b489bf215ea48188cb7db104559b8ec0a16da6e5c2433deaf1bd6ab  labels/z_ucec_tp53.tsv
```
TCGA side:
```
50fce3b93a5367d69adaa3dd997d4082043f37447789ae7a045e29c4380ef56c  tcga_labels/t_hnsc_cdkn2a.tsv
05f0d9a17c2864f9d2e0de476cbd766d4c47766f639c03e8cf97f558bb434162  tcga_labels/t_hnsc_fat1.tsv
8747177e12d81ef17fc612261ec517cd8709129cd8efebaa1e558c092d7c48b0  tcga_labels/t_hnsc_notch1.tsv
c7f934c932e63593bbe3d434aba7b3f12be807b003c06bf0a6cce5ca9ebadae7  tcga_labels/t_hnsc_pik3ca.tsv
17a4aae42ac0494f24d1a5ad94043a0716d1092216a4e901cca1d1cc882c5d59  tcga_labels/t_hnsc_tp53.tsv
07334c031c1b193ac8187472f0d72cd10065a145c1374b44c6ecbe344fed5961  tcga_labels/t_kirc_bap1.tsv
95df07f5a630211f36b1261d49e763c45b1e912ea6391d3851d72cad99c57990  tcga_labels/t_kirc_grade.tsv
2c1f6cf0b929056881469fbb969842b728b072e71e82866e1f462bcba49d5adc  tcga_labels/t_kirc_pbrm1.tsv
efc14e81b5d11cb839275e25dc8509b6a8522612749ea41ea36c6e9657dae445  tcga_labels/t_kirc_setd2.tsv
e93a5301844e05a21502cb8e5d856515e026b2ed587b6e2f2240351cbf7c7a56  tcga_labels/t_luad_cdkn2adel.tsv
8967827d7c69b830355f4358ef25ee1ab3c0a70d5e3d4f8b515d0b39676697e8  tcga_labels/t_luad_egfr.tsv
b5f3d23fc0475fe08808558f114624f1f52efbef1498efd944b28ce3639b8b89  tcga_labels/t_luad_keap1.tsv
664806483a35fba46323f78359bec39ce21fa7c956f1661e54df788eaf180dad  tcga_labels/t_luad_kras.tsv
180e53c8d537801c30de1981c7a4d7f5f3cbb670c9c8e0e6eb3c49857da3b430  tcga_labels/t_luad_nkx21amp.tsv
a1bb10327c7d7c46c0e3709082fa98a01c83040d1507a0002605fd19f3885976  tcga_labels/t_luad_stk11.tsv
1fe8b3667af0543fb5e6de6cc0558d61ef46305776ec06b726adb6b257be23db  tcga_labels/t_luad_tp53.tsv
38d6441bdfd8be470b579748ca49643c545713cbc4763ae0f8e1647e8071347a  tcga_labels/t_lusc_cdkn2adel.tsv
50c84d84a38d89100e155a0e9ad39ff04eb8a6295db979aae530ef540083b037  tcga_labels/t_lusc_kmt2d.tsv
a46f924fb857cfd74058f3812080c862a1df858e002d4c209cd11bb23c9dfaff  tcga_labels/t_lusc_nfe2l2.tsv
42d9a1d26468f48a0d929811bbb2531e0c017561ba95d54ccb04d55d6f8b9ec1  tcga_labels/t_lusc_pik3caamp.tsv
26811f08dc243c4c3aa5ed8515b4d466c25b290d1e0f2986419e754b0e9e3682  tcga_labels/t_lusc_sox2amp.tsv
a1ee2f682a546ac09d86ad76238e1f2a0851a6e188d135358b02a019ad65fc9b  tcga_labels/t_lusc_tp53.tsv
7a981c2b1332ead945ab259d1457fd8c3bc1664f82d8d355fcec305d65298f6f  tcga_labels/t_paad_cdkn2a.tsv
6ee1a19f93b2fe8687f18576f2e9e881448589e34c72aa573a0178aa2e6c4a16  tcga_labels/t_paad_kras.tsv
3fee5e640e260ec0d9a00fc3d291f41e59ddd84dce325cc57bae46f4b3225116  tcga_labels/t_paad_smad4.tsv
f4b4598a851eb760c69b5a3b9c8671ee795cf806828f323c49104e255e135d31  tcga_labels/t_paad_tp53.tsv
4afed126fce1c1f79dd5d0420150fe595d4baa9b723b6039440348e1b8a91d80  tcga_labels/t_stad_arid1a.tsv
505ffdf01c2f44fe60182c19ffb9517d02e306912fed1f1f71a12aa5fd112623  tcga_labels/t_stad_cdh1.tsv
97baa9644c112e9e8721c5e1fb4e1967ae08e20f051a69442e39995fb75fb766  tcga_labels/t_stad_pik3ca.tsv
1ff04f1e0a46c0e459135f61d1cc8562020394a07f5a209d66030fba6421591e  tcga_labels/t_stad_tp53.tsv
19c4f2ac43b9d247b3698b09730af8ef12332a64176f01b70f186575c96b3bc7  tcga_labels/t_ucec_arid1a.tsv
fd53435694b7036f58310b4fdf4720ffbca40a79515cb0e9349c8cae85738321  tcga_labels/t_ucec_ctnnb1.tsv
5086988c156063081d803aecf5b4520601b45a6ba953b6e6f4d99f4d0950e7f6  tcga_labels/t_ucec_kras.tsv
abe74797896762d828911496c09f7f8a6cc8c5eb297a2615015f57671b57a3a2  tcga_labels/t_ucec_pik3ca.tsv
acaeb8e4cb53fdb427c6508d21a7031711ad2453807d7ee199d853cb1ec1bc00  tcga_labels/t_ucec_pten.tsv
7f6cf51dcf368791a8e4a6f6a20c09c892e43040c0cbfd3c4bd4b5482f0e2f09  tcga_labels/t_ucec_tp53.tsv
```

## Harmonised files (sha256)

```
32ed600c1574d0f098c7fef5ba7c7b0035fb7a3466a5eeafe44393dea273626d  cptac3_hnsc__t_hnsc_cdkn2a.npz
32ed600c1574d0f098c7fef5ba7c7b0035fb7a3466a5eeafe44393dea273626d  cptac3_hnsc__t_hnsc_fat1.npz
32ed600c1574d0f098c7fef5ba7c7b0035fb7a3466a5eeafe44393dea273626d  cptac3_hnsc__t_hnsc_notch1.npz
df474e16540064966a73711bb1337eb88b10632aa630ec11929e37f0ed19c0f4  cptac3_kirc__t_kirc_bap1.npz
592f6f4e816a9117b64a8522eb4c7fcf20c56ded1341df8d33b4a1c5affd4d77  cptac3_kirc__t_kirc_grade.npz
df474e16540064966a73711bb1337eb88b10632aa630ec11929e37f0ed19c0f4  cptac3_kirc__t_kirc_pbrm1.npz
df474e16540064966a73711bb1337eb88b10632aa630ec11929e37f0ed19c0f4  cptac3_kirc__t_kirc_setd2.npz
4518d27e02bc1546fab9937ce1b27f153c8e52d8a1c001ab3de4413bb49d35cf  cptac3_luad__t_luad_cdkn2adel.npz
46dcef5809d4f7cde2171a803fe994c02e1c3453dd99dee9c975545b5cf6b843  cptac3_luad__t_luad_egfr.npz
46dcef5809d4f7cde2171a803fe994c02e1c3453dd99dee9c975545b5cf6b843  cptac3_luad__t_luad_keap1.npz
46dcef5809d4f7cde2171a803fe994c02e1c3453dd99dee9c975545b5cf6b843  cptac3_luad__t_luad_kras.npz
46dcef5809d4f7cde2171a803fe994c02e1c3453dd99dee9c975545b5cf6b843  cptac3_luad__t_luad_stk11.npz
46dcef5809d4f7cde2171a803fe994c02e1c3453dd99dee9c975545b5cf6b843  cptac3_luad__t_luad_tp53.npz
cbfd580aa38a016d51009616ac74b61f6e526a13955fab704cdbba58740837e1  cptac3_lusc__t_lusc_cdkn2adel.npz
3c228ba64ed37824d06117ab635e195c73760e6f002aaa8d82cc4357777f0d0a  cptac3_lusc__t_lusc_kmt2d.npz
cbfd580aa38a016d51009616ac74b61f6e526a13955fab704cdbba58740837e1  cptac3_lusc__t_lusc_pik3caamp.npz
cbfd580aa38a016d51009616ac74b61f6e526a13955fab704cdbba58740837e1  cptac3_lusc__t_lusc_sox2amp.npz
19a0600b7fb8a47b4b45a9fa249ddb94e0c7d26b4dd2c7fc928027375e88cc58  cptac3_paad__t_paad_cdkn2a.npz
19a0600b7fb8a47b4b45a9fa249ddb94e0c7d26b4dd2c7fc928027375e88cc58  cptac3_paad__t_paad_kras.npz
19a0600b7fb8a47b4b45a9fa249ddb94e0c7d26b4dd2c7fc928027375e88cc58  cptac3_paad__t_paad_smad4.npz
19a0600b7fb8a47b4b45a9fa249ddb94e0c7d26b4dd2c7fc928027375e88cc58  cptac3_paad__t_paad_tp53.npz
32b94658f66edd0d2f46e11e98b86b40d5a928f5ea20ea813013c724798f066e  cptac3_stad__t_stad_arid1a.npz
32b94658f66edd0d2f46e11e98b86b40d5a928f5ea20ea813013c724798f066e  cptac3_stad__t_stad_pik3ca.npz
32b94658f66edd0d2f46e11e98b86b40d5a928f5ea20ea813013c724798f066e  cptac3_stad__t_stad_tp53.npz
0699f8fddff6997841957b5dfed9c2128bf19de6cbad54785ff5eca3fa816f3f  cptac3_ucec__t_ucec_arid1a.npz
0699f8fddff6997841957b5dfed9c2128bf19de6cbad54785ff5eca3fa816f3f  cptac3_ucec__t_ucec_ctnnb1.npz
0699f8fddff6997841957b5dfed9c2128bf19de6cbad54785ff5eca3fa816f3f  cptac3_ucec__t_ucec_kras.npz
0699f8fddff6997841957b5dfed9c2128bf19de6cbad54785ff5eca3fa816f3f  cptac3_ucec__t_ucec_pik3ca.npz
0699f8fddff6997841957b5dfed9c2128bf19de6cbad54785ff5eca3fa816f3f  cptac3_ucec__t_ucec_pten.npz
0699f8fddff6997841957b5dfed9c2128bf19de6cbad54785ff5eca3fa816f3f  cptac3_ucec__t_ucec_tp53.npz
```

## Shared features per (cohort, TCGA set) and duplicate check (largest outside-vs-TCGA mRNA correlation, per-gene z-scores)

| pair | mRNA shared | meth shared | miRNA shared | max corr | stop |
|---|---|---|---|---|---|
| cptac3_hnsc__t_hnsc_cdkn2a | 17407 | 320529 | 629 | 0.580 |  |
| cptac3_hnsc__t_hnsc_fat1 | 17407 | 320529 | 629 | 0.580 |  |
| cptac3_hnsc__t_hnsc_notch1 | 17407 | 320529 | 629 | 0.580 |  |
| cptac3_kirc__t_kirc_bap1 | 17407 | 315943 | 629 | 0.743 |  |
| cptac3_kirc__t_kirc_grade | 17407 | 315941 | 629 | 0.742 |  |
| cptac3_kirc__t_kirc_pbrm1 | 17407 | 315943 | 629 | 0.743 |  |
| cptac3_kirc__t_kirc_setd2 | 17407 | 315943 | 629 | 0.743 |  |
| cptac3_luad__t_luad_cdkn2adel | 17407 | 300958 | 632 | 0.591 |  |
| cptac3_luad__t_luad_egfr | 17407 | 300958 | 632 | 0.591 |  |
| cptac3_luad__t_luad_keap1 | 17407 | 300958 | 632 | 0.591 |  |
| cptac3_luad__t_luad_kras | 17407 | 300958 | 632 | 0.591 |  |
| cptac3_luad__t_luad_stk11 | 17407 | 300958 | 632 | 0.591 |  |
| cptac3_luad__t_luad_tp53 | 17407 | 300958 | 632 | 0.591 |  |
| cptac3_lusc__t_lusc_cdkn2adel | 17407 | 308446 | 629 | 0.618 |  |
| cptac3_lusc__t_lusc_kmt2d | 17407 | 308445 | 629 | 0.619 |  |
| cptac3_lusc__t_lusc_pik3caamp | 17407 | 308446 | 629 | 0.618 |  |
| cptac3_lusc__t_lusc_sox2amp | 17407 | 308446 | 629 | 0.618 |  |
| cptac3_paad__t_paad_cdkn2a | 17407 | 282714 | 629 | 0.636 |  |
| cptac3_paad__t_paad_kras | 17407 | 282714 | 629 | 0.636 |  |
| cptac3_paad__t_paad_smad4 | 17407 | 282714 | 629 | 0.636 |  |
| cptac3_paad__t_paad_tp53 | 17407 | 282714 | 629 | 0.636 |  |
| cptac3_stad__t_stad_arid1a | 16180 | 327766 | 636 | 0.792 |  |
| cptac3_stad__t_stad_pik3ca | 16180 | 327766 | 636 | 0.792 |  |
| cptac3_stad__t_stad_tp53 | 16180 | 327766 | 636 | 0.792 |  |
| cptac3_ucec__t_ucec_arid1a | 14951 | 315656 | 631 | 0.613 |  |
| cptac3_ucec__t_ucec_ctnnb1 | 14951 | 315656 | 631 | 0.613 |  |
| cptac3_ucec__t_ucec_kras | 14951 | 315656 | 631 | 0.613 |  |
| cptac3_ucec__t_ucec_pik3ca | 14951 | 315656 | 631 | 0.613 |  |
| cptac3_ucec__t_ucec_pten | 14951 | 315656 | 631 | 0.613 |  |
| cptac3_ucec__t_ucec_tp53 | 14951 | 315656 | 631 | 0.613 |  |

## Reproduction check on TCGA fold 0 (second run on the same card: CPU rows within 1e-6, ENET and XGB within 0.01)

| task | pass | largest CPU-row difference | ENET difference | XGB difference |
|---|---|---|---|---|
| z_hnsc_cdkn2a | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_hnsc_fat1 | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_hnsc_notch1 | False | 0.00e+00 | 0.0765 | 0.0000 |
| z_kirc_bap1 | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_kirc_grade | False | 0.00e+00 | 0.0223 | 0.0000 |
| z_kirc_pbrm1 | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_kirc_setd2 | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_luad_cdkn2adel | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_luad_egfr | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_luad_keap1 | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_luad_kras | False | 0.00e+00 | 0.0100 | 0.0000 |
| z_luad_stk11 | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_luad_tp53 | False | 0.00e+00 | 0.0223 | 0.0000 |
| z_lusc_cdkn2adel | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_lusc_kmt2d | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_lusc_pik3caamp | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_lusc_sox2amp | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_paad_cdkn2a | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_paad_kras | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_paad_smad4 | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_paad_tp53 | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_stad_arid1a | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_stad_pik3ca | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_stad_tp53 | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_ucec_arid1a | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_ucec_ctnnb1 | False | 0.00e+00 | 0.0500 | 0.0000 |
| z_ucec_kras | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_ucec_pik3ca | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_ucec_pten | True | 0.00e+00 | 0.0000 | 0.0000 |
| z_ucec_tp53 | True | 0.00e+00 | 0.0000 | 0.0000 |

## Reproduction misses accepted (same rule as PREREG A8 of v220; lead decision 2026-11-25)

5 of 30 tasks miss the plan tolerance, all on ENET only: z_hnsc_notch1 (0.0765), z_kirc_grade (0.0223), z_luad_kras (0.0100), z_luad_tp53 (0.0223), z_ucec_ctnnb1 (0.0500). Largest: z_hnsc_notch1.
Cause: the ENET row uses saga without a random_state, so two runs of the same code on the same card differ (as in v220 A8). LE, XGB (cuda), MRNA and L2C are exactly equal in run 1 and run 2 on all 30 tasks. No row code, seed or setting was changed. The primary test uses only MRNA and LE. In the result, the run-to-run spread of ENET is reported next to every secondary result that uses ENET (S2), and no ENET difference smaller than that spread is read as real.

## TCGA sets rebuilt on ARC and checked by hash

The 30 TCGA sets were built on Deepmed2 (build_tcga_sets_v222.py, reproduction of prad and hnsc passed). The Mac link to Deepmed2 was too slow to stage them (about 0.3 MB/s), so they were rebuilt on ARC with the same code (paths patched by sed in scripts/v222build) from the same public sources: Xena mRNA and miRNA (pancanatlas.xenahubs.net, the older S3 address now returns 403) and cBioPortal datahub 450K files. md5 of all 10 source files equals the Deepmed2 copies (docs/transfer_v222/srcmd5_v222.txt, arcbuild/v222_srcmd5_check.log). ARC job 8975306 (26 minutes): every array of every set equals the Deepmed2 array by sha256 (set_hashes_v222.json, arcbuild/v222_build_arc_compare.log: MATCHING_SETS 30 of 30) and the 30 fold files equal the Deepmed2 fold files by sha256 (foldsha_v222.txt, arcbuild/v222_build_arc_foldcheck.log). Harmonisation, reproduction and all fits use the ARC sets.

## Script sha256

- 183bc21298103943bdaa4ecddefc0b098e7d62e3b61d36457b8a1115c758720d  scripts/tasks_v222.py
- 3810e9a748b0128482e5ef71073ad59f3758e213336ce46179fd3e005b7c6279  scripts/labels_tcga_v222.py
- 0731c56315e8d6e4139663fc9650316a39a7731d4409e81b04c0f6f730406dba  scripts/labels_transfer_v222.py
- 0fc6fef69753464cf5c089747593039a284863fa6a822ac1003d521b9f4a14e6  scripts/make_tasklist_v222.py
- cfbc20f495abff5e5a14b98d347bb692ddc696b6de4fb4021bf6b25ab69dda1f  scripts/build_tcga_sets_v222.py
- 93d499fa704d0dbaa638749d2f919738ce97775384ab242f67fbcb59a74c8123  scripts/download_transfer_v222.py
- e315aa98ae70b4024cd07ca21df92fcc9e11a6fcf0c8115087530fd499eda698  scripts/harmonise_transfer_v222.py
- 8999f7b5f2b7227ae2c60b3214167f74f8699d0f57153895512c0d35038636f0  scripts/transfer_fit_v222.py
- bec9330f57e0765db2ffe6aa09eb0494e941655a3e5daf05175d5919b41803c7  scripts/score_transfer_v222.py
- 254c95ebe47bb0418ef5f20949c70c27d119ef1195f04b2a84c6caba0ffe3cb7  scripts/power_v222.py
- 64b2380a9c09627b7784c81f26a627d97f20a4a7fefb49d3f7c367111e65ec1b  scripts/arc_harm_v222.slurm
- 56503e872c4ff03f5533f8428b64829974c96b36594866c0311856ffa8d87b98  scripts/arc_repro_v222.slurm
- 67a8f7e6624dbfaa0c0753ec63757e2c9430177045d6f80541917d69b61f2db1  scripts/arc_transfer_v222.slurm
- 98a8ea13a310cfb4c596467934dda4f8bb3639be2c17cd2de3664c663db64e0f  scripts/arc_tcga10_v222.slurm
- 4754c2ddd2fc9ea65fbcc0356a5a568f5ae418ca2770957e9a78eb93f17a07cc  scripts/arc_build_v222.slurm
- 42f8042e5f5d842cfb0bc03dfefbef24658bd337caa39499f459288ba076b815  scripts/build_methcache_v222.py
- 959931f5d70ada62f56f3ee6b36a1c3cf7ac25ab4027bd9b7f5018ce85b986a8  scripts/dl_public_v222.sh
- 669096a290435f764edeeda9d97823dcbb33cf1a0bf91756fb79b95452fab7c0  scripts/arrhash_v222.py

Freeze commit hash: recorded in the ledger (E55) and in docs/FREEZE_v222_outside.hash.
