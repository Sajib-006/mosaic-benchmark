# Gene expression models are statistically equivalent to multi-omic late fusion for cancer classification across TCGA and external cohorts

Code and result files for the paper. Version 1.0.

## Contents

| Path | What it holds |
|---|---|
| `scripts/`, `scripts_v216/`, `tests/` | Code for task building, model fits, scoring and analyses, and biology tests |
| `paper/scripts/` | Scripts that make every number and figure in the paper |
| `paper/numbers/` | Number files and LaTeX macros written by those scripts |
| `poster/figs_v2/` | Export scripts and four small tables read by the figure scripts |
| `docs/` | Plan (PREREG, PLAN), freeze (FREEZE) and result (RESULT) files, scored JSON and CSV files, the trimmed experiment ledger, `GIT_LOG.txt` |
| `figures/` | Figure source data (CSV) and figure files |
| `artifacts/` | Stored fold scores, stored test predictions and score tables |
| `data_manifests/` | Checksums of source files |
| `environment/` | Package versions |
| `PATH_CHANGES.csv` | Files edited for this release, with the hash before and after |

The folders follow the layout of the project repository. The `vNNN` suffix in a
file name is the internal number of the study step. For example, v217 is the
expanded mechanism panel, v222 the outside equivalence test and the standard
analyses, and v228 the readability test.

## Installation

```bash
python3.10 -m venv venv && source venv/bin/activate
pip install -r environment/requirements-server.txt
```

`environment/requirements-server.txt` lists the versions used for the benchmark.
`environment/requirements-cluster.txt` lists the versions used on the cluster
(Python 3.12.1). `environment/r-packages.txt` lists R for DIABLO. The figures use
the Arial font.

Deep and foundation models were run from their official code. Clone each one into
the folder shown and check out the commit.

| Folder | Repository | Commit |
|---|---|---|
| `external/mmdynamics` | github.com/TencentAILabHealthcare/mmdynamics | 06a2bb8a66953be77c53e6a027bc04193c5bdca4 |
| `external/CMGL` | github.com/fanboyang/CMGL | f8e587d0f08488a39d8e01cf0a977eb03f2754fc |
| `external/TabPFN-Wide` | github.com/not-a-feature/TabPFN-Wide | 150dcafef60a111334212637219636f6903849a0 |
| `vendor/MOGONET` and `data/raw/mogonet_v178/MOGONET` | github.com/txWang/MOGONET | 32d9066b7fe289b3f7cdb496a5668834079c274c |

## Reproducing

### 1. Numbers and figures of the paper (no raw data needed)

```bash
python3 paper/scripts/bench_numbers.py        # writes paper/numbers/
python3 paper/scripts/make_figures.py         # main figures, in paper/figures/
python3 paper/scripts/make_supp_figures.py    # supplement figures
```

For this release the three scripts were run on the released files. The files in
`paper/numbers/` came out the same byte for byte.

### 2. Noise test and secondary metrics from stored predictions

```bash
python3 scripts/stats_v218.py artifacts out_v218
```

For 15 design, 11 held-out and 15 panel tasks this gives the same values as
`artifacts/stats_v218/a3_row_metrics.csv`. The `rosmap` task prints `FAIL`,
because its per-patient predictions are not shared. Its fold scores are in
`artifacts/bench_v193/*/rosmap/folds.csv`. Group summaries in the new output that
include `rosmap` therefore differ from the stored ones.

### 3. Full reruns from the public data

Get the sources listed below and place them under `data/raw/` as the download and
build scripts expect. Then run the steps in this order. Each plan and freeze file
in `docs/` gives the exact settings.

| Step | Scripts |
|---|---|
| Design sets | `download_bench_v192.sh`, `build_bench_v192.py`, `build_brca_tcga_v197.py`, `build_dose_v215.py` |
| Simple and deep rows | `run_simple_baselines_v193.py`, `run_deep_baselines_v193.py`, `pilot_harness_v204.py` (mRNA-only row) |
| Held-out tasks | `build_fresh_v208.py`, `fresh_chain_v208.sh`, `expert_cache_v208.py`, `combiners_v208.py` |
| Mechanism panels | `build_mech_v214.py`, `check_labels_v217*.py`, `fill_v217*.py`, `build_mech_v217.py`, `map_v217.py`, `mech_score_v217.py` |
| Noise test | `stats_v218.py`, `fig_stats_v218.py` |
| Extra label check | `check_labels_v219.py`, `build_mech_v219.py`, `score_v219.py` |
| Outside transfer of the class rule | `labels_transfer_v220.py`, `download_transfer_v220.py`, `harmonise_transfer_v220.py`, `transfer_fit_v220.py`, `score_transfer_v220.py` |
| Outside equivalence test | `labels_tcga_v222.py`, `labels_transfer_v222.py`, `make_tasklist_v222.py`, `download_transfer_v222.py`, `build_tcga_sets_v222.py`, `harmonise_transfer_v222.py`, `transfer_fit_v222.py`, `score_transfer_v222.py` |
| Training size, missing omics, all patients, DIABLO, runtime | `curves_v222.py`, `missing_v222.py`, `build_allpat_v222.py`, `diablo_v222.py`, `runtime_v222.py`, `score_v222_standard.py` |
| Biology tests | `bio_*_v212.py`, `bioval_*_v213.py`, `share_*_v217.py`, `scripts_v216/` |
| Readability test | `labels_v227.py`, `build_cache_v227.py`, `folds_v227.py`, `planted_v227.py`, then `folds_v228.py`, `planted_v228.py`, `fit_v228.py`, `score_v228.py` |

The `*.slurm` files show how the jobs were submitted. Set your own account name
(`YOUR_ACCOUNT`) before use.

### Paths and freeze files

Some files are kept byte for byte as they were run, because a freeze or result
file records their hash, and some scripts check those hashes before they start.
These files still name one of two absolute project folders
(`/mnt/disk/sajibacharjeedip/projects/MOSAIC` or
`/projects/apruden_lab/sajib_mosaic`). To run them, link this folder to that
path, or edit the `ROOT` line in your copy. An edited copy will fail the hash
checks. Other files were changed to use paths relative to the release.
`PATH_CHANGES.csv` lists them. The hash in the `sha256_before` column is the one
to compare with older records.

`docs/EXPERIMENT_LEDGER.md` is trimmed. It has one row for each test in the
paper's table of tests with rules fixed before scoring, with ledger entry numbers
and hashes. The pilot scorers of v227 (`score_pilot_v227.py`, `score_v227.py`)
are not tests in that table, so their freeze hashes are not in the file and they
will not start as released.

The commit hashes in the paper refer to the project repository. `docs/GIT_LOG.txt`
lists the commits with their dates.

## Data sources

No raw or processed omics data and no model checkpoints are included, because of
their size and the terms of the sources. Figure source files and prediction files
do hold patient identifiers, class labels and, for a few figures, values of single
genes from the public cohorts.

| Source | Used for | How to get it |
|---|---|---|
| TCGA PanCanAtlas tables on UCSC Xena | Expression, miRNA, 450K methylation, subtypes, phenotype, survival | xenabrowser.net, PanCanAtlas hub (`pancanatlas.xenahubs.net`); URLs in `scripts/download_bench_v192.sh` |
| cBioPortal data hub, TCGA PanCancer Atlas 2018 studies | Methylation tables, copy-number and mutation calls | github.com/cBioPortal/datahub and cbioportal.org/api |
| NCI Genomic Data Commons, PanCanAtlas publication files | MC3 mutations, RPPA, sample quality list, tumor purity | gdc.cancer.gov, `api.gdc.cancer.gov/data/<file id>`; file ids in `docs/PREREG_v227.md` |
| Published supplements | Glioma groups, arm-level copy number, leukocyte fraction | See the references in the paper |
| MOGONET release | Breast cancer (PAM50) and ROSMAP sets | github.com/txWang/MOGONET; ROSMAP source data are under the terms of the AD Knowledge Portal |
| CPTAC (GDC, PDC, LinkedOmics) | Outside cohorts | gdc.cancer.gov, pdc.cancer.gov, linkedomics.org; file ids and checksums in `docs/transfer_v220/`, `docs/transfer_v222/manifest/` |
| GEO GSE39582, GSE62254, GSE36278 | Outside biology checks | ncbi.nlm.nih.gov/geo |
| cBioPortal studies for prostate cancer, METABRIC | Outside checks | cbioportal.org |
| CGGA | Outside glioma cohort | cgga.org.cn |
| MSigDB 2024.1 | Gene sets | gsea-msigdb.org |
| miRBase | miRNA names | mirbase.org |

Each source has its own terms of use. Please follow them.

### File hashes

| File | Holds hashes of |
|---|---|
| `docs/transfer_v222/srcmd5_v222.txt`, `set_hashes_v222.json` | TCGA source files (md5) and built task sets |
| `docs/v227/hashes_deepmed2_v227.txt`, `hashes_arc_v227.txt` | Pooled TCGA source files, including RPPA and MC3 |
| `docs/transfer_v220/SHA256SUMS`, `docs/transfer_v220/harm/SHA256SUMS`, `docs/transfer_v222/harm/SHA256SUMS` | Outside cohort files |
| `data_manifests/cptac_ucec_md5.txt` | CPTAC endometrial files |

Some hash lists also name files that are not in this release, such as label
tables with one row per patient.

## Not included

- Raw and processed omics data, built task sets and model checkpoints.
- Label tables with one row per patient for the outside and pooled tasks. The
  label scripts rebuild them.
- Per-patient predictions for ROSMAP.
- Per-patient predictions of the outside tests, the standard analyses and the
  readability test. Their scored files are in `docs/` and `figures/`.
- Most of the code for methods that were stopped by their own rules. Their plan and result
  files are in `docs/`.

## License

Code is under the MIT License (`LICENSE`). Result files, figures and documents are
under CC BY 4.0 (`LICENSE-DATA`). Third-party data stay under their own terms.
