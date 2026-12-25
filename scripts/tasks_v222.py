#!/usr/bin/env python3
"""v222 analysis 4 task spec (docs/PREREG_v222_standard.md section 5.2). No label, no omic value. Shared by the label build, the fit runner and the
scoring script. CAND lists the candidates of each cohort in the priority order of the plan; the task list that enters is made by the count rules
(labels_tcga_v222.py, labels_transfer_v222.py, make_tasklist_v222.py) and is stored in docs/transfer_v222/tasklist_v222.json at the freeze."""
import json
from pathlib import Path
MAP = {'driver': 'enet_concat', 'epigenetic': 'l2_concat', 'expression': 'mrna_only_lr'}
ROWS = ['late_equal', 'enet_concat', 'xgboost', 'mrna_only_lr', 'l2_concat']
ROWNAME = {'late_equal': 'LE', 'enet_concat': 'ENET', 'xgboost': 'XGB', 'mrna_only_lr': 'MRNA', 'l2_concat': 'L2C', 'svm_rbf': 'SVM', 'late_stack': 'STACK', 'best_simple': 'BEST'}
ENTREZ = {'CDKN2A': 1029, 'NKX2-1': 7080, 'SOX2': 6657, 'PIK3CA': 5290, 'EGFR': 1956, 'PDGFRA': 5156}
# cohort -> TCGA cancer (CDR abbreviation, TCGA set study), cBioPortal outside study (or None: GDC masked MAF), outside tumour sample types, outside case rule
COHORT = {
 'cptac3_luad': dict(cancer='LUAD', study='luad', cb='luad_cptac_gdc', site='Bronchus and lung', dtype='Adenomas and Adenocarcinomas', dx=None, st=('Primary Tumor',)),
 'cptac3_lusc': dict(cancer='LUSC', study='lusc', cb='lusc_cptac_gdc', site='Bronchus and lung', dtype='Squamous Cell Neoplasms', dx=None, st=('Primary Tumor',)),
 'cptac3_kirc': dict(cancer='KIRC', study='kirc', cb='rcc_cptac_gdc', site='Kidney', dtype=None, dx=('Renal cell carcinoma, NOS',), st=('Primary Tumor',)),
 'cptac3_gbm':  dict(cancer='GBM', study='gbm', cb='brain_cptac_gdc', site='Brain', dtype=None, dx=('Glioblastoma',), st=('Primary Tumor',)),
 'cptac3_skcm': dict(cancer='SKCM', study='skcm', cb=None, site='Skin', dtype=None, dx=None, st=('Primary Tumor',)),
 'cptac3_laml': dict(cancer='LAML', study='laml', cb=None, site='Hematopoietic and reticuloendothelial systems', dtype=None, dx=None,
                     st=('Primary Blood Derived Cancer - Peripheral Blood', 'Primary Blood Derived Cancer - Bone Marrow')),
 'cptac3_ucec': dict(cancer='UCEC', study='ucec', cb='uec_cptac_gdc', site='Uterus, NOS', dtype=None, dx=None, st=('Primary Tumor',)),
 'cptac3_stad': dict(cancer='STAD', study='stad', cb=None, site='Stomach', dtype=None, dx=None, st=('Primary Tumor',)),
 'cptac3_hnsc': dict(cancer='HNSC', study='hnsc', cb='ohnca_cptac_gdc', site='HN', dtype='Squamous Cell Neoplasms', dx=None, st=('Primary Tumor',)),
 'cptac3_paad': dict(cancer='PAAD', study='paad', cb='pancreas_cptac_gdc', site='Pancreas', dtype=None, dx=None, st=('Primary Tumor',)),
}
M = lambda g: ('mut', g); A = lambda g: ('amp', g); D = lambda g: ('del', g)
CAND = {  # priority order inside each cohort (PREREG 5.2 table)
 'cptac3_luad': [M('TP53'), M('KRAS'), M('EGFR'), M('STK11'), M('KEAP1'), D('CDKN2A'), A('NKX2-1')],
 'cptac3_lusc': [D('CDKN2A'), A('SOX2'), M('NFE2L2'), M('KMT2D'), A('PIK3CA'), M('TP53')],
 'cptac3_kirc': [M('PBRM1'), M('SETD2'), M('BAP1'), M('KDM5C'), D('CDKN2A'), ('grade', None)],
 'cptac3_gbm':  [A('EGFR'), D('CDKN2A'), M('PTEN'), M('TP53'), M('NF1'), A('PDGFRA')],
 'cptac3_skcm': [M('BRAF'), M('NRAS'), M('NF1'), M('TP53'), M('ARID2')],
 'cptac3_laml': [M('FLT3'), M('NPM1'), M('DNMT3A'), M('TP53'), M('RUNX1'), M('IDH2')],
 'cptac3_ucec': [M('PTEN'), M('TP53'), M('CTNNB1'), M('ARID1A'), M('PIK3CA'), M('KRAS')],
 'cptac3_stad': [M('TP53'), M('ARID1A'), M('PIK3CA'), M('CDH1')],
 'cptac3_hnsc': [M('TP53'), M('FAT1'), M('PIK3CA'), M('NOTCH1'), M('CDKN2A')],
 'cptac3_paad': [M('TP53'), M('SMAD4'), M('KRAS'), M('CDKN2A')],
}
def lab_name(kind, gene):
    g = (gene or '').replace('-', '').lower()
    return {'mut': g, 'amp': g + 'amp', 'del': g + 'del', 'grade': 'grade'}[kind]
def tcga_set(cohort, kind, gene): return f"t_{COHORT[cohort]['study']}_{lab_name(kind, gene)}"
def out_task(cohort, kind, gene): return f"z_{COHORT[cohort]['study']}_{lab_name(kind, gene)}"
ALL = [(c, k, g) for c, L in CAND.items() for k, g in L]
V220_SCORED = {('cptac3_hnsc', 'amp', 'CCND1'), ('cptac3_hnsc', 'amp', 'SOX2'), ('cptac3_hnsc', 'del', 'CDKN2A'), ('cptac3_paad', 'del', 'CDKN2A')}   # rule 6 (CPTAC cohorts and labels v220 scored)
def tasklist(path='docs/transfer_v222/tasklist_v222.json'):
    return json.loads(Path(path).read_text())
