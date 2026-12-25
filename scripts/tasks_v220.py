#!/usr/bin/env python3
"""v220 task table (docs/PREREG_v220_transfer.md sections 2.2, 2.3, 2.6). No label, no omic value. Shared by the label build,
the fit runner and the scoring script. T3 = three-omic tier (primary), T1 = mRNA-only tier (descriptive)."""
MAP = {'driver': 'enet_concat', 'epigenetic': 'l2_concat', 'expression': 'mrna_only_lr'}   # FREEZE_v217 class map, unchanged
ROWS = ['late_equal', 'enet_concat', 'xgboost', 'mrna_only_lr', 'l2_concat']
ROWNAME = {'late_equal': 'LE', 'enet_concat': 'ENET', 'xgboost': 'XGB', 'mrna_only_lr': 'MRNA', 'l2_concat': 'L2C'}
# task -> dict(tier, tcga set, cohort, class, outside label -> TCGA class (or TCGA group name for collapsed tasks), collapse: TCGA class -> scored class)
T = {
 'x_ucec_sub': dict(tier='T3', tcga='ucec', cohort='cptac3_ucec', cls='epigenetic', collapse=None,
                    lab={'CNV_low': 'CN_LOW', 'CNV_high': 'CN_HIGH', 'MSI-H': 'MSI', 'POLE': 'POLE'}),
 'x_stad_msi': dict(tier='T3', tcga='stad', cohort='cptac3_stad', cls='epigenetic', collapse={'MSI': 'MSI', 'CIN': 'MSS', 'GS': 'MSS', 'EBV': 'MSS'},
                    lab={'MSI': 'MSI', 'MSS': 'MSS'}),
 'x_hnsc_cdkn2a': dict(tier='T3', tcga='r_hnsc_cdkn2a', cohort='cptac3_hnsc', cls='driver', collapse=None, lab={'del': 'del', 'not': 'not'}),
 'x_hnsc_sox2': dict(tier='T3', tcga='r_hnsc_sox2', cohort='cptac3_hnsc', cls='driver', collapse=None, lab={'amp': 'amp', 'not': 'not'}),
 'x_hnsc_ccnd1': dict(tier='T3', tcga='m_hnsc_ccnd1', cohort='cptac3_hnsc', cls='driver', collapse=None, lab={'amp': 'amp', 'not': 'not'}),
 'x_paad_cdkn2a': dict(tier='T3', tcga='d_paad_cdkn2a', cohort='cptac3_paad', cls='driver', collapse=None, lab={'del': 'del', 'not': 'not'}),
 'x_ucec_grade': dict(tier='T3', tcga='r_ucec_grade', cohort='cptac3_ucec', cls='expression', collapse=None, lab={'G1': 'G1', 'G2': 'G2', 'G3': 'G3'}),
 'x_stad_grade': dict(tier='T3', tcga='r_stad_grade', cohort='cptac3_stad', cls='expression', collapse=None, lab={'G2': 'G2', 'G3': 'G3'}),
 'x_hnsc_grade': dict(tier='T3', tcga='m_hnsc_grade', cohort='cptac3_hnsc', cls='expression', collapse=None, lab={'G1': 'G1', 'G2': 'G2', 'G3': 'G3'}),
 'x_paad_grade': dict(tier='T3', tcga='f_paad_grade', cohort='cptac3_paad', cls='expression', collapse=None, lab={'G1': 'G1', 'G2': 'G2', 'G3': 'G3'}),
 'y_coad_cit': dict(tier='T1', tcga='coadread', cohort='gse39582', cls=None, collapse=None, lab={'CIN': 'CIN', 'MSI': 'MSI', 'GS': 'GS'}),
 'y_coad_cptac2': dict(tier='T1', tcga='coadread', cohort='cptac2_colon', cls=None, collapse={'MSI': 'MSI', 'CIN': 'MSS', 'GS': 'MSS'}, lab={'MSI': 'MSI', 'MSS': 'MSS'}),
 'y_stad_acrg': dict(tier='T1', tcga='stad', cohort='acrg', cls=None, collapse={'EBV': 'EBV', 'MSI': 'MSI', 'CIN': 'other', 'GS': 'other'}, lab={'EBV': 'EBV', 'MSI': 'MSI', 'other': 'other'}),
 'y_stad_lauren_acrg': dict(tier='T1', tcga='r_stad_lauren', cohort='acrg', cls=None, collapse=None, lab={'Intestinal': 'Intestinal', 'Diffuse': 'Diffuse'}),
 'y_stad_grade_acrg': dict(tier='T1', tcga='r_stad_grade', cohort='acrg', cls=None, collapse=None, lab={'G2': 'G2', 'G3': 'G3'}),
 'y_brca_lob_metabric': dict(tier='T1', tcga='r_brca_lobular', cohort='metabric', cls=None, collapse=None,
                             lab={'Infiltrating Ductal Carcinoma': 'Infiltrating Ductal Carcinoma', 'Infiltrating Lobular Carcinoma': 'Infiltrating Lobular Carcinoma'}),
 'y_lgg_cgga_grade': dict(tier='T1', tcga='lgg', cohort='cgga', cls=None, collapse=None, lab={'G2': 'G2', 'G3': 'G3'}),
 'y_lgg_idh_cgga': dict(tier='T1', tcga='m_lgg_idh', cohort='cgga', cls=None, collapse=None, lab={'Mutant': 'Mutant', 'WT': 'WT'}),
 'y_lgg_codel_cgga': dict(tier='T1', tcga='d_lgg_codel', cohort='cgga', cls=None, collapse=None, lab={'codel': 'codel', 'noncodel': 'noncodel'}),
}
# cohort -> omics available outside, platform type
COHORT = {
 'cptac3_ucec': dict(omics=('mrna', 'meth', 'mirna'), plat='rnaseq'), 'cptac3_stad': dict(omics=('mrna', 'meth', 'mirna'), plat='rnaseq'),
 'cptac3_hnsc': dict(omics=('mrna', 'meth', 'mirna'), plat='rnaseq'), 'cptac3_paad': dict(omics=('mrna', 'meth', 'mirna'), plat='rnaseq'),
 'gse39582': dict(omics=('mrna',), plat='array'), 'acrg': dict(omics=('mrna',), plat='array'), 'cptac2_colon': dict(omics=('mrna',), plat='rnaseq'),
 'metabric': dict(omics=('mrna',), plat='array'), 'cgga': dict(omics=('mrna',), plat='rnaseq'),
}
def tasks(tier=None): return [k for k, v in T.items() if tier is None or v['tier'] == tier]
