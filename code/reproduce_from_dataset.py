# -*- coding: utf-8 -*-
"""Reproduction from Supplementary Data 1 of the counts, proportions and summary values reported in the Results,
of the T3 meta-analysis (the one analysis group that met the threshold for meta-analysis), of the same-patient comparisons (Table 4),
of the analysis-group summaries (Supplementary Table S16), and of Figs 2-5 and Supplementary Figs S1-S3.

Usage:   python3 reproduce_from_dataset.py [Supplementary_Data_1_analysis_dataset.xlsx] [output_folder]
Default: Supplementary_Data_1_analysis_dataset.xlsx in this folder (or in ../data/), output to ./python_output
Needs:   Python >= 3.9 with pandas, openpyxl, numpy, scipy and matplotlib.

Every value is computed from the workbook; nothing is typed in except (i) the expected values printed in the manuscript,
against which each computed value is compared, and (ii) the reasons for excluding results in Supplementary Fig. S1, which come
from the extraction records and are not in the workbook (stated in the figure legend and in the README).
Output: python_counts_check.csv (one row per reported value: where it is reported, expected, reproduced, match),
python_T3_synthesis.csv, and the figures as PNG (300 dpi) and PDF. The script exits with status 1 if any value differs.
"""
import itertools
import sys, os, re, csv, collections, statistics as st
import numpy as np
import pandas as pd
from scipy import optimize, stats
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, FancyBboxPatch

HERE = os.path.dirname(os.path.abspath(__file__))
XL = sys.argv[1] if len(sys.argv) > 1 else next((p for p in [os.path.join(HERE, 'Supplementary_Data_1_analysis_dataset.xlsx'),
     os.path.join(HERE, '..', 'data', 'Supplementary_Data_1_analysis_dataset.xlsx')] if os.path.exists(p)), 'Supplementary_Data_1_analysis_dataset.xlsx')
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'python_output')
os.makedirs(OUT, exist_ok=True)
sh = lambda name: pd.read_excel(XL, sheet_name=name)
S, G, P, PO = sh('Studies'), sh('Result_groups'), sh('Primary_results'), sh('Analysis_groups')
GP, B, T3D, PDU = sh('GRADE_profiles'), sh('Two_by_two_tables'), sh('Table3_cohort_display'), sh('Public_dataset_use'); GP0 = GP.copy()
V, Q = sh('Vulnerability_indicators'), sh('QUADAS2_domains')
for df in (G, P):
    for c in ['eligible_for_selection', 'selected_primary', 'within_study_selected', 'in_analysis_scope', 'author_final', 'rule28D_used', 'rule28D_any',
              'rule28D_inherited', 'external_test', 'cluster_naive_CI', 'variance_admissible_main', 'variance_admissible_sensitivity', 'interval_usable_as_reported']:
        df[c] = df[c].astype(str).str.upper().eq('TRUE')
T3D['cohort_representative'] = T3D['cohort_representative'].astype(str).str.upper().eq('TRUE')
T3D['rule28D_any'] = T3D['rule28D_any'].astype(str).str.upper().eq('TRUE')
TASK = dict(zip(S.record_id, S.stratum)); N = len(S)
IN = lambda code, t: t in str(code).split('+')      # a study whose sources were reported separately counts in each of its strata
SC0 = sh('Study_characteristics')
PRODUCT_STUDY = set(SC0[SC0.product_family_evaluation.astype(str).str.upper() == 'TRUE'].record_id)   # evaluations of an existing product family (NOL, qNOX, PainChek or ePAT)
pct = lambda a, b: 100 * a / b

# ======================================================================================================
# 1. Reported values
# ======================================================================================================
CHECKS = []
def chk(where, what, expected, value, fmt='{:d}'):
    got = value if isinstance(value, str) else fmt.format(value)
    CHECKS.append((where, what, expected, got, got == expected))

R = 'Results'
# --- studies and strata
cnt = collections.Counter(t for c in S.stratum for t in str(c).split('+'))
chk(R, 'included studies', '430', N)
for t, n, p in [('T5', '266', '61.9'), ('T4', '112', '26.0'), ('T3', '20', '4.7'), ('T1', '5', '1.2'), ('T2', '5', '1.2'), ('MIX', '9', '2.1'), ('NRSR', '24', '5.6'), ('U', '1', '0.2')]:
    chk(R, f'studies in {t} (studies with separately reported sources counted in each stratum)', n, int(cnt.get(t, 0))); chk(R, f'studies in {t}, %', p, pct(cnt.get(t, 0), N), '{:.1f}')
chk(R, 'studies with separately reported sources in more than one stratum', '11', int(S.stratum.astype(str).str.contains('+', regex=False).sum()))
chk('Table 1', 'publication types (journal / conference / thesis / preprint or other)', '248/132/44/6',
    '/'.join(str(int((S.publication_type == k).sum())) for k in ['journal', 'conference', 'thesis', 'preprint or other']))
unbc = PDU[PDU.dataset == 'UNBC-McMaster'].record_id.nunique()
chk(R, 'studies using UNBC-McMaster', '179', unbc); chk(R, 'studies using UNBC-McMaster, %', '41.6', pct(unbc, N), '{:.1f}')
chk(R, 'studies using UNBC-McMaster = studies with a test or training cohort drawn from it (Study_characteristics)', '179', int(SC0.used_UNBC_McMaster.astype(str).str.upper().eq('TRUE').sum()))
chk(R, 'result groups extracted (rows / distinct results, duplicate records excluded)', '819/813', f'{len(G)}/{int(G.duplicate_of.isna().sum())}')
big = G[G.duplicate_of.isna()].cluster_id.value_counts()
chk(R, 'distinct results from the UNBC-McMaster cohort (largest overlap cluster)', '339', int(big.iloc[0]))
chk(R, 'primary analysis input: results / studies / independent cohorts', '216/179/113', f'{len(P)}/{P.record_id.nunique()}/{P.cluster_id.nunique()}')

# --- validation and vulnerabilities
ext = G[G.external_test]
fam = ext.groupby('record_id').agg(models=('model', lambda s: ' | '.join(map(str, s))), defs=('external_test_type', lambda s: '|'.join(sorted(set(map(str, s))))))
fam['product'] = fam.index.isin(PRODUCT_STUDY)
fam['task'] = fam.index.map(TASK)
def family_of(m):
    if re.search(r'PainChek|ePAT', m): return 'PainChek/ePAT'
    if re.search(r'qNOX|Qnox', m): return 'qNOX'
    return 'NOL'
chk(R, 'studies with an external test', '44', len(fam)); chk(R, 'studies with an external test, %', '10.2', pct(len(fam), N), '{:.1f}')
prod = fam[fam['product']]; other = fam[~fam['product']]
chk(R, 'external: existing product family', '18', len(prod))
pf = prod.models.map(family_of).value_counts()
chk(R, 'product family: NOL / qNOX / PainChek or ePAT', '12/3/3', f"{pf.get('NOL', 0)}/{pf.get('qNOX', 0)}/{pf.get('PainChek/ePAT', 0)}")
chk(R, 'product-family studies among externally tested studies in T3', '9 of 10', f"{prod.task.map(lambda c: IN(c, 'T3')).sum()} of {fam.task.map(lambda c: IN(c, 'T3')).sum()}")
chk(R, 'product-family studies among externally tested studies in T1', '3 of 3', f"{prod.task.map(lambda c: IN(c, 'T1')).sum()} of {fam.task.map(lambda c: IN(c, 'T1')).sum()}")
chk(R, 'external: other studies', '26', len(other)); chk(R, 'external: other studies, %', '6.0', pct(len(other), N), '{:.1f}')
dd = other.defs.value_counts()
chk(R, 'other external tests: different dataset or source / another centre / new prospective or temporal cohort', '17/4/5',
    f"{dd.get('CROSS_DATASET', 0)}/{dd.get('OTHER_CENTRE_SAME_SOURCE', 0)}/{dd.get('PROSPECTIVE_DEPLOYMENT', 0)}")
chk('Fig. 3a', 'externally tested studies by stratum (T1, T2, T3, T4, T5, MIX, NRSR, U)', '3/3/10/12/16/3/3/0',
    '/'.join(str(int(fam.task.map(lambda c: IN(c, t)).sum())) for t in ['T1', 'T2', 'T3', 'T4', 'T5', 'MIX', 'NRSR', 'U']))

# A judgement recorded as one category with its reason in parentheses is counted in that category; judgements that differ between test
# contexts or carry a qualification (e.g. scope of an unsupervised step not stated) are counted together as 'varies or qualified'.
SINGLE = {'absent (leave-one-subject-out stated by the authors)': 'absent', 'absent (patient-level separation reported)': 'absent',
          'absent (patient-level split)': 'absent', 'present (development-stage selection)': 'present'}
def vcat(j):
    j = str(j)
    return {'present': 'present', 'absent': 'absent', 'not stated': 'not stated'}.get(j, SINGLE.get(j, 'varies'))
V['cat'] = V.judgement.map(vcat)
nonT5 = V[V.scope.str.startswith('full')]; T5v = V[V.scope.str.startswith('abbreviated')]
n_non = nonT5.record_id.nunique(); n_t5 = T5v.record_id.nunique()
chk(R, 'studies outside T5 (full inventory)', '175', n_non)
L1 = nonT5[nonT5.indicator == 'L1']
chk(R, 'outside T5: patient-level separation confirmed (L1 absent)', '88', int((L1.cat == 'absent').sum()))
chk(R, 'outside T5: patient-level separation confirmed, %', '50.3', pct((L1.cat == 'absent').sum(), n_non), '{:.1f}')
anyL = nonT5[nonT5.indicator.str.startswith('L') & (nonT5.cat == 'present')].record_id.nunique()
anyO = nonT5[nonT5.indicator.str.startswith('O') & (nonT5.cat == 'present')].record_id.nunique()
chk(R, 'outside T5: at least one leakage mechanism (L1-L4) present', '67', anyL); chk(R, '... %', '38.3', pct(anyL, n_non), '{:.1f}')
chk(R, 'outside T5: at least one other vulnerability (O1-O7) present', '170', anyO); chk(R, '... %', '97.1', pct(anyO, n_non), '{:.1f}')
Lg = nonT5[nonT5.indicator.isin(['L1', 'L2', 'L3', 'L4'])].groupby('record_id').cat.agg(list)
chk(R, 'outside T5: all four leakage mechanisms confirmed absent / none present but at least one not stated', '3/105', f"{sum(all(c == 'absent' for c in x) for x in Lg)}/{sum(('present' not in x) and ('not stated' in x) for x in Lg)}")
L1t = T5v[T5v.indicator == 'L1']
chk(R, 'T5: patient overlap present (L1)', '45', int((L1t.cat == 'present').sum())); chk(R, '... %', '17.6', pct((L1t.cat == 'present').sum(), n_t5), '{:.1f}')
chk(R, 'T5: separation confirmed (L1 absent)', '104', int((L1t.cat == 'absent').sum())); chk(R, '... %', '40.8', pct((L1t.cat == 'absent').sum(), n_t5), '{:.1f}')
chk('Supplementary Results 7', 'T5 L1 not stated / varies by test context or qualified', '95/11', f"{(L1t.cat == 'not stated').sum()}/{(L1t.cat == 'varies').sum()}")
o15 = T5v[T5v.indicator.isin(['O1', 'O5']) & (T5v.cat == 'present')].record_id.nunique()
chk('Supplementary Results 7', 'T5: O1 or O5 present', '227', o15)
fig4 = {c: tuple(int((nonT5[nonT5.indicator == c].cat == k).sum()) for k in ['present', 'not stated', 'varies', 'absent']) for c in ['L1', 'L2', 'L3', 'L4', 'O1', 'O2', 'O3', 'O4', 'O5', 'O6', 'O7']}
chk('Fig. 4a', 'L1-L4 present', '11/16/51/0', '/'.join(str(fig4[c][0]) for c in ['L1', 'L2', 'L3', 'L4']))
chk('Fig. 4a', 'O1-O7 present', '68/50/157/115/131/32/132', '/'.join(str(fig4[c][0]) for c in ['O1', 'O2', 'O3', 'O4', 'O5', 'O6', 'O7']))
qo = S.quadas_overall.value_counts()
chk(R, 'QUADAS-2 overall: high / unclear / low', '136/39/0', f"{qo.get('high', 0)}/{qo.get('unclear', 0)}/{qo.get('low', 0)}")
chk(R, 'QUADAS-2 overall high, %', '77.7', pct(qo.get('high', 0), 175), '{:.1f}')
qd = {d: Q[Q.domain == d].risk_of_bias.value_counts() for d in Q.domain.unique()}
dn = dict(zip(Q.domain, Q.domain_name))
order = sorted(qd, key=str)
chk('Supplementary Results 7', 'QUADAS-2 risk of bias, high/unclear by domain (' + ', '.join(dn[d] for d in order) + '; the text gives only the unclear count for the reference standard)', '86/88; 69/102; 6/160; 73/74',
    '; '.join(f"{qd[d].get('high', 0)}/{qd[d].get('unclear', 0)}" for d in order))
chk('Suppl. Table S9', 'domains at low risk: patient selection / reference standard', '1/9', f"{qd[order[0]].get('low', 0)}/{qd[order[2]].get('low', 0)}")

# --- analysis input (Supplementary Results R1)
SR = 'Supplementary Results 1'
chk(SR, 'studies with no result group (no extractable performance result)', '4', N - G.record_id.nunique())
el = G[G.eligible_for_selection & G.in_analysis_scope]
chk(SR, 'eligible result groups / studies', '407/281', f'{len(el)}/{el.record_id.nunique()}')
wf = G[G.within_study_selected & G.in_analysis_scope]
chk(SR, 'one per study per analysis group: results / studies', '363/280', f'{len(wf)}/{wf.record_id.nunique()}')
disp = sorted(set(wf.record_id) - set(P.record_id))
dstr = wf[wf.record_id.isin(disp)].groupby('record_id').stratum.agg(lambda x: '+'.join(sorted(set(x))))   # stratum of the displaced results
chk(SR, 'studies displaced by an overlapping cohort (by stratum of the displaced results: T5, T4, NRSR)', '101 (77, 23, 1)', f"{len(disp)} ({(dstr == 'T5').sum()}, {(dstr == 'T4').sum()}, {(dstr == 'NRSR').sum()})")
big_id = big.index[0]
chk(SR, 'displaced studies in the UNBC-McMaster cluster', '74', len(set(wf[wf.cluster_id == big_id].record_id) - set(P.record_id)))
chk(SR, 'selected results', '216', f'{int(G.selected_primary.sum())}')
chk(SR, 'primary results: scalar results / 2 x 2 tables', '209/7', f"{(P.metric_family != 'TWO_BY_TWO').sum()}/{(P.metric_family == 'TWO_BY_TWO').sum()}")
chk(SR, 'analysis groups', '147', f'{len(PO)}')
ps = PO.synthesis_tier.value_counts()
chk(SR, 'analysis groups: median and range / described only (metric type) / evidence map only (source-specific contrast) / evidence map only / meta-analysis', '15/54/1/76/1',
    f"{ps.get('median and range', 0)}/{ps.get('described only (metric type)', 0)}/{ps.get('evidence map only (source-specific contrast)', 0)}/{ps.get('evidence map only', 0)}/{ps.get('meta-analysis', 0)}")
va = P[P.variance_admissible_main].metric_family.value_counts()
chk(R, 'results with an admissible reported variance', '19', int(P.variance_admissible_main.sum()))
chk(SR, 'admissible variance: AUROC / Pearson / MAE', '16/2/1', f"{va.get('AUROC', 0)}/{va.get('PEARSON', 0)}/{va.get('MAE', 0)}")
chk(R, 'results added by approximated variances', '6', int(P.variance_admissible_sensitivity.sum() - P.variance_admissible_main.sum()))
au = PO[(PO.metric == 'AUROC') & (PO.independent_clusters >= 5)]
au_s = au.sort_values('main_variance_clusters', ascending=False)
chk(R, 'AUROC comparisons with >= 5 independent cohorts; those with >= 5 admissible variances; maximum among the others (with approximated variances)', '3; 1; 2',
    f"{len(au)}; {int((au.main_variance_clusters >= 5).sum())}; {int(au_s.sensitivity_variance_clusters.iloc[1:].max())}")
chk(SR, 'selection: authors\' final model, n (%)', '142 (65.7)', f'{int(P.author_final.sum())} ({pct(P.author_final.sum(), len(P)):.1f})')
chk(SR, 'selection under rule 28D (including selections made at screening or extraction), n (%); as tie-break', '72 (33.3); 2', f'{int(P.rule28D_any.sum())} ({pct(P.rule28D_any.sum(), len(P)):.1f}); {int(P.rule28D_used.sum())}')

# --- selection directly by cohort (sensitivity, Supplementary Results 1): eligible results set aside at the within-study step whose cohort
# differs from that of the study's result kept in the same analysis group
elg = G[G.eligible_for_selection]; kept = elg[elg.within_study_selected]
pc_rows = []
for x in elg[~elg.within_study_selected].itertuples():
    s_ = kept[(kept.record_id == x.record_id) & (kept.analysis_group == x.analysis_group)]
    if len(s_) and x.cluster_id not in set(s_.cluster_id):
        oth = elg[(elg.analysis_group == x.analysis_group) & (elg.cluster_id == x.cluster_id) & (elg.group_id != x.group_id)]
        pc_rows.append(dict(group_id=x.group_id, record_id=x.record_id, analysis_group=x.analysis_group, cluster_id=x.cluster_id, value=x.point_value, new_cohort=len(oth) == 0))
PCS = pd.DataFrame(pc_rows); PCN = PCS[PCS.new_cohort].drop_duplicates(['analysis_group', 'cluster_id'])
chk(SR, 'per-cohort selection: results set aside within studies from another cohort / studies / of which from cohorts with no other result in the group', '13/8/11',
    f"{len(PCS)}/{PCS.record_id.nunique()}/{len(PCN)}")
def pc_med(g, dec=2):
    v = list(P[P.analysis_group == g].point_value) + list(PCN[PCN.analysis_group == g].value)
    return f"{np.median(v):.{dec}f} ({min(v):.{dec}f}-{max(v):.{dec}f}); {len(v)}"
chk(SR, 'per-cohort selection: T5 Pearson correlation with self-report, median (range); cohorts', '0.61 (0.27-0.88); 10', pc_med('T5|PEARSON|SELF'))
chk(SR, 'per-cohort selection: T5 MAE against NRS 0-10, median (range); cohorts', '1.8 (0.3-4.8); 6', pc_med('T5|MAE|SELF|NRS0_10', 1))

# --- findings by clinical question
t1 = P[(P.stratum == 'T1') & (P.metric_family == 'PEARSON') & (P.reference_construct == 'OBS_ADULT')].point_value
chk(R, 'T1 correlations of PainChek or ePAT with an observational scale (Abbey Pain Scale; PAINAD in one study), range; studies', '0.53-0.91; 4', f'{t1.min():.2f}-{t1.max():.2f}; {len(t1)}')
t1p = P[(P.stratum == 'T1') & (P.reference_construct == 'PSPI')].sort_values('metric_family')
chk(R, 'T1 research model against the PSPI (severe dementia): AUROC; Pearson r; test patients', '0.83; 0.48; 48',
    f"{t1p[t1p.metric_family == 'AUROC'].point_value.iloc[0]:.2f}; {t1p[t1p.metric_family == 'PEARSON'].point_value.iloc[0]:.2f}; {int(t1p.n_test_patients.iloc[0])}")
for gid, exp in [('R15-000948-002', '9/26; 32/34'), ('R15-002593-003', '295/307; 85/93')]:
    b = B[B.group_id == gid].iloc[0]; tp, fp, fn, tn = (int(b[k]) for k in ['tp', 'fp', 'fn', 'tn'])
    chk(R, f'T1 sensitivity; specificity ({gid})', exp, f'{tp}/{tp + fn}; {tn}/{tn + fp}')
chk(R, 'T1 sensitivity and specificity (60 patients)', '0.35; 0.94', f'{9 / 26:.2f}; {32 / 34:.2f}')
chk(R, 'T1 sensitivity and specificity (400 assessments)', '0.96; 0.91', f'{295 / 307:.2f}; {85 / 93:.2f}')

D = T3D[T3D.cohort_representative].merge(P[['group_id', 'validation_level', 'model']], on='group_id', how='left', suffixes=('', '_p'))
def cell(t, ref):
    d = D[(D.stratum == t) & (D.reference_standard == ref)]; v = d.auroc
    return d, f'{v.median():.2f} ({v.min():.2f}-{v.max():.2f}); {d.cluster_id.nunique()}'
d3, s3 = cell('T3', 'Noxious stimulus under anaesthesia')
chk(R, 'T3 AUROC vs standardised noxious stimulation: median (range); cohorts', '0.93 (0.52-0.97); 7', s3)
chk(R, 'T3 cell: externally tested / NOL or qNOX', '7/7', f"{(d3.validation_level == 4).sum()}/{d3.record_id.isin(PRODUCT_STUDY).sum()}")
d4e, s4e = cell('T4', 'Painful procedure (event)'); d4o, s4o = cell('T4', 'Neonatal/paediatric observational scale')
chk(R, 'T4 AUROC vs painful procedure', '0.90 (0.74-0.98); 6', s4e)
chk(R, 'T4 AUROC vs neonatal or paediatric scale', '0.90 (0.68-0.99); 5', s4o)
chk(R, 'T4 AUROC results externally tested', '1', int((pd.concat([d4e, d4o]).validation_level == 4).sum()))
pool = lambda pid: P[P.analysis_group == pid].point_value
v = pool('T4|ACC|OBS_NEO|PAIN_NOPAIN')
chk(R, 'T4 accuracy vs observational scales', '0.93 (0.72-1.00); 8', f'{v.median():.2f} ({v.min():.2f}-{v.max():.2f}); {P[P.analysis_group == "T4|ACC|OBS_NEO|PAIN_NOPAIN"].cluster_id.nunique()}')
for (t_, r_, e_) in [('T1', 'PSPI / FACS (facial-action proxy)', '0.830; 1'), ('T2', 'Adult observational scale', '0.728; 1'), ('NRSR', 'Adult observational scale', '0.787, 0.853; 2'),
                     ('U', 'Adult observational scale', '0.792; 1'), ('NRSR', 'Expert/observer rating', '0.790, 0.990; 2'), ('T3', 'Movement after a noxious stimulus under anaesthesia', '0.840; 1')]:
    d_, _ = cell(t_, r_); chk(R, f'{t_} AUROC vs {r_}: values; cohorts', e_, f"{', '.join(f'{x:.3f}' for x in sorted(d_.auroc))}; {d_.cluster_id.nunique()}")
d5, s5 = cell('T5', 'Self-report')
chk(R, 'T5 AUROC vs self-report', '0.81 (0.62-1.00); 16', s5)
chk(R, 'T5 AUROC vs self-report, externally tested', '2', int((d5.validation_level == 4).sum()))
v = pool('T5|PEARSON|SELF')
chk(R, 'T5 Pearson correlation with self-report', '0.69 (0.32-0.88); 8', f'{v.median():.2f} ({v.min():.2f}-{v.max():.2f}); {len(v)}')
chk(R, 'T5 MAE, VAS 0-10 / NRS 0-10 (4 cohorts each)', '2.3/1.9', f"{pool('T5|MAE|SELF|VAS0_10').median():.1f}/{pool('T5|MAE|SELF|NRS0_10').median():.1f}")
pp = PO[PO.analysis_group == 'T5|PEARSON|PSPI'].iloc[0]
chk(R, 'T5 vs PSPI: studies reporting a correlation; independent cohorts; r', '48; 1; 0.62', f"{int(pp.studies)}; {int(pp.independent_clusters)}; {pool('T5|PEARSON|PSPI').iloc[0]:.2f}")
_, sp = cell('T5', 'PSPI / FACS (facial-action proxy)')
chk(R, 'T5 vs PSPI: single independent AUROC (Table 3)', '0.86', sp.split(' ')[0])
_, se = cell('T5', 'Expert/observer rating')
chk('Table 3', 'T5 AUROC vs expert rating', '0.92 (0.88-0.94); 3', se)
cells = D.groupby(['stratum', 'reference_standard'])
shown = [(k, d) for k, d in cells if d.cluster_id.nunique() >= 3]
chk('Table 3', 'cells with >= 3 independent cohorts; results displayed / all cells', '5; 54', f'{len(shown)}; {len(D)}')
n28 = sum(int(d.rule28D_any.sum()) for _, d in shown)
chk(R, 'Table 3 results selected by rule 28D: in cells with a median; in all displayed', '11; 13', f'{n28}; {int(D.rule28D_any.sum())}')
ok = all(d[~d.rule28D_any].auroc.median() >= d.auroc.median() - 1e-12 for _, d in shown if (~d.rule28D_any).any())
chk(R, 'excluding them leaves each median unchanged or higher', 'True', str(ok))
t3x = [d for (k, d) in shown if k[0] == 'T3'][0]
chk('Supplementary Results 3', 'T3 median without rule-28D results', '0.93', f'{t3x[~t3x.rule28D_any].auroc.median():.2f}')
Dg = D.merge(G[['group_id', 'reference_construct']], on='group_id', how='left')
PCAU = PCN[PCN.group_id.isin(G[(G.metric_family == 'AUROC') & (G.estimand == 'REPORTED_ESTIMATE')].group_id)].merge(G[['group_id', 'stratum', 'reference_construct']], on='group_id')
cpc = []
for (st_, rf_), g_ in PCAU.groupby(['stratum', 'reference_construct']):
    v = list(Dg[(Dg.stratum == st_) & (Dg.reference_construct == rf_)].auroc) + list(g_.value)
    cpc.append(f"{st_} {rf_}: {np.median(v):.2f} ({min(v):.2f}-{max(v):.2f}); {len(v)}")
chk(SR, 'per-cohort selection: Table 3 cells gaining results (median (range); cohorts)', 'T5 OBS_ADULT: 0.91 (0.91-0.98); 3', ' | '.join(cpc))

# --- reporting and certainty
cc = S.claim_completeness.dropna() * 100
q1, q3 = np.percentile(cc, [25, 75], method='weibull')       # = R quantile type 6
chk(R, 'CLAIM 2024 completeness: median (IQR); range', '65.9 (58.5-75.0); 35.0-89.2', f'{np.median(cc):.1f} ({q1:.1f}-{q3:.1f}); {cc.min():.1f}-{cc.max():.1f}')
CI = sh('CLAIM_items')
ci = CI[CI.judgement != 'not applicable'].groupby('record_id').judgement.agg(lambda j: (j == 'yes').mean())
chk('Supplementary Results 8', 'studies whose CLAIM completeness (yes / applicable items) differs from Studies.claim_completeness', '0',
    int(((ci - S.set_index('record_id').claim_completeness.reindex(ci.index)).abs() > 1e-9).sum()))
itm = CI[CI.judgement != 'not applicable'].groupby('item').judgement.agg(lambda j: 100 * (j == 'yes').mean())
chk('Supplementary Results 8', 'least reported CLAIM items, % (de-identification; intended sample size; partition demographics; annotator variability; funding; external testing)',
    '12.6; 15.4; 23.4; 24.5; 25.1; 26.1', '; '.join(f'{itm[i]:.1f}' for i in [11, 21, 36, 18, 44, 33]))
chk(R, 'least reported CLAIM items, rounded %', '13; 15; 23; 25', '; '.join(f'{itm[i]:.0f}' for i in [11, 21, 36, 18]))
SCr = sh('Study_characteristics'); FULL = set(S[S.quadas_overall != 'not applicable (T5)'].record_id); SCr = SCr[SCr.record_id.isin(FULL)]   # 175 studies appraised in full
rep = lambda lab: int((SCr['reported: ' + lab] == 'reported').sum())
chk('Supplementary Results 8', 'reported (outside T5): sex; age; registration or protocol; calibration; explanation output', '87; 122; 18; 5; 51',
    f"{rep('Sex')}; {rep('Age')}; {rep('Registration or published protocol')}; {rep('Calibration')}; {rep('Explanation output')}")
chk('Supplementary Results 8', 'fully appraised studies with validation level 4', '32', int((SCr.highest_validation_level == 4).sum()))
_irr = SCr['reported: Reference-standard inter-rater reliability']
chk('Supplementary Results 7', 'reference-standard inter-rater reliability (outside T5): reported / not applicable (reference a stimulus or an event)', '41/22',
    f"{int((_irr == 'reported').sum())}/{int((_irr == 'not applicable').sum())}")
GP = GP[GP.in_use.astype(str) == 'True']   # 78 bodies in use (identifiers G10-003 and G10-006 not used; G10-008 outside the review question)
cert = GP['Certainty (stratum clinical question)'].value_counts()
chk(R, 'GRADE bodies (active): defined / rated for the clinical question / very low / low / not rated', '78/76/60/16/2',
    f"{len(GP)}/{len(GP) - cert.get('Not rated', 0)}/{cert.get('Very low', 0)}/{cert.get('Low', 0)}/{cert.get('Not rated', 0)}")
src = GP['Certainty (source-specific contrast)'].value_counts()
chk('Suppl. Table S4', 'source-specific contrast: very low / low / moderate / not rated / not rated separately', '54/20/2/1/1',
    f"{src.get('Very low', 0)}/{src.get('Low', 0)}/{src.get('Moderate', 0)}/{src.get('Not rated', 0)}/{src.get('not rated separately', 0)}")
rated = GP[GP['Certainty (stratum clinical question)'] != 'Not rated']
chk(R, 'rated bodies resting on a single independent cohort', '66', int((rated.independent_clusters == 1).sum()))
chk('Supplementary Results 4', 'bodies by stratum: T1/T2/T3/T4/T5/MIX/NRSR/U', '5/3/6/23/32/0/8/1', '/'.join(str(int((GP.stratum == t).sum())) for t in ['T1', 'T2', 'T3', 'T4', 'T5', 'MIX', 'NRSR', 'U']))
CV = sh('GRADE_coverage')
chk('Supplementary Results 4', 'primary results in the diagnostic-accuracy GRADE scope / outside it by design', '93/123',
    f"{(~CV.coverage_status.str.startswith('not rated by design')).sum()}/{CV.coverage_status.str.startswith('not rated by design').sum()}")
chk('Supplementary Results 1', '2 x 2 tables selected as primary results / with patient-independent counts', '7/1',
    f"{(B.selected_as_primary_result.astype(str) == 'True').sum()}/{((B.selected_as_primary_result.astype(str) == 'True') & (B.patient_independent_counts.astype(str) == 'True')).sum()}")
chk('Supplementary Results 4', 'largest number of independent cohorts in a body', '7', int(GP.independent_clusters.max()))

# --- Table 1, every cell, from Study_characteristics and Studies (compared with table1_as_published.csv)
SC = sh('Study_characteristics').set_index('record_id')
for c in ['in_analysis_input', 'facial_input', 'physiological_input', 'audio_input', 'used_public_dataset', 'used_UNBC_McMaster', 'product_family_evaluation']:
    SC[c] = SC[c].astype(str).str.upper().eq('TRUE')
SC = SC.join(S.set_index('record_id')[['quadas_overall', 'claim_completeness']])
def pc(n, d): return f'{n} ({100 * n / d:.1f})' if d else '—'
def med_iqr(v, dec=None):
    v = sorted(v)
    if not v: return '—'
    q = st.quantiles(v, n=4, method='exclusive') if len(v) > 1 else [v[0]] * 3
    f = (lambda x: f'{x:.{dec}f}') if dec is not None else (lambda x: f'{x:.0f}' if abs(x - round(x)) < 1e-9 or x >= 10 else f'{x:.1f}')
    return f'{f(st.median(v))} ({f(q[0])}–{f(q[2])})'
T1C = ['T1', 'T2', 'T3', 'T4', 'MIX', 'NRSR', 'T5', 'All']
def F(c): return SC if c == 'All' else SC[SC.stratum.map(lambda x: IN(x, c))]
def outT5(fn): return lambda c: '—' if c == 'T5' else fn(F(c)[F(c).index.isin(FULL)])   # studies appraised in full (175)
ROWS1 = [('Studies, n (% of 430)', lambda c: pc(len(F(c)), N)),
         ('Contributing a result in this stratum to the analysis input, n (%)', lambda c: pc(int(F(c).in_analysis_input.sum()) if c == 'All' else int(F(c).index.isin(set(P[P.stratum == c].record_id)).sum()), len(F(c)))),
         ('Publication year, median (range)', lambda c: f"{st.median(F(c).year.astype(int)):.0f} ({F(c).year.min()}–{F(c).year.max()})")]
for t, lab in [('journal', 'Journal article'), ('conference', 'Conference paper'), ('thesis', 'Thesis'), ('preprint or other', 'Preprint, book chapter or other')]:
    ROWS1.append((lab, lambda c, t=t: pc(int((F(c).publication_type == t).sum()), len(F(c)))))
for col, lab in [('facial_input', 'Facial input (any)'), ('physiological_input', 'Physiological signals (any)'), ('audio_input', 'Audio or cry (any)'),
                 ('used_public_dataset', 'Used a public dataset'), ('used_UNBC_McMaster', 'UNBC-McMaster Shoulder Pain Expression Archive')]:
    ROWS1.append((lab, lambda c, col=col: pc(int(F(c)[col].sum()), len(F(c)))))
ROWS1 += [('Test patients in the largest test set, median (IQR)', lambda c: med_iqr(list(F(c).largest_test_set_patients.dropna().astype(float)))),
          ('Number of test patients reported, n (%)', lambda c: pc(int(F(c).largest_test_set_patients.notna().sum()), len(F(c))))]
for lv, lab in [(1, 'Level 1: no patient-level separation or not stated'), (2, 'Level 2: patient-grouped cross-validation or hold-out'), (3, 'Level 3: independent test set, same site'),
                (4, 'Level 4: external test'), (0, 'Level not determinable')]:
    ROWS1.append((lab, lambda c, lv=lv: pc(int((F(c).highest_validation_level == lv).sum()), len(F(c)))))
    if lv == 4:
        ROWS1.append(('of which evaluations of an existing product family', lambda c: str(int(F(c).product_family_evaluation.sum()))))
ROWS1 += [('QUADAS-2 overall risk of bias high', outT5(lambda f: pc(int((f.quadas_overall == 'high').sum()), len(f)))),
          ('unclear', outT5(lambda f: pc(int((f.quadas_overall == 'unclear').sum()), len(f)))),
          ('CLAIM 2024 completeness, median % (IQR)', outT5(lambda f: med_iqr(list(100 * f.claim_completeness.dropna().astype(float)), dec=1)))]
for lab in ['Reference-standard inter-rater reliability', 'Race or ethnicity', 'Skin tone', 'Performance by demographic subgroup']:
    ROWS1.append((f'{lab} reported', outT5(lambda f, lab=lab: pc(int((f['reported: ' + lab] == 'reported').sum()), len(f)))))
t1 = [[lab] + [fn(c) for c in T1C] for lab, fn in ROWS1]
pd.DataFrame(t1, columns=['Characteristic'] + T1C).to_csv(os.path.join(OUT, 'python_table1.csv'), index=False, encoding='utf-8-sig')
pub = os.path.join(HERE, 'table1_as_published.csv')
if os.path.exists(pub):
    T1P = {r[0]: r[1:] for r in list(csv.reader(open(pub, encoding='utf-8-sig')))[1:]}
    assert len(T1P) == len(t1), (len(T1P), len(t1))
    for r in t1: chk('Table 1', r[0] + ' (T1 | T2 | T3 | T4 | MIX | NRSR | T5 | All)', ' | '.join(T1P[r[0]]), ' | '.join(r[1:]), '{}')

# --- Table 4: same-patient comparisons (sheet Same_patient_comparisons)
SPC = sh('Same_patient_comparisons')
chk('Results / Table 4', 'same-patient comparisons; by stratum T2/T3/T4/T5/MIX', '25; 3/10/3/8/1', f"{len(SPC)}; " + '/'.join(str(int((SPC.stratum == t).sum())) for t in ['T2', 'T3', 'T4', 'T5', 'MIX']))
chk('Results / Table 4', 'point estimate favours AI / comparator / equal', '18/6/1', '/'.join(str(int((SPC.direction == d).sum())) for d in ['AI', 'comparator', 'equal']))
CLS = ['vital sign', 'nociception index', 'index of hypnotic depth', 'drug concentration', 'assessment by nurses, experts or observers', "patient's own rating"]
chk('Results / Table 4', 'comparator class: vital sign or nociception index / hypnotic depth / drug / nurses, experts or observers / own VAS', '9/6/1/8/1',
    f"{int(SPC.comparator_class.isin(CLS[:2]).sum())}/" + '/'.join(str(int((SPC.comparator_class == c).sum())) for c in CLS[2:]))
chk('Discussion / Table 4', 'direction (AI/comparator/equal) by class: vital sign; nociception index; hypnotic depth; drug; nurses, experts or observers; own rating',
    '3/1/0; 4/0/1; 4/2/0; 1/0/0; 6/2/0; 0/1/0', '; '.join('/'.join(str(int(((SPC.comparator_class == c) & (SPC.direction == d)).sum())) for d in ['AI', 'comparator', 'equal']) for c in CLS))
chk('Table 2', 'T3 direction by class: vital sign; nociception index; hypnotic depth; drug', '2/1/0; 2/0/1; 3/0/0; 1/0/0',
    '; '.join('/'.join(str(int(((SPC.stratum == 'T3') & (SPC.comparator_class == c) & (SPC.direction == d)).sum())) for d in ['AI', 'comparator', 'equal']) for c in CLS[:4]))
pt = SPC.paired_test.astype(str)
chk('Results / Table 4', 'paired test reported; P < 0.001 favouring AI', '6; 5', f"{int(pt.str.startswith(('P', 'McNemar')).sum())}; {int((pt.str.contains('< 0.00') & (SPC.direction == 'AI')).sum())}")
chk('Discussion', 'paired tests favouring AI by comparator class (vital sign; hypnotic depth; nurses or observers)', '2; 2; 1',
    '; '.join(str(int((pt.str.contains('< 0.00') & (SPC.comparator_class == c)).sum())) for c in ['vital sign', 'index of hypnotic depth', 'assessment by nurses, experts or observers']))
lower = SPC.metric == 'MAE'; absr = SPC.record_id == 'V151-REC-000311'
dcalc = np.where(absr, SPC.ai_value.abs() - SPC.comparator_value.abs(), np.where(lower, SPC.comparator_value - SPC.ai_value, SPC.ai_value - SPC.comparator_value))
chk('Table 4', 'differences recomputed from the two values (max absolute discrepancy < 0.0005)', 'True', str(bool(np.max(np.abs(dcalc - SPC.difference_favouring_ai)) < 0.0005)))
# --- Supplementary Table S16: registered descriptive summary of each analysis group summarised by median and range or meta-analysed
S16 = []
for _, g in PO[PO.synthesis_tier.isin(['median and range', 'meta-analysis'])].iterrows():
    c = P[P.analysis_group == g.analysis_group]; s_ = G[(G.analysis_group == g.analysis_group) & (G.within_study_selected.astype(str).str.upper() == 'TRUE')]
    def sm(v):
        v = np.sort(np.asarray(v, float)); q = np.percentile(v, [25, 75])
        return [f'{np.median(v):.2f}', f'{q[0]:.2f}–{q[1]:.2f}', f'{v.min():.2f}–{v.max():.2f}']
    lv = c.validation_level.astype(int).value_counts()
    S16.append([g.analysis_group, g.synthesis_tier, str(len(s_)), str(len(c))] + sm(c.point_value) + sm(s_.point_value) +
               [str(int((c.variance_admissible_main.astype(str).str.upper() == 'TRUE').sum())), '/'.join(str(int(lv.get(k, 0))) for k in (1, 2, 3, 4)),
                str(int((c.estimation_unit == 'PATIENT').sum()))])
pd.DataFrame(S16).to_csv(os.path.join(OUT, 'python_tableS16.csv'), index=False, header=False, encoding='utf-8-sig')
pub16 = os.path.join(HERE, 'tableS16_as_published.csv')
if os.path.exists(pub16):
    T16 = {r[0]: r[1:] for r in list(csv.reader(open(pub16, encoding='utf-8')))[1:]}
    assert len(T16) == len(S16) == 16, (len(T16), len(S16))
    for r in S16: chk('Supplementary Table S16', r[0], ' | '.join(T16[r[0]]), ' | '.join(r[1:]), '{}')
chk('Supplementary Table S16', 'T5 against self-report, pain versus no pain: median (range); cohorts', '0.78 (0.72–0.93); 6',
    f"{[r for r in S16 if r[0] == 'T5|AUROC|SELF|PAIN_NOPAIN'][0][4]} ({[r for r in S16 if r[0] == 'T5|AUROC|SELF|PAIN_NOPAIN'][0][6]}); 6")
# --- selection at extraction, QUADAS-2 rule and applicability, certainty
el2 = G[G.eligible_for_selection.astype(str).str.upper() == 'TRUE'].groupby(['record_id', 'analysis_group']).size()
k1 = P.apply(lambda r: el2.get((r.record_id, r.analysis_group), 0), axis=1)
chk('Methods', 'selected results whose study and analysis group had one eligible recorded result / more than one', '200/16', f'{int((k1 == 1).sum())}/{int((k1 > 1).sum())}')
QS, QD = sh('QUADAS2_signalling'), sh('QUADAS2_domains')
rule = QS.groupby(['record_id', 'domain']).answer.apply(lambda a: 'high' if 'no' in set(a) else ('unclear' if 'not stated' in set(a) else 'low')).rename('pred').reset_index()
qm = QD.merge(rule, on=['record_id', 'domain'])
chk('Methods / Supplementary Table S15', 'domain judgements reproduced by the signalling-question rule', '700/700', f'{int((qm.pred == qm.risk_of_bias).sum())}/{len(qm)}')
d3 = QS[QS.domain == 'D3'].pivot_table(index='record_id', columns='item', values='answer', aggfunc='first')
u3 = QD[(QD.domain == 'D3') & (QD.risk_of_bias == 'unclear')].record_id
chk('Results', 'reference-standard domain unclear; of these, reliability or masking of the reference standard not stated', '160; 160',
    f"{len(u3)}; {int(((d3.loc[u3, 'D3.2'] == 'not stated') | (d3.loc[u3, 'D3.3'] == 'not stated')).sum())}")
ap = QD[QD.domain.isin(['D1', 'D2', 'D3'])].groupby('domain').applicability_concern.value_counts().unstack(fill_value=0)
chk('Supplementary Table S15', 'applicability concern high/low/unclear/not coded (D1; D2; D3)', '31/33/96/15; 15/85/62/13; 15/46/101/13',
    '; '.join(f"{ap.loc[d, 'high']}/{ap.loc[d, 'low']}/{ap.loc[d, 'unclear']}/{ap.loc[d, 'not coded (free-text note only)']}" for d in ['D1', 'D2', 'D3']))
GPu = GP0[GP0.in_use.astype(str) == 'True']; lowb = GPu[GPu['Certainty (stratum clinical question)'] == 'Low']
chk('Results', 'low-certainty bodies: in T5; resting on a single independent cohort', '9; 15', f"{int((lowb.stratum == 'T5').sum())}; {int((lowb.independent_clusters == 1).sum())}")

with open(os.path.join(OUT, 'python_counts_check.csv'), 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.writer(f); w.writerow(['reported_in', 'value', 'expected', 'reproduced', 'match']); w.writerows(CHECKS)
bad = [c for c in CHECKS if not c[4]]
print(f'Reported values checked: {len(CHECKS)}; reproduced exactly: {len(CHECKS) - len(bad)}')
for c in bad: print('  DIFFERS:', c)

# ======================================================================================================
# 2. T3 meta-analysis (REML, Knapp-Hartung, prediction interval with t(k - 2) df); I2 as in metafor
# ======================================================================================================
def reml(yi, vi):
    yi, vi = np.asarray(yi, float), np.asarray(vi, float); k = len(yi)
    def nll(t2):
        w = 1 / (vi + t2); mu = np.sum(w * yi) / np.sum(w)
        return 0.5 * (np.sum(np.log(vi + t2)) + np.log(np.sum(w)) + np.sum(w * (yi - mu) ** 2))
    t2 = optimize.minimize_scalar(nll, bounds=(0, 100), method='bounded', options={'xatol': 1e-12}).x
    t2 = 0.0 if nll(0.0) <= nll(t2) else t2
    w = 1 / (vi + t2); mu = np.sum(w * yi) / np.sum(w)
    qkh = np.sum(w * (yi - mu) ** 2) / (k - 1); se = np.sqrt(qkh / np.sum(w))
    tc = stats.t.ppf(0.975, k - 1); ci = (mu - tc * se, mu + tc * se)
    tp = stats.t.ppf(0.975, k - 2); pi = (mu - tp * np.sqrt(t2 + se ** 2), mu + tp * np.sqrt(t2 + se ** 2))
    pid = (mu - tc * np.sqrt(t2 + se ** 2), mu + tc * np.sqrt(t2 + se ** 2))
    ex = lambda x: 1 / (1 + np.exp(-x))
    wf = 1 / vi; s2 = (k - 1) * np.sum(wf) / (np.sum(wf) ** 2 - np.sum(wf ** 2)); I2 = 100 * t2 / (t2 + s2)
    return dict(k=k, tau2=t2, I2=I2, est=ex(mu), ci_low=ex(ci[0]), ci_high=ex(ci[1]), pi_low=ex(pi[0]), pi_high=ex(pi[1]), pi_default_low=ex(pid[0]), pi_default_high=ex(pid[1]))
POOL = 'T3|AUROC|NOCI|PAIN_NOPAIN'
m = P[(P.analysis_group == POOL) & P.variance_admissible_main]
ex1 = reml(m.estimate_main_transformed, m.variance_main_transformed)
ex2 = reml(m[~m.rule28D_inherited].estimate_main_transformed, m[~m.rule28D_inherited].variance_main_transformed)
exf = reml(m[~m.cluster_naive_CI].estimate_main_transformed, m[~m.cluster_naive_CI].variance_main_transformed)   # set (f): intervals flagged as cluster-naive removed
f_same = set(m[~m.cluster_naive_CI].group_id) == set(m[m.estimation_unit == 'PATIENT'].group_id)   # the two flagged intervals are those of the two results over repeated events
lt30 = (m.n_test_patients < 30) | (m.n_test_patients.isna() & (m.n_test_patients_upper_bound < 30))
exi2 = reml(m[~lt30].estimate_main_transformed, m[~lt30].variance_main_transformed)   # set (i2): fewer than 30 independent test patients removed
# results outside the primary selection (from Result_groups): the second test set of Bergeron 2022 (a re-analysis of the Renaud-Roy 2019 cohort, 25 patients,
# with a 95% CI), which per-cohort selection would keep for that cohort; Norbeck 2025, whose value differs between the text and the table of the report
# (not eligible; reported interval of the table value)
z975 = stats.norm.ppf(0.975); lg = lambda p: np.log(p / (1 - p)); v_ci = lambda lo, hi: ((lg(hi) - lg(lo)) / (2 * z975)) ** 2
BERG, RR, NORB = 'R15-002114-002', 'R15-002428-001', 'R15-000962-001'
gb, gn = G.set_index('group_id').loc[BERG], G.set_index('group_id').loc[NORB]
add_ok = (gb.cluster_id == P.set_index('group_id').loc[RR, 'cluster_id'] and bool(gb.variance_admissible_main) and abs(v_ci(gb.source_reported_CI_low, gb.source_reported_CI_high) - gb.variance_main_transformed) < 1e-6
          and gn.analysis_group == POOL and not gn.eligible_for_selection)
mm = m.set_index('group_id')
yy_, vv_ = list(mm.estimate_main_transformed), list(mm.variance_main_transformed)
iRR = list(mm.index).index(RR)
y_g, v_g = yy_.copy(), vv_.copy(); y_g[iRR], v_g[iRR] = lg(gb.point_value), v_ci(gb.source_reported_CI_low, gb.source_reported_CI_high)
exg = reml(y_g, v_g)                                                                              # Bergeron 2022 (second test set) in place of Renaud-Roy 2019
exn = reml(yy_ + [lg(gn.point_value)], vv_ + [v_ci(gn.source_reported_CI_low, gn.source_reported_CI_high)])   # Norbeck 2025 added
# results of the same cohorts that were not used (sheet T3_synthesis_candidates): every AUROC the five reports give for the index in the whole test population
CA = sh('T3_synthesis_candidates'); CA['used'] = CA.used_in_synthesis.astype(str).str.upper().eq('TRUE')
cu = CA[CA.used].set_index('group_id').loc[list(m.group_id)]
cand_ok = len(CA) == 14 and bool((abs(cu.yi_logit.values - m.estimate_main_transformed.values) < 1e-9).all() and (abs(cu.vi_logit.values - m.variance_main_transformed.values) < 1e-9).all())
KONG = 'R15-000973-001'   # the qNOX cohort reported four stimuli and designated none: the post-stimulus value of each other stimulus in the place of the one used
def with_result(gid, y, v):
    return reml([y if g == gid else a for g, a in zip(m.group_id, m.estimate_main_transformed)], [v if g == gid else a for g, a in zip(m.group_id, m.variance_main_transformed)])
ka = CA[(CA.group_id == KONG) & ~CA.used & (CA.index_value == 'post-stimulus value')]
exk = [(f'alternative result of the qNOX cohort: {r.stimulus_contrast} (AUROC {r.auroc_reported:.2f})', with_result(KONG, r.yi_logit, r.vi_logit)) for r in ka.itertuples()]
kst = CA[(CA.group_id == KONG) & CA.used].stimulus_contrast.iloc[0]   # set (d'): the result selected under rule 28D replaced by the comparable result not selected (registered substitution)
kd = CA[(CA.group_id == KONG) & CA.index_value.str.startswith('change') & (CA.stimulus_contrast == kst)].iloc[0]
exd2 = with_result(KONG, kd.yi_logit, kd.vi_logit)
cpost = CA[CA.used].copy()   # the post-stimulus value of every cohort: the result that used the change from the pre-stimulus value is replaced
for i_, r_ in cpost.iterrows():
    if r_.index_value.startswith('change'):
        alt_ = CA[(CA.group_id == r_.group_id) & CA.index_value.str.startswith('post-stimulus') & (CA.stimulus_contrast == r_.stimulus_contrast)].iloc[0]
        cpost.loc[i_, ['yi_logit', 'vi_logit']] = [alt_.yi_logit, alt_.vi_logit]
cpost = cpost.set_index('group_id').loc[list(m.group_id)]; expost = reml(cpost.yi_logit, cpost.vi_logit)
CA['no'] = range(1, len(CA) + 1); opts = [CA[CA.group_id == g] for g in CA.group_id.unique()]   # all combinations of one reported result per cohort
CB = pd.DataFrame([{'results': '; '.join(f'{o.study_label.iloc[i]} [{o.no.iloc[i]}] {o.auroc_reported.iloc[i]:.2f}' for o, i in zip(opts, ix)),
                    **reml([o.yi_logit.iloc[i] for o, i in zip(opts, ix)], [o.vi_logit.iloc[i] for o, i in zip(opts, ix)])} for ix in itertools.product(*[range(len(o)) for o in opts])])
CB.to_csv(os.path.join(OUT, 'python_T3_alternative_results_all_combinations.csv'), index=False)
alt = P[P.analysis_group.str.startswith(POOL + '|PATIENT') & P.variance_admissible_main]   # the cohort reporting a per-patient median or mean AUROC (separate analysis groups by estimand)
ex3 = {k_: reml(list(m.estimate_main_transformed) + [r.estimate_main_transformed], list(m.variance_main_transformed) + [r.variance_main_transformed]) for k_, r in alt.set_index('analysis_group').iterrows()}
pd.DataFrame([dict(analysis='primary synthesis', **ex1), dict(analysis='sensitivity (d): rule-28D member removed', **ex2), dict(analysis="sensitivity (d'): rule-28D member replaced by the comparable result not selected", **exd2), dict(analysis='sensitivity (f): cluster-naive intervals removed', **exf),
              dict(analysis='sensitivity (i2): fewer than 30 independent test patients removed', **exi2),
              dict(analysis='per-cohort selection: Bergeron 2022 (second test set) in place of Renaud-Roy 2019', **exg),
              dict(analysis='Norbeck 2025 added (value differs between text and table; table value)', **exn),
              dict(analysis='post-stimulus value for every cohort', **expost)] + [dict(analysis=a_, **v) for a_, v in exk] + [dict(analysis=f'analysis-group definition: + {k_}', **v) for k_, v in ex3.items()]).to_csv(os.path.join(OUT, 'python_T3_synthesis.csv'), index=False)
print(f"T3 meta-analysis: k = {ex1['k']}; AUROC {ex1['est']:.2f} (95% CI {ex1['ci_low']:.2f}-{ex1['ci_high']:.2f}); prediction interval t(k-2) {ex1['pi_low']:.4f}-{ex1['pi_high']:.4f}, "
      f"metafor default t(k-1) {ex1['pi_default_low']:.3f}-{ex1['pi_default_high']:.3f}; tau2 {ex1['tau2']:.3f}; I2 {ex1['I2']:.1f}%; set (d) {ex2['est']:.2f} ({ex2['ci_low']:.2f}-{ex2['ci_high']:.2f}), k = {ex2['k']}")
for what, exp, got in [('T3 meta-analysis: k', '5', str(ex1['k'])),
                       ('T3 pooled AUROC (95% CI)', '0.84 (0.53-0.96)', f"{ex1['est']:.2f} ({ex1['ci_low']:.2f}-{ex1['ci_high']:.2f})"),
                       ('T3 prediction interval, t(k - 2)', '0.07-1.00', f"{ex1['pi_low']:.2f}-{ex1['pi_high']:.2f}"),
                       ('T3 tau2 (logit); I2', '1.41; 95', f"{ex1['tau2']:.2f}; {ex1['I2']:.0f}"),
                       ('sensitivity set (d): rule-28D member removed', '0.89 (0.62-0.97); k = 4', f"{ex2['est']:.2f} ({ex2['ci_low']:.2f}-{ex2['ci_high']:.2f}); k = {ex2['k']}"),
                       ("sensitivity set (d'): rule-28D member replaced by the comparable result not selected", '0.83 (0.47-0.96); prediction interval 0.05-1.00', f"{exd2['est']:.2f} ({exd2['ci_low']:.2f}-{exd2['ci_high']:.2f}); prediction interval {exd2['pi_low']:.2f}-{exd2['pi_high']:.2f}"),
                       ('sensitivity set (f): cluster-naive intervals removed', '0.73 (0.16-0.97); k = 3', f"{exf['est']:.2f} ({exf['ci_low']:.2f}-{exf['ci_high']:.2f}); k = {exf['k']}"),
                       ('sensitivity set (f) = the results over repeated events within patients removed', 'True', str(f_same)),
                       ('sensitivity set (i2): fewer than 30 independent test patients removed', '0.82 (0.34-0.98); k = 4', f"{exi2['est']:.2f} ({exi2['ci_low']:.2f}-{exi2['ci_high']:.2f}); k = {exi2['k']}"),
                       ('T3_synthesis_candidates: 14 results; the five used are the results of the synthesis', 'True', str(cand_ok)),
                       ('Bergeron 2022 second test set: same cohort as Renaud-Roy 2019, admissible variance; Norbeck 2025 in the pool, not eligible', 'True', str(bool(add_ok))),
                       ('per-cohort selection: Bergeron 2022 (second test set) in place of Renaud-Roy 2019', '0.85 (0.52-0.96); PI 0.06-1.00; k = 5', f"{exg['est']:.2f} ({exg['ci_low']:.2f}-{exg['ci_high']:.2f}); PI {exg['pi_low']:.2f}-{exg['pi_high']:.2f}; k = {exg['k']}"),
                       ('Norbeck 2025 added (table value)', '0.85 (0.64-0.95); PI 0.17-0.99; k = 6', f"{exn['est']:.2f} ({exn['ci_low']:.2f}-{exn['ci_high']:.2f}); PI {exn['pi_low']:.2f}-{exn['pi_high']:.2f}; k = {exn['k']}"),
                       ('post-stimulus value for every cohort (Martini 2015: post-stimulus value instead of the change)', '0.80 (0.53-0.94); PI 0.11-0.99; k = 5', f"{expost['est']:.2f} ({expost['ci_low']:.2f}-{expost['ci_high']:.2f}); PI {expost['pi_low']:.2f}-{expost['pi_high']:.2f}; k = {expost['k']}"),
                       ('qNOX cohort, post-stimulus value for tetanic stimulation before sufentanil in the place of the one used', '0.84 (0.54-0.96); k = 5', f"{exk[0][1]['est']:.2f} ({exk[0][1]['ci_low']:.2f}-{exk[0][1]['ci_high']:.2f}); k = {exk[0][1]['k']}"),
                       ('qNOX cohort, post-stimulus value for tracheal intubation in the place of the one used', '0.85 (0.60-0.96); k = 5', f"{exk[1][1]['est']:.2f} ({exk[1][1]['ci_low']:.2f}-{exk[1][1]['ci_high']:.2f}); k = {exk[1][1]['k']}"),
                       ('qNOX cohort, post-stimulus value for skin incision in the place of the one used', '0.85 (0.62-0.96); k = 5', f"{exk[2][1]['est']:.2f} ({exk[2][1]['ci_low']:.2f}-{exk[2][1]['ci_high']:.2f}); k = {exk[2][1]['k']}"),
                       ('all combinations of one reported result per cohort: number; range of the pooled AUROC', '32; 0.77-0.85', f"{len(CB)}; {CB.est.min():.2f}-{CB.est.max():.2f}"),
                       ('all combinations of one reported result per cohort: range of the lower prediction limit', '0.05-0.28', f"{CB.pi_low.min():.2f}-{CB.pi_low.max():.2f}"),
                       ('analysis-group definition: cohort with per-patient AUROC added (either estimand)', '0.82 (0.58-0.94); k = 6', '; '.join(sorted({f"{v['est']:.2f} ({v['ci_low']:.2f}-{v['ci_high']:.2f}); k = {v['k']}" for v in ex3.values()})))]:
    CHECKS.append(('Results / Supplementary Results 3 / Table S14', what, exp, got, exp == got))

# ======================================================================================================
# 3. Figures
# ======================================================================================================
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': 0.6,
                     'axes.titlesize': 8, 'axes.labelsize': 8, 'legend.fontsize': 7, 'legend.frameon': False})
INK, MUTED, GRID = '#1f1f1f', '#6b6b6b', '#e6e6e6'
def save(fig, name):
    fig.savefig(os.path.join(OUT, f'{name}.png'), dpi=300); fig.savefig(os.path.join(OUT, f'{name}.pdf')); plt.close(fig)
REF = {'SELF': 'Self-report', 'PSPI': 'PSPI / FACS', 'OBS_NEO': 'Neonatal/paediatric scale', 'OBS_ADULT': 'Adult observational scale', 'EXPERT': 'Expert/observer rating',
       'EVENT': 'Painful procedure', 'NOCI': 'Noxious stimulus (anaesthesia)', 'EHR': 'Record-derived', 'UNRESOLVED': 'Unresolved', 'NRS_RESPONDENT_UNCLEAR': 'NRS, respondent unclear',
       'MIXED': 'Mixed reference'}

# ---- Fig. 2 evidence map
ORDER = ['T1', 'T2', 'T3', 'T4', 'MIX', 'NRSR', 'T5', 'U']
ROW = {'T1': 'T1 Cognitive or communication impairment', 'T2': 'T2 Critically ill, unable to self-report', 'T3': 'T3 Nociception under anaesthesia',
       'T4': 'T4 Neonates, infants, young children', 'MIX': 'Mixed populations', 'NRSR': 'Self-report ability not reported', 'T5': 'T5 Able to self-report',
       'U': 'Population not attributable (U)'}
cols = [c for c in REF if ((P.reference_construct == c)).any()]
vals = np.array([[P[(P.stratum == t) & (P.reference_construct == c)].record_id.nunique() for c in cols] for t in ORDER], float); mx = vals.max()
fig, ax = plt.subplots(figsize=(7.2, 4.2))
ax.imshow(vals, cmap=matplotlib.colors.LinearSegmentedColormap.from_list('seq', ['#f7fbff', '#08306b']), vmin=0, vmax=mx, aspect='auto')
ax.set_xticks(range(len(cols))); ax.set_xticklabels([REF[c] for c in cols], rotation=35, ha='right', fontsize=6.6)
ax.set_yticks(range(len(ORDER))); ax.set_yticklabels([ROW[t] for t in ORDER], fontsize=7)
for i in range(len(ORDER)):
    for j in range(len(cols)):
        v = int(vals[i, j])
        if v: ax.text(j, i, str(v), ha='center', va='center', fontsize=7, color='white' if v > mx * 0.55 else INK)
ax.set_xticks(np.arange(-.5, len(cols), 1), minor=True); ax.set_yticks(np.arange(-.5, len(ORDER), 1), minor=True)
ax.grid(which='minor', color='white', linewidth=2); ax.tick_params(which='minor', length=0)
for s_ in ['top', 'right', 'left', 'bottom']: ax.spines[s_].set_visible(False)
for i, t in enumerate(ORDER):
    ax.text(len(cols) - 0.35, i, f"{P[P.stratum == t].record_id.nunique()}", ha='left', va='center', fontsize=6.6, color=MUTED)
ax.text(len(cols) - 0.35, -0.85, 'Studies with results\nin the analysis input', ha='left', va='bottom', fontsize=6.0, color=MUTED)
fig.subplots_adjust(left=0.34, right=0.86, top=0.90, bottom=0.30); save(fig, 'Fig2_evidence_map')

# ---- Fig. 3 external tests and public datasets
SHORT = {'T1': 'T1 Cognitive/communication\nimpairment', 'T2': 'T2 Critically ill,\nunable to self-report', 'T3': 'T3 Nociception under\nanaesthesia',
         'T4': 'T4 Neonates, infants,\nyoung children', 'T5': 'T5 Able to\nself-report', 'MIX': 'Mixed populations', 'NRSR': 'Self-report ability\nnot reported'}
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.5), gridspec_kw={'width_ratios': [1.7, 1]})
ax = axes[0]; R6 = [t for t in ['T1', 'T2', 'T3', 'T4', 'T5', 'MIX', 'NRSR']]; y = np.arange(len(R6))[::-1]
COLM, COLD = '#E69F00', '#0072B2'
for yi, t in zip(y, R6):
    inn = fam.task.map(lambda c: IN(c, t)); n_, m_, d_ = int(cnt.get(t, 0)), int((inn & fam['product']).sum()), int((inn & ~fam['product']).sum())
    if n_ == 0: ax.text(1, yi, 'no studies', va='center', fontsize=6.5, color=MUTED); continue
    if m_ + d_ == 0: ax.text(1.5, yi, f'0/{n_}', va='center', fontsize=6.3, color=INK); continue
    pm, pdv = 100 * m_ / n_, 100 * d_ / n_
    ax.barh(yi, pdv, color=COLD, height=0.68, edgecolor='white'); ax.barh(yi, pm, left=pdv, color=COLM, height=0.68, edgecolor='white')
    lab = f'{m_ + d_}/{n_}' + (f'  ({m_} product family, {d_} other)' if m_ and d_ else ('  (all product family)' if m_ else ''))
    ax.text(pdv + pm + 1.2, yi, lab, va='center', fontsize=6.3, color=INK)
ax.set_yticks(y); ax.set_yticklabels([SHORT[t] for t in R6], fontsize=6.4); ax.set_xlim(0, 100); ax.set_ylim(-0.6, len(R6) - 0.4)
ax.set_xlabel('% of studies with an external test'); ax.xaxis.grid(True, color=GRID, linewidth=0.5); ax.set_axisbelow(True)
ax.set_title('a  External tests by stratum', loc='left', fontsize=7.4)
ax.legend(handles=[Patch(color=COLD, label='Other studies (research models)'), Patch(color=COLM, label='Existing product family (NOL, qNOX, PainChek/ePAT)')],
          loc='upper left', bbox_to_anchor=(-0.02, -0.16), ncol=2, fontsize=6.2)
ax = axes[1]; dsn = PDU.groupby('dataset').record_id.nunique().sort_values(); yy = np.arange(len(dsn))
ax.barh(yy, 100 * dsn.values / N, color='#4292c6', height=0.68, edgecolor='white')
for yi, (k, n_) in zip(yy, dsn.items()): ax.text(100 * n_ / N + 0.6, yi, f'{n_}', va='center', fontsize=6.5)
ax.set_yticks(yy); ax.set_yticklabels(dsn.index, fontsize=6.5); ax.set_xlabel(f'% of {N} studies'); ax.set_xlim(0, 50); ax.set_ylim(-0.6, len(dsn) - 0.4)
ax.set_title('b  Public datasets', loc='left', fontsize=7.4); ax.xaxis.grid(True, color=GRID, linewidth=0.5); ax.set_axisbelow(True)
fig.tight_layout(rect=(0, 0.04, 1, 1)); save(fig, 'Fig3_external_testing_and_datasets')

# ---- Fig. 4 vulnerability inventory
NAMES = {'L1': 'L1 Patient overlap, training/test', 'L2': 'L2 Pre-split preprocessing or sample leakage', 'L3': 'L3 Test-set-informed tuning or selection',
         'L4': 'L4 Pretraining–test data overlap', 'O1': 'O1 No independent held-out test set', 'O2': 'O2 Fewer than 30 test patients',
         'O3': 'O3 Frame- or segment-level estimation', 'O4': 'O4 Manual selection of frames/samples', 'O5': 'O5 Best-candidate selection',
         'O6': 'O6 Sole reliance on public data', 'O7': 'O7 Reference IRR not reported or <0.70'}
CAT = [('present', '#08306b', 'Present'), ('not stated', '#9ecae1', 'Not stated'), ('varies', '#bdbdbd', 'Varies by test context or qualified'), ('absent', '#deebf7', 'Absent')]
def counts(df, codes): return {c: {k: int((df[df.indicator == c].cat == k).sum()) for k, _, _ in CAT} | {'n': int((df.indicator == c).sum())} for c in codes}
A4 = counts(nonT5, list(NAMES)); B4 = counts(T5v, ['L1', 'O1', 'O5'])
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.9), gridspec_kw={'width_ratios': [3, 1.25]})
def stacked(ax, data, codes, title, labels):
    y = np.arange(len(codes))[::-1]; left = np.zeros(len(codes))
    for key, col, lab in CAT:
        c_ = np.array([data[c][key] for c in codes]); p_ = 100 * c_ / np.array([data[c]['n'] for c in codes])
        ax.barh(y, p_, left=left, color=col, edgecolor='white', linewidth=1, height=0.72, label=lab)
        for yi, l, p, n_ in zip(y, left, p_, c_):
            if p >= 7: ax.text(l + p / 2, yi, str(int(n_)), ha='center', va='center', fontsize=6, color='white' if col == '#08306b' else INK)
        left += p_
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=6.6); ax.set_xlim(0, 100); ax.set_xlabel('% of assessed studies')
    ax.set_title(title, loc='left', fontsize=7.4); ax.xaxis.grid(True, color=GRID, linewidth=0.5); ax.set_axisbelow(True)
stacked(axes[0], A4, list(NAMES), f'a  Studies outside T5 at extraction: full inventory (n = {n_non})', list(NAMES.values()))
stacked(axes[1], B4, ['L1', 'O1', 'O5'], f'b  T5 (able to self-report):\n    abbreviated (n = {n_t5})', ['L1', 'O1', 'O5'])
axes[0].legend(loc='upper center', bbox_to_anchor=(0.62, -0.13), ncol=4, fontsize=6.4)
fig.tight_layout(); save(fig, 'Fig4_vulnerability_inventory')

# ---- Fig. 5 and Supplementary Fig. S3: AUROC by stratum and reference standard, one result per independent cohort
LVL_COL = {1: '#c6dbef', 2: '#6baed6', 3: '#2171b5', 4: '#08306b'}; LVL_MK = {1: 'o', 2: 'o', 3: 's', 4: 'D'}
LVL_LABEL = {1: 'Level 1: no patient-level split / not stated', 2: 'Level 2: patient-grouped CV or hold-out', 3: 'Level 3: independent test set, same site', 4: 'Level 4: external test'}
TASKL = {'T1': 'T1 Cognitive or communication impairment', 'T2': 'T2 Critically ill, unable to self-report', 'T3': 'T3 Nociception under anaesthesia',
         'T4': 'T4 Neonates, infants and young children', 'T5': 'T5 Able to self-report', 'MIX': 'Mixed populations', 'NRSR': 'Self-report ability not reported',
         'U': 'Population not attributable (U)'}
CODE = {'Self-report': 'SELF', 'PSPI / FACS (facial-action proxy)': 'PSPI', 'Neonatal/paediatric observational scale': 'OBS_NEO', 'Adult observational scale': 'OBS_ADULT',
        'Expert/observer rating': 'EXPERT', 'Painful procedure (event)': 'EVENT', 'Noxious stimulus under anaesthesia': 'NOCI', 'Record-derived label': 'EHR',
        'Reference unresolved': 'UNRESOLVED', 'NRS, respondent unclear': 'NRS_RESPONDENT_UNCLEAR', 'Mixed reference': 'MIXED',
        'Movement after a noxious stimulus under anaesthesia': 'NOCI_MOVEMENT'}   # row order within a stratum: studies, then reference code
assert set(D.reference_standard) <= set(CODE), set(D.reference_standard) - set(CODE)
cellv = collections.defaultdict(list)
for _, r in D.iterrows(): cellv[(r.stratum, r.reference_standard)].append(r)
ncl = lambda k: len({r.cluster_id for r in cellv[k]})
def auroc_fig(min_cl, name):
    rows = []
    for t in ['T1', 'T2', 'T3', 'T4', 'T5', 'MIX', 'NRSR', 'U']:
        cs = sorted({c for (tt, c) in cellv if tt == t and ncl((tt, c)) >= min_cl}, key=lambda c: (-len({r.record_id for r in cellv[(t, c)]}), CODE[c]))
        if cs: rows.append(('H', t, None)); rows += [('R', t, c) for c in cs]
    n = len(rows); fh = 0.27 * n + 1.35
    fig, ax = plt.subplots(figsize=(7.2, fh)); rng = np.random.default_rng(3); yp = {r: n - 1 - i for i, r in enumerate(rows)}
    for kind, t, c in rows:
        yy = yp[(kind, t, c)]
        if kind == 'H': ax.text(0.448, yy, TASKL[t], ha='right', va='center', fontsize=7.2, fontweight='bold', color=INK); continue
        d = cellv[(t, c)]; vv = [r.auroc for r in d]; nc = ncl((t, c))
        for r in d:
            L = int(r.validation_level); mk = r.record_id in PRODUCT_STUDY
            ax.scatter([r.auroc], [yy + rng.uniform(-0.17, 0.17)], s=26, marker=LVL_MK[L], facecolor=LVL_COL[L], edgecolor=INK if mk else 'white', linewidth=1.0 if mk else 0.6, zorder=3)
        if nc >= 3:
            md = st.median(vv); ax.plot([md, md], [yy - 0.36, yy + 0.36], color=INK, linewidth=1.4, zorder=4); txt = f'{nc}   {md:.2f} ({min(vv):.2f}–{max(vv):.2f})'
        else: txt = f'{nc}   ' + ', '.join(f'{x:.2f}' for x in sorted(vv))
        ax.text(0.448, yy, c, ha='right', va='center', fontsize=6.8, color=INK); ax.text(1.035, yy, txt, ha='left', va='center', fontsize=6.4, color=INK)
    ax.text(1.035, n - 0.35, 'Independent cohorts\nmedian (range) or values', ha='left', va='bottom', fontsize=6.0, color=MUTED, linespacing=1.2)
    for kind, t, c in rows:
        if kind == 'H' and yp[(kind, t, c)] != n - 1: ax.axhline(yp[(kind, t, c)] + 0.5, color=GRID, linewidth=0.6, zorder=1)
    ax.axvline(0.5, color='#bdbdbd', linewidth=0.7, linestyle=(0, (3, 2)), zorder=1)
    ax.set_xlim(0.45, 1.03); ax.set_ylim(-0.6, n - 0.35 + 0.9); ax.set_yticks([]); ax.spines['left'].set_visible(False)
    ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0]); ax.xaxis.grid(True, color=GRID, linewidth=0.5); ax.set_axisbelow(True)
    ax.set_xlabel('Reported AUROC (one result per independent cohort)', fontsize=7.2)
    h = [Line2D([0], [0], marker=LVL_MK[L], color='none', markerfacecolor=LVL_COL[L], markeredgecolor='white', markersize=6, label=LVL_LABEL[L]) for L in [1, 2, 3, 4]]
    h += [Line2D([0], [0], marker='D', color='none', markerfacecolor=LVL_COL[4], markeredgecolor=INK, markeredgewidth=1.0, markersize=6, label='Black outline: existing product family (NOL, qNOX, PainChek/ePAT)'),
          Line2D([0], [0], color=INK, linewidth=1.4, label='Median within one reference standard (≥3 independent cohorts)')]
    fig.legend(handles=h, loc='lower left', bbox_to_anchor=(0.03, 0.005), ncol=2, fontsize=6.2, handletextpad=0.4, columnspacing=1.4)
    fig.subplots_adjust(left=0.37, right=0.71, top=1 - 0.12 / fh, bottom=1.05 / fh); save(fig, name)
auroc_fig(3, 'Fig5_AUROC_by_stratum_and_reference'); auroc_fig(1, 'SuppFigS3_AUROC_all_stratum_reference_cells')

# ---- Supplementary Fig. S1: from included studies to the analysis input
EXCL = [('value not uniquely determinable', 97, 29), ('thesis, preprint or peer review unconfirmed', 100, 47), ('subgroup or non-overall test context only', 212, 66),
        ('other ineligibility on source re-check', 2, 2), ('outside the review question', 1, 1)]   # from the extraction records (not in Supplementary Data 1)
assert sum(e[1] for e in EXCL) == len(G) - len(el)
assert not (G.eligible_for_selection & G.duplicate_of.notna()).any()   # duplicate records are among the excluded results
fig, ax = plt.subplots(figsize=(7.2, 6.6)); ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis('off')
def box(x, y_, w_, h_, text, fc, ec, fs=6.9, ha='center'):
    ax.add_patch(FancyBboxPatch((x, y_), w_, h_, boxstyle='round,pad=0.3,rounding_size=1.0', fc=fc, ec=ec, lw=0.8))
    ax.text(x + w_ / 2 if ha == 'center' else x + 1.2, y_ + h_ / 2, text, ha=ha, va='center', fontsize=fs, color=INK, linespacing=1.35)
def arrow(x1, y1, x2, y2): ax.annotate('', xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle='-|>', lw=0.8, color=MUTED, shrinkA=0, shrinkB=0))
MX, MW, BH = 1, 45, 9.5
nsel_scalar = int((P.metric_family != 'TWO_BY_TWO').sum())
ndist = int(G.duplicate_of.isna().sum())
main = [(88, f'Included studies\n{N} studies, {ndist} distinct results\n({len(G)} result records)', True),
        (66, f'Studies with ≥1 eligible result\n{el.record_id.nunique()} studies, {len(el)} results', False),
        (44, f'One result per study per analysis group\n(fixed selection order)\n{wf.record_id.nunique()} studies, {len(wf)} results', False),
        (22, f'One result per independent cohort\nper analysis group\n{P.record_id.nunique()} studies, {len(P)} results', False),
        (1, f'Primary analysis input\n{P.record_id.nunique()} studies · {len(P)} results\n({nsel_scalar} scalar, {len(P) - nsel_scalar} two-by-two)\n'
            f'{P.cluster_id.nunique()} independent cohorts · {P.analysis_group.nunique()} analysis groups', True)]
for yb, txt, b in main: box(MX, yb, MW, BH, txt, '#deebf7' if b else '#f7fbff', '#2171b5')
cx = MX + MW / 2
for (y1, _, _), (y2, _, _) in zip(main[:-1], main[1:]): arrow(cx, y1, cx, y2 + BH)
SX, SW = 51, 48.5
side = [(81.0, 20, 'Excluded before result-level eligibility\n' f'• {N - G.record_id.nunique()} studies: no extractable performance result\n'
         'Results excluded (studies left with no result)\n' + '\n'.join(f'• {a}: {g} result{"s" if g > 1 else ""} ({f_})' for a, g, f_ in EXCL)
         + f'\n  (these include the {len(G) - ndist} duplicate records of other results)'),
        (59.75, 10, f'Not selected within study\n• {len(el) - len(wf)} alternative results for the same study and analysis group\n'
         f'• {el.record_id.nunique() - wf.record_id.nunique()} study whose only eligible result used a metric\n   not covered by any analysis group\n   (classification rate at the equal error rate)'),
        (37.75, 8, f'Displaced by an overlapping cohort in the same analysis group\n• {len(disp)} studies ({len(set(wf[wf.cluster_id == big_id].record_id) - set(P.record_id))} in the UNBC-McMaster cohort)\n'
         f"• by stratum of the displaced results: T5 {(dstr == 'T5').sum()}, T4 {(dstr == 'T4').sum()},\n   self-report not reported {(dstr == 'NRSR').sum()}")]
for yc, h_, txt in side: box(SX, yc - h_ / 2, SW, h_, txt, 'white', '#bdbdbd', fs=6.2, ha='left'); arrow(cx, yc, SX - 0.4, yc)
ax.text(SX, 17, f'The {N - P.record_id.nunique()} studies outside the primary input are not\nexcluded from the review: they remain in all study-level\nanalyses (strata, validation level, vulnerability\ninventory, dataset reuse).',
        fontsize=6.0, color=MUTED, ha='left', va='center', linespacing=1.3)
fig.tight_layout(); save(fig, 'SuppFigS1_flow_to_analysis_input')

# ---- Supplementary Fig. S2: T3 AUROC against standardised noxious stimulation
mem = P[P.analysis_group == POOL].sort_values('point_value', kind='stable')
SL = dict(zip(S.record_id, S.study_label))
def label(r):
    idx = 'NOL' if re.search(r'N[Oo]L', str(r.model)) else ('qNOX' if re.search(r'qNOX|Qnox', str(r.model)) else 'research model')
    cov = ' *' if pd.notna(r.source_reported_CI_low) and str(r.source_reported_CI_level) not in ('95', '0.95') else ''
    return f"{SL[r.record_id]} · {idx} · {str(r.estimation_unit).lower()} · L{int(r.validation_level)}{cov}"
fig, ax = plt.subplots(figsize=(7.2, 0.36 * len(mem) + 1.6)); labs = []
for k, (_, r) in enumerate(mem.iterrows()):
    y_ = len(mem) - k
    if r.interval_usable_as_reported and pd.notna(r.source_reported_CI_low) and pd.notna(r.source_reported_CI_high):
        ax.plot([float(r.source_reported_CI_low), float(r.source_reported_CI_high)], [y_, y_], color=INK, linewidth=1.0)
    ax.scatter([r.point_value], [y_], s=34, marker='s', facecolor='#E69F00' if r.variance_admissible_main else MUTED, edgecolor='white', zorder=3)
    labs.append((y_, label(r)))
e = ex1
ax.plot([e['pi_low'], e['pi_high']], [0, 0], color=MUTED, linewidth=0.8)
ax.plot([e['ci_low'], e['ci_high']], [0, 0], color=MUTED, linewidth=2.2)
ax.scatter([e['est']], [0], marker='D', s=40, facecolor='white', edgecolor=MUTED, linewidth=1.4, zorder=4)
labs.append((0, f"Random-effects synthesis, {e['k']} independent cohorts"))
ax.text(1.005, 0, f"{e['est']:.2f} (95% CI {e['ci_low']:.2f}–{e['ci_high']:.2f}; PI {e['pi_low']:.2f}–{e['pi_high']:.2f})", ha='left', va='center', fontsize=6.2, color=MUTED, transform=ax.get_yaxis_transform())
ax.axhline(0.55, color=GRID, linewidth=0.6)
ax.set_yticks([a for a, _ in labs]); ax.set_yticklabels([b for _, b in labs], fontsize=6.4); ax.tick_params(axis='y', length=0)
ax.set_xlim(0.0, 1.0); ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0]); ax.set_ylim(-0.7, len(mem) + 0.7); ax.axvline(0.5, color=GRID, linewidth=0.8)
ax.xaxis.grid(True, color=GRID, linewidth=0.5); ax.set_axisbelow(True); ax.set_xlabel('AUROC (point estimate; reported interval, 95% unless marked)')
if any(b.endswith(' *') for _, b in labs): fig.text(0.36, 0.015, '* coverage of the reported interval not stated', fontsize=6.0, color=MUTED, ha='left')
fig.subplots_adjust(left=0.36, right=0.72, top=0.97, bottom=0.14); save(fig, 'SuppFigS2_forest_T3_noxious_stimulus')

with open(os.path.join(OUT, 'python_counts_check.csv'), 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.writer(f); w.writerow(['reported_in', 'value', 'expected', 'reproduced', 'match']); w.writerows(CHECKS)
bad = [c for c in CHECKS if not c[4]]
print(f'All checks: {len(CHECKS)}; reproduced exactly: {len(CHECKS) - len(bad)}. Figures written to {OUT}')
sys.exit(1 if bad else 0)
