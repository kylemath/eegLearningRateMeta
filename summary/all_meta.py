"""Exploratory meta-analysis across all 7 datasets (BCI + non-BCI tasks).
Predictor = each dataset's absolute session-1 frontal alpha (primary source), and a task-EEG variant."""
import sys, json
import numpy as np, pandas as pd
sys.path.insert(0, '/Users/kylemathewson/eegLearn/eeg_replication_helab_pooled/code')
from pool import meta

R = '/Users/kylemathewson/eegLearn/'
T = lambda d: pd.read_csv(f'{R}eeg_replication_{d}/results/subject_table.csv')
st = pd.read_csv(R + 'eeg_replication_stieger/results/subject_table_primary.csv')
# dataset: (table, primary absolute alpha column, task-EEG absolute alpha column, task family)
SPEC = {
    'Stieger': (st, 'frontal_alpha', 'frontal_alpha', 'BCI'),
    'Kim': (T('kim'), 'frontal_alpha', 'frontal_alpha_iti', 'BCI'),
    'Forenzo': (T('forenzo'), 'frontal_alpha', 'frontal_alpha', 'BCI'),
    'Wang': (T('wang'), 'frontal_alpha', 'frontal_alpha', 'BCI'),
    'COG-BCI (MATB)': (T('cogbci'), 'frontal_alpha', 'frontal_alpha_task', 'complex task'),
    'Surgical (FLS)': (T('surgical'), 'frontal_alpha_abs', 'frontal_alpha_abs', 'motor skill'),
    'Reaching (VML)': (T('reaching'), 'frontal_alpha', 'tb_frontal_alpha', 'motor skill'),
}
out = {}
for lab, k in [('primary_source', 1), ('task_eeg', 2)]:
    D = pd.concat([pd.DataFrame({'dataset': n, 'x': s[0][s[k]], 'y': s[0]['slope']}).dropna() for n, s in SPEC.items()])
    per, m = meta(D)
    per['family'] = [SPEC[n][3] for n in per.dataset]
    print(f'=== {lab} ==='); print(per.round(3).to_string(index=False)); print(json.dumps(m['random'], default=float),
                                                                             'I2=%.2f Q_p=%.2f' % (m['I2'], m['Q_p']))
    nb = D[D.dataset.isin([n for n, s in SPEC.items() if s[3] != 'BCI'])]
    _, mnb = meta(nb); print('non-BCI only:', json.dumps(mnb['random'], default=float))
    out[lab] = dict(per=per.to_dict('records'), meta=m, non_bci=mnb)
json.dump(out, open(R + 'summary/all_meta.json', 'w'), indent=1, default=float)
