"""Export tidy wide-format CSVs for every data panel of the Lancet Psychiatry Personal View (v4)
so the figures can be redrawn in OriginPro.

Main Figure 1 = old Fig 2 (chain saturation)      -> exact piecewise values
Main Figure 2 = old Fig 4 (conceptual curves)     -> regenerated illustrative curves (original generator not in folder)
Figure S3     = old Fig 5 (cohort dose-response)  -> Review_model.py, Part A (seed 2026)
Figure S4     = old Fig 6 (time courses, probe)   -> Review_model.py, Parts B and C
Figure S5     = NEW, sensitivity analysis         -> Sensitivity_analysis/*.csv
Figures S1, S2 are box/node diagrams with no data.

Run with the md env:  python -I export_figure_data.py
"""
import os, sys, csv
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import Review_model as M  # runs the model once (same seeds as the manuscript)

SENS = os.path.join(ROOT, 'Sensitivity_analysis')


def cell(c, i):
    if i >= len(c):
        return ''
    v = c[i]
    if isinstance(v, str):
        return v
    v = float(v)
    return '' if not np.isfinite(v) else round(v, 5)


def write(name, header, cols):
    n = max(len(c) for c in cols)
    with open(os.path.join(HERE, name), 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(header)
        for i in range(n):
            w.writerow([cell(c, i) for c in cols])


# ---------------------------------------------------------------- Main Figure 1 (old Fig 2)
nodes = ['A', 'B', 'C', 'Residual']
cap = [0, 50, 40, 0]
for tag, load in (('A', [30, 30, 0, 0]), ('B', [70, 50, 20, 0]), ('C', [100, 50, 40, 10])):
    one = lambda j: ['' if i != j else load[j] for i in range(4)]   # one column per node so each gets its own color
    write(f'Fig1{tag}_bars.csv', ['node', 'capacity_of_node', 'A_primary_deficit', 'B_compensatory_load',
                                  'C_compensatory_load', 'residual_uncompensated'], [nodes, cap, one(0), one(1), one(2), one(3)])
if os.path.exists(os.path.join(HERE, 'Fig1_ABC_bars.csv')):
    os.remove(os.path.join(HERE, 'Fig1_ABC_bars.csv'))
x = np.arange(0, 110.01, 0.5)
write('Fig1D_saturation_lines.csv',
      ['severity_au', 'A_primary_deficit', 'B_compensation', 'C_compensation', 'uncompensated_symptoms'],
      [x, x, np.minimum(x, 50), np.clip(x - 50, 0, 40), np.maximum(x - 90, 0)])
# markers: panels A, B, C at severity 30, 70, 100; B saturates at 50; C saturates (symptom onset) at 90

# ---------------------------------------------------------------- Main Figure 2 (old Fig 4) - illustrative
def pulse(t, t0, amp, rise, decay):
    s = np.clip(t - t0, 0, None)
    y = (1 - np.exp(-s / rise)) * np.exp(-s / decay)
    return amp * y / y.max()

t = np.arange(0, 100.01, 0.1)
blue = pulse(t, 8, -0.75, 0.8, 5) + pulse(t, 33, 0.7, 0.8, 5)
uncomp = pulse(t, 60, -2.1, 1.5, 12)
comp = np.where(t < 60, np.nan, 0.0)
m = t >= 60
comp[m] = np.maximum(uncomp[m], -1.2 + 0.006 * (t[m] - 62).clip(0)) * (t[m] < 77) \
    + pulse(t, 60, -1.3, 0.3, 4)[m] * (t[m] >= 77) * 0
# termination: from t=77 the compensated response returns to rest with tau 2
tm = t >= 77
comp[tm] = comp[np.argmin(abs(t - 76.9))] * np.exp(-(t[tm] - 77) / 2.0)
blue_plot = np.where(t < 60, blue, 0.0)
write('Fig2A_physiological_range.csv',
      ['time_au', 'normal_events_loss_goodnews', 'large_stressor_with_compensation',
       'large_stressor_without_compensation', 'range_low', 'range_high'],
      [t, blue_plot, np.where(t >= 60, comp, np.nan), np.where(t >= 60, uncomp, np.nan),
       np.full_like(t, -1.0), np.full_like(t, 1.0)])
# event arrows: loss t=8, good news t=33, large stressor t=60

p = np.arange(0, 10.001, 0.05)
write('Fig2B_three_classes.csv',
      ['perturbation_au', 'compensatory_effort', 'uncompensated_change', 'capacity_K'],
      [p, np.clip((p - 3) / 4, 0, 1), np.maximum(p - 7, 0) * 0.25, np.ones_like(p)])
# zones: within range 0-3, compensated 3-7, reserve exhausted 7-10

write('Fig2C_failure_to_terminate.csv',
      ['time_au', 'healthy_limited_terminated', 'impaired_termination', 'range_low', 'range_high'],
      [t, pulse(t, 10, -1.3, 1.0, 6), pulse(t, 10, -2.0, 1.5, 45), np.full_like(t, -1.0), np.full_like(t, 1.0)])
# event arrow: loss / stressor at t=10

r = np.random.default_rng(11)
days = np.arange(0, 60.001, 0.05)
k = np.exp(-0.5 * (np.arange(-60, 61) / 15.0) ** 2); k /= k.sum()   # gaussian, sigma = 0.75 day
noise = np.convolve(r.standard_normal(len(days) + 120), k, mode='valid')[:len(days)]
noise = noise / noise.std() * 0.7
R = -0.6 + noise
R += pulse(days, 8, 1.6, 0.2, 2.0)                      # positive event (reward)
R += np.where((days >= 16) & (days < 20), 1.6, 0)       # sleep deprivation: transient relief
R += np.where((days >= 20) & (days < 22), -0.9, 0)      # relapse after recovery sleep
R += np.where(days >= 30, 1.3 * (1 - np.exp(-(days - 30) / 3)), 0)  # treatment raises reserve
R += pulse(days, 50, -2.4, 0.3, 1.2)                    # stressor while on treatment
write('Fig2D_good_bad_days.csv',
      ['time_days', 'reserve_R', 'symptom_threshold', 'on_treatment'],
      [days, R, np.zeros_like(days), (days >= 30).astype(int)])

# ---------------------------------------------------------------- Figure S3 (old Fig 5)
A = M.A
write('FigS3A_spare_capacity_bars.csv',
      ['circuit', 'spare_capacity_au', 'low_dose', 'high_dose'],
      [[f'Circuit {i}' for i in range(7, 1, -1)] + ['Circuit 1 (symptom-expressing)'],
       [95, 72, 55, 38, 27, 18, 3], [12], [35]])   # bottom-to-top order, so Circuit 1 is drawn at the top
write('FigS3B_dose_response.csv',
      ['dose_au', 'benefit_symptom_node_patients_pct', 'benefit_all_patients_pct', 'same_circuit_healthy_pct',
       'side_effect_circuit2_pct', 'side_effect_circuit3_pct', 'side_effect_circuit4_pct'],
      [A['x'], 100 * A['ther_pat_sym'], 100 * A['ther_pat_all'], 100 * A['ther_healthy'],
       100 * A['se_pat'][0], 100 * A['se_pat'][1], 100 * A['se_pat'][2]])

# ---------------------------------------------------------------- Figure S4 (old Fig 6)
C = M.C
write('FigS4A_ssri_time_course.csv',
      ['day', 'therapeutic_effect', 'with_feedback_blockade', 'side_effect_adapts', 'side_effect_persists'],
      [C['t'], C['ssri'], C['ssri_pind'], C['se_transient'], C['se_persist']])
k = C['t'] <= 21.0001
write('FigS4B_ketamine.csv',
      ['day_after_first_dose', 'single_dose', 'repeated_doses_d0_2_4_7_9_11'],
      [C['t'][k], C['ket_single'][k], C['ket_repeated'][k]])
fpr = np.linspace(0, 1, 201)
cols = [fpr]
for rh in (0, 0.5, 1.0):
    fp, tp = M.B['roc'][rh]
    fp = np.concatenate([[0], fp]); tp = np.concatenate([[0], tp])
    cols.append(np.interp(fpr, fp, tp))
write('FigS4C_ROC.csv', ['false_positive_rate', 'TPR_coupling_0', 'TPR_coupling_0.5', 'TPR_coupling_1.0'], cols)
write('FigS4D_AUC_vs_coupling.csv',
      ['coupling_rho'] + [f'AUC_noise_{n}' for n in M.B['noises']],
      [M.B['rhos']] + [M.B['auc'][i] for i in range(len(M.B['noises']))])

# ---------------------------------------------------------------- Figure S5 (NEW, sensitivity analysis)
def read(name):
    with open(os.path.join(SENS, name), encoding='utf-8') as f:
        rows = list(csv.reader(f))
    return rows[0], rows[1:]

h, rows = read('A_global_sample.csv')
g = {k: np.array([float(r[i]) for r in rows]) for i, k in enumerate(h)}
write('FigS5A_EC50_ratio_global.csv', ['set', 'EC50_ratio_healthy_over_patient', 'log10_ratio'],
      [np.arange(1, len(rows) + 1), g['ratio'], np.log10(g['ratio'])])
write('FigS5B_ceiling_vs_input.csv', ['one_minus_pi_other', 'response_ceiling'], [1 - g['pi_other'], g['ceiling']])
write('FigS5C_therapeutic_window.csv', ['set', 'window_se50_over_EC50', 'log10_window'],
      [np.arange(1, len(rows) + 1), g['window'], np.log10(np.where(g['window'] > 0, g['window'], np.nan))])
h, rows = read('B_global_sample.csv')
b = {k: np.array([float(r[i]) for r in rows]) for i, k in enumerate(h)}
write('FigS5D_probe_AUC_global.csv', ['coupling_rho', 'measurement_noise', 'AUC'], [b['rho'], b['noise'], b['auc']])
h, rows = read('C_ssri_t50_days.csv')
write('FigS5E_ssri_t50_grid.csv', h, [[r[i] for r in rows] for i in range(len(h))])
h, rows = read('C_ketamine_duration.csv')
write('FigS5F_ketamine_duration.csv', h, [[r[i] for r in rows] for i in range(len(h))])
print('done:', sorted(f for f in os.listdir(HERE) if f.endswith('.csv')))

# histogram counts (Origin 9 histogram plots are not reliably scriptable)
def hist(name, label, v, edges):
    v = v[np.isfinite(v)]
    cnt, e = np.histogram(v, bins=edges)
    write(name, [f'{label}_bin_center', 'count'], [(e[:-1] + e[1:]) / 2, cnt])

hist('FigS5A_hist.csv', 'log10_EC50_ratio', np.log10(g['ratio']), np.arange(-1.0, 1.81, 0.1))
w = g['window']
hist('FigS5C_hist.csv', 'log10_window', np.log10(w[w > 0]), np.arange(-2.0, 1.21, 0.1))
print('window = 0 in', int((w == 0).sum()), 'sets (not in histogram)')
