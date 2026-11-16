"""Sensitivity analysis of the compensatory-reserve simulation (Review_model.py).

Re-implements the three parts of Review_model.py with every parameter exposed,
then varies them one at a time (OAT) around the baseline and jointly (global
random sampling). Writes tidy wide-format CSVs (for OriginPro) and summary.txt
to the folder of this script. Review_model.py itself is not modified.

Differences from Review_model.py, kept explicit:
  * side effects use the same logistic as the therapeutic effect (width w);
    Review_model.py uses a hard step (R < x), as described in the manuscript appendix.
    The baseline is reported with both forms (summary.txt) and they agree closely.
"""
import os, csv
import numpy as np

OUT = os.path.dirname(os.path.abspath(__file__))
DOSES = np.linspace(0, 150, 301)

# ---------------------------------------------------------------- Part A
BASE_A = dict(mu_pat=10.0, sd_pat=4.0, med1=60.0, sig=0.45, w=2.0,
              pi_other=0.35, comorbid=0.9, n=4000)
MED_OTHER = np.array([22, 30, 40, 60, 80, 110.])


def logistic(R, x, w):
    return 1 / (1 + np.exp(-(x - R) / w))


def run_A(p, seed=2026, step_se=False):
    rng = np.random.default_rng(seed)
    n = p['n']; med = np.r_[p['med1'], MED_OTHER]
    Rp = med * np.exp(p['sig'] * rng.standard_normal((n, 7)))
    Rh = med * np.exp(p['sig'] * rng.standard_normal((n, 7)))
    sym = rng.random(n) > p['pi_other']
    Rp[sym, 0] = np.abs(rng.normal(p['mu_pat'], p['sd_pat'], sym.sum()))
    Rp[:, 1:] *= p['comorbid']
    w = p['w']
    ther_sym = np.array([logistic(Rp[sym, 0], x, w).mean() for x in DOSES])
    ther_all = sym.mean() * ther_sym
    ther_h = np.array([logistic(Rh[:, 0], x, w).mean() for x in DOSES])
    if step_se:
        anyse = np.array([(Rp[:, 1:] < x).any(1).mean() for x in DOSES])
    else:  # P(at least one side effect) per patient, then averaged
        anyse = np.array([1 - np.prod(1 - logistic(Rp[:, 1:], x, w), 1).mean() for x in DOSES])

    def d50(c, ref=None):
        ref = c.max() if ref is None else ref
        i = np.argmax(c >= 0.5 * ref)
        return DOSES[i] if c.max() >= 0.5 * ref else np.nan
    ec_p, ec_h = d50(ther_sym), d50(ther_h)
    se50 = d50(anyse, 1.0)
    # benefit without any side effect, at the patients' EC90
    i90 = np.argmax(ther_sym >= 0.9 * ther_sym.max())
    return dict(ec50_pat=ec_p, ec50_healthy=ec_h, ratio=ec_h / ec_p,
                ceiling=ther_all.max(), se50=se50, window=se50 / ec_p,
                anyse_at_ec90=anyse[i90]), (ther_sym, ther_all, ther_h, anyse)


OAT_A = dict(mu_pat=[2, 5, 10, 20, 30, 40], med1=[30, 40, 60, 80, 100],
             sig=[0.15, 0.3, 0.45, 0.6, 0.8], w=[0.5, 1, 2, 5, 10, 20],
             pi_other=[0, 0.15, 0.35, 0.55, 0.75], comorbid=[1.0, 0.9, 0.7, 0.5])

# ---------------------------------------------------------------- Part B
BASE_B = dict(rho=0.5, noise=0.5, sigK=0.25, medK=65.0, sigr=0.35, sigP=0.4,
              medP=60.0, scale=1.5, noise_sd=20.0, te=50.0, horizon=10.0, n=20000)


def run_B(p, seed=7):
    r = np.random.default_rng(seed); n = p['n']
    rate = np.exp(p['sigr'] * r.standard_normal(n))
    K = p['medK'] * np.exp(p['sigK'] * r.standard_normal(n))
    Ton = K / rate; asym = Ton > p['te']
    Rchain = K - rate * p['te']
    Rp0 = p['medP'] * np.exp(p['sigP'] * r.standard_normal(n))
    Rprobe = p['rho'] * Rchain * p['scale'] + (1 - p['rho']) * Rp0 \
        + p['noise'] * p['noise_sd'] * r.standard_normal(n)
    y = (Ton <= p['te'] + p['horizon'])[asym]; s = -Rprobe[asym]
    if y.sum() == 0 or (~y).sum() == 0:
        return np.nan, np.nan
    o = np.argsort(s); rk = np.empty(len(s)); rk[o] = np.arange(1, len(s) + 1)
    n1 = y.sum(); n0 = len(y) - n1
    return (rk[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0), y.mean()


OAT_B = dict(sigK=[0.1, 0.15, 0.25, 0.4, 0.6], sigr=[0.15, 0.25, 0.35, 0.5, 0.7],
             sigP=[0.2, 0.3, 0.4, 0.6, 0.8], scale=[0.5, 1.0, 1.5, 2.0, 3.0],
             horizon=[2, 5, 10, 20, 30], te=[30, 40, 50, 60])
RHOS = [0, 0.25, 0.5, 0.75, 1.0]; NOISES = [0, 0.5, 1, 2]

# ---------------------------------------------------------------- Part C
T = np.linspace(0, 120, 6001)


def ssri_t50(f0, tau, d0=40., thr=5.):
    g = 1 - f0 * np.exp(-T / tau); e = np.clip((d0 * g - thr) / (d0 - thr), 0, 1)
    return T[np.argmax(e >= 0.5)]


def ket_course(days, tauP=4., tau_u=0.25, h_frac=0.3):
    dt = T[1] - T[0]; u = np.zeros_like(T); P = np.zeros_like(T)
    for d in days:
        u += np.where(T >= d, np.exp(-(T - d) / tau_u), 0)
    for i in range(1, len(T)):
        P[i] = P[i - 1] + dt * (6 * u[i - 1] - P[i - 1] / tauP)
    return P


def ket_duration(tauP, h_frac=0.3):
    P = ket_course([0], tauP); h = h_frac * P.max(); e = P / (P + h)
    after = (T > 1) & (e < 0.2)
    return T[np.argmax(after)] if after.any() else np.nan


# ---------------------------------------------------------------- helpers
def write_csv(name, header, rows):
    with open(os.path.join(OUT, name), 'w', newline='', encoding='utf-8') as f:
        wr = csv.writer(f); wr.writerow(header); wr.writerows(rows)


def corr(a, b):
    """Pearson r without BLAS (np.corrcoef crashes in this environment)."""
    a = np.asarray(a, float); b = np.asarray(b, float); k = np.isfinite(a) & np.isfinite(b)
    a = a[k] - a[k].mean(); b = b[k] - b[k].mean()
    return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))


def rank(a):
    return np.argsort(np.argsort(a)).astype(float)


def r3(v):
    return None if v is None else (round(float(v), 3) if np.isfinite(v) else '')


if __name__ == '__main__':
    L = []
    # ---------- A baseline + curves
    base, curves = run_A(BASE_A)
    base_step, _ = run_A(BASE_A, step_se=True)
    write_csv('A_baseline_curves.csv',
              ['dose_au', 'benefit_symptom_node_patients', 'benefit_all_patients',
               'effect_healthy', 'any_side_effect_patients'],
              [[r3(DOSES[i])] + [r3(c[i]) for c in curves] for i in range(len(DOSES))])
    L.append('PART A - cohort dose-response (baseline = Review_model.py)')
    L.append('  baseline, logistic side effects: ' + ', '.join(f'{k}={r3(v)}' for k, v in base.items()))
    L.append('  baseline, step side effects    : ' + ', '.join(f'{k}={r3(v)}' for k, v in base_step.items()))
    rows = []
    for par, vals in OAT_A.items():
        for v in vals:
            p = dict(BASE_A, **{par: v}); m, _ = run_A(p)
            rows.append([par, v] + [r3(m[k]) for k in base])
    write_csv('A_one_at_a_time.csv', ['parameter', 'value'] + list(base), rows)
    # global sample
    g = np.random.default_rng(11); G = []
    for i in range(400):
        p = dict(BASE_A, n=1500, mu_pat=g.uniform(2, 40), med1=g.uniform(30, 100),
                 sig=g.uniform(0.15, 0.8), w=g.uniform(0.5, 20),
                 pi_other=g.uniform(0, 0.75), comorbid=g.uniform(0.5, 1.0))
        m, _ = run_A(p, seed=1000 + i)
        G.append([r3(p[k]) for k in OAT_A] + [r3(m[k]) for k in base])
    write_csv('A_global_sample.csv', list(OAT_A) + list(base), G)
    Ga = np.array([[np.nan if x == '' else x for x in row] for row in G], float)
    ratio = Ga[:, len(OAT_A) + 2]; ceil = Ga[:, len(OAT_A) + 3]; pio = Ga[:, 4]
    win = Ga[:, len(OAT_A) + 5]; mu = Ga[:, 0]; med1 = Ga[:, 1]
    L.append(f'  global (n=400 parameter sets): EC50 ratio healthy/patient > 1 in {np.mean(ratio > 1):.0%}, '
             f'> 2 in {np.mean(ratio > 2):.0%}; median ratio {np.nanmedian(ratio):.2f}')
    L.append(f'    ratio > 1 whenever mu_pat < med1: {np.mean(ratio[mu < med1] > 1):.0%} of those sets; '
             f'when mu_pat >= med1: {np.mean(ratio[mu >= med1] > 1):.0%}')
    L.append(f'    ceiling vs (1 - pi_other): r = {corr(ceil, 1 - pio):.3f}; '
             f'max |ceiling - (1-pi_other)| = {np.nanmax(np.abs(ceil - (1 - pio))):.3f}')
    L.append(f'    therapeutic window se50/EC50_pat: median {np.nanmedian(win):.2f}, '
             f'< 1 (side effects before benefit) in {np.mean(win < 1):.0%}')
    # ---------- B
    grid = [[r3(run_B(dict(BASE_B, rho=rh, noise=nz))[0]) for rh in RHOS] for nz in NOISES]
    write_csv('B_auc_baseline_grid.csv', ['noise'] + [f'rho_{rh}' for rh in RHOS],
              [[nz] + row for nz, row in zip(NOISES, grid)])
    L.append('\nPART B - presymptomatic probe AUC')
    L.append('  baseline grid (rows noise 0,0.5,1,2; cols rho 0..1): ' + str(grid))
    rows = []
    for par, vals in OAT_B.items():
        for v in vals:
            for rh in RHOS:
                a, prev = run_B(dict(BASE_B, **{par: v}, rho=rh))
                rows.append([par, v, rh, r3(a), r3(prev)])
    write_csv('B_one_at_a_time.csv', ['parameter', 'value', 'rho', 'auc_noise0.5', 'onset_10y_fraction'], rows)
    Ra = np.array([[r[2], r[3]] for r in rows if r[3] != ''], float)
    L.append(f'  OAT: AUC at rho=0 range {Ra[Ra[:, 0] == 0, 1].min():.2f}-{Ra[Ra[:, 0] == 0, 1].max():.2f}; '
             f'at rho=0.5 {Ra[Ra[:, 0] == 0.5, 1].min():.2f}-{Ra[Ra[:, 0] == 0.5, 1].max():.2f}; '
             f'at rho=1 {Ra[Ra[:, 0] == 1, 1].min():.2f}-{Ra[Ra[:, 0] == 1, 1].max():.2f}')
    mono = 0; tot = 0
    for par, vals in OAT_B.items():
        for v in vals:
            seq = [r[3] for r in rows if r[0] == par and r[1] == v]
            if '' in seq: continue
            tot += 1; mono += all(np.diff(seq) >= -0.01)
    L.append(f'  AUC non-decreasing with coupling in {mono}/{tot} OAT settings')
    g = np.random.default_rng(12); GB = []
    for i in range(300):
        p = dict(BASE_B, n=8000, rho=g.uniform(0, 1), noise=g.uniform(0, 2), sigK=g.uniform(0.1, 0.6),
                 sigr=g.uniform(0.15, 0.7), sigP=g.uniform(0.2, 0.8), scale=g.uniform(0.5, 3),
                 horizon=g.uniform(2, 30))
        a, prev = run_B(p, seed=2000 + i)
        GB.append([r3(p[k]) for k in ['rho', 'noise', 'sigK', 'sigr', 'sigP', 'scale', 'horizon']] + [r3(a), r3(prev)])
    write_csv('B_global_sample.csv', ['rho', 'noise', 'sigK', 'sigr', 'sigP', 'scale', 'horizon', 'auc', 'onset_fraction'], GB)
    Gb = np.array([[np.nan if x == '' else x for x in r] for r in GB], float)
    ok = np.isfinite(Gb[:, 7])
    L.append(f'  global (n=300): Spearman corr of AUC with rho {corr(rank(Gb[ok,0]), rank(Gb[ok,7])):.2f}, '
             f'with noise {corr(rank(Gb[ok,1]), rank(Gb[ok,7])):.2f}; '
             f'AUC > 0.7 in {np.mean(Gb[ok,7] > 0.7):.0%} of sets, of which rho > 0.5 in {np.mean(Gb[ok][Gb[ok,7] > 0.7, 0] > 0.5):.0%}')
    # ---------- C
    taus = [7, 14, 21, 28, 42]; f0s = [0.3, 0.5, 0.6, 0.75, 0.9, 0.95]
    tab = [[r3(ssri_t50(f, tau)) for f in f0s] for tau in taus]
    write_csv('C_ssri_t50_days.csv', ['tau_days'] + [f'f0_{f}' for f in f0s], [[tau] + r for tau, r in zip(taus, tab)])
    L.append('\nPART C - time courses')
    L.append('  SSRI half-effect day (rows tau 7..42; cols f0 0.3..0.95): ' + str(tab))
    tps = [1, 2, 4, 8, 16]
    dur = [[tp, r3(ket_duration(tp))] for tp in tps]
    write_csv('C_ketamine_duration.csv', ['tauP_days', 'day_benefit_below_0.2'], dur)
    L.append('  ketamine single-dose benefit falls below 0.2 at day (tauP 1,2,4,8,16): ' + str([d[1] for d in dur]))
    open(os.path.join(OUT, 'summary.txt'), 'w', encoding='utf-8').write('\n'.join(L) + '\n')
    print('\n'.join(L))
