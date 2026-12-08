"""LFP power during AC optogenetic stimulation: blue (ChR2) vs red (control) light.
Example day 2021-10-22 (blue and red, 5 and 40 Hz, same placement and superficial fibre), plus summaries over every
penetration: power at the stimulation frequency and in standard bands, number of significantly modulated channels per
penetration, and the spatial profile around the light site.
Inputs: results/lfp_bandpower/ (lfp_bandpower_extract.py), raw .mat LFP, results/opto_log_curated.csv.
Channel test: Wilcoxon signed-rank across trains on log power (stim 200-700 ms vs baseline -600 to -100 ms), BH-FDR across the
penetration's channels (and bands). Blue vs red: Mann-Whitney on penetration values (per frequency), and a paired
within-day test (days with both colours at that frequency: mean blue minus mean red, Wilcoxon)."""
import numpy as np, pandas as pd, h5py, os, glob
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from matio import load_from_mat
from scipy.stats import wilcoxon, mannwhitneyu
from scipy.signal import fftconvolve
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'; DATA = H + '/2025_macaque_opto'
BANDS = ['theta', 'alpha', 'beta', 'low gamma', 'high gamma']
BAND_LAB = ['θ\n4–9', 'α\n8–13', 'β\n13–30', 'low γ\n30–60', 'high γ\n60–150']
COND_ORDER = ['blue 5 Hz', 'red 5 Hz', 'blue 40 Hz', 'red 40 Hz']
COND_COL = {'blue 5 Hz': '#1f3f8f', 'blue 40 Hz': '#5b9bd5', 'red 5 Hz': '#b2182b', 'red 40 Hz': '#f4a582'}
COLOR = {'blue': '#1f3f8f', 'red': '#c0392b'}
ROLE_LAB = {'laser': 'AC (stimulated probe)', 'recorded': 'Frontal (recorded probe)'}
EXAMPLE = {('blue', 5): 'troy-opto-2021-10-22a', ('red', 5): 'troy-opto-2021-10-22e',
           ('blue', 40): 'troy-opto-2021-10-22b', ('red', 40): 'troy-opto-2021-10-22f'}   # same day, placement, superficial fibre
sns.set_theme(style='ticks', context='paper', font_scale=1.1)

def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n); prev = 1.0
    for rank, i in reversed(list(enumerate(o, 1))): prev = min(prev, p[i] * n / rank); q[i] = prev
    return q
def wil(x, y):
    x, y = np.log10(x), np.log10(y)
    return wilcoxon(x, y).pvalue if np.any(x != y) else 1.0

# ---------------- channel-level statistics ----------------
log = pd.read_csv(RES + '/opto_log_curated.csv').set_index('session')
rows, psd_rows = [], []
for f in sorted(glob.glob(RES + '/lfp_bandpower/*.npz')):
    s = os.path.basename(f)[:-4]; z = np.load(f); L = log.loc[s]; lp = int(L.val_laser_probe); hz = int(z['f_stim'])
    light = L.val_light_site if str(L.val_laser_confidence).startswith('high') else np.nan
    for k in (1, 2):
        role = 'laser' if k == lp else 'recorded'; ok = z[f'p{k}_ok']
        for meas in ('total', 'induced'):
            feats = [('stim freq', z[f'p{k}_{meas}_fstim_base'], z[f'p{k}_{meas}_fstim_stim'])]
            feats += [(b, z[f'p{k}_{meas}_band_base'][..., j], z[f'p{k}_{meas}_band_stim'][..., j]) for j, b in enumerate(BANDS)]
            for feat, B, S in feats:
                for d in np.flatnonzero(ok):
                    rows.append(dict(session=s, date=L.date, color=L.laser_color, hz=hz, fibre=L.laser_depth, role=role, deriv=d + 1,
                                     dist_light=(d + 1.5 - light) if role == 'laser' else np.nan, measure=meas, feature=feat,
                                     db=10 * np.log10(S[:, d].mean() / B[:, d].mean()), p=wil(S[:, d], B[:, d]), n_trains=B.shape[0]))
            if meas == 'total':
                pb, ps = z[f'p{k}_total_psd_base'][ok], z[f'p{k}_total_psd_stim'][ok]
                psd_rows.append(dict(session=s, color=L.laser_color, hz=hz, role=role, freqs=z['freqs'],
                                     db=np.median(10 * np.log10(ps / pb), 0)))
C = pd.DataFrame(rows)
C['q'] = np.nan
for key, g in C.groupby(['session', 'role', 'measure', C.feature == 'stim freq']):
    C.loc[g.index, 'q'] = bh(g.p.values)                  # FDR over channels (stim freq) or channels x bands
C['sig'] = np.where(C.q < 0.05, np.sign(C.db), 0)
C['condition'] = C.color + ' ' + C.hz.astype(str) + ' Hz'
C.to_csv(RES + '/lfp_bluered_channel_stats.csv', index=False)
P = C.groupby(['session', 'date', 'color', 'hz', 'condition', 'role', 'measure', 'feature']).agg(
    db=('db', 'median'), n_up=('sig', lambda v: int(np.sum(v > 0))), n_down=('sig', lambda v: int(np.sum(v < 0))), n_ch=('db', 'size')).reset_index()
P['n_sig'] = P.n_up + P.n_down
P.to_csv(RES + '/lfp_bluered_penetration.csv', index=False)

# ---------------- blue vs red tests ----------------
T = []
for (role, meas, feat, hz), g in P.groupby(['role', 'measure', 'feature', 'hz']):
    b, r = g[g.color == 'blue'], g[g.color == 'red']
    row = dict(role=role, measure=meas, feature=feat, hz=hz, n_blue=len(b), n_red=len(r),
               blue_db=b.db.median(), red_db=r.db.median(), blue_nsig=b.n_sig.median(), red_nsig=r.n_sig.median(),
               blue_frac_pen_any=np.mean(b.n_sig > 0), red_frac_pen_any=np.mean(r.n_sig > 0))
    row['p_mw_db'] = mannwhitneyu(b.db, r.db).pvalue if len(r) >= 3 else np.nan
    row['p_mw_nsig'] = mannwhitneyu(b.n_sig, r.n_sig).pvalue if len(r) >= 3 else np.nan
    dd = g.groupby(['date', 'color']).db.mean().unstack()
    if {'blue', 'red'} <= set(dd.columns):
        diff = (dd.blue - dd.red).dropna(); row['n_days_paired'] = len(diff); row['paired_diff_db'] = diff.median()
        row['p_paired'] = wilcoxon(diff).pvalue if len(diff) >= 4 else np.nan
    T.append(row)
T = pd.DataFrame(T); T.to_csv(RES + '/lfp_bluered_tests.csv', index=False)
pd.set_option('display.width', 250)
print(T[T.feature.isin(['stim freq', 'theta', 'alpha'])].round(3).to_string(index=False))

# ---------------- figure ----------------
TF_F = np.arange(2, 61, 1.0); TF_WIN = (-500, 1500); TF_PAD = 1000
def morlet_power(x):                                       # x: (trials, samples) -> mean power (freqs, samples)
    out = []
    for f in TF_F:
        n = np.clip(f / 2, 3, 10); sd = n / (2 * np.pi * f); tt = np.arange(-4 * sd, 4 * sd, 1e-3)
        w = np.exp(2j * np.pi * f * tt) * np.exp(-tt ** 2 / (2 * sd ** 2)); w /= np.abs(w).sum()
        out.append((np.abs(fftconvolve(x, w[None], mode='same', axes=1)) ** 2).mean(0))
    return np.array(out)
def epochs(s, probe, deriv):
    f = f'{DATA}/{s}.mat'
    with h5py.File(f, 'r') as h: lfp = h['lfp'][()].T.astype(float)
    ch = np.arange(16) + 16 * (probe - 1); x = lfp[ch[deriv]] - lfp[ch[deriv - 1]]
    on = load_from_mat(f, variable_names=['opto_event'])['opto_event']['laserOnset_ms'].to_numpy(float); on = on[np.isfinite(on)]
    w0, w1 = TF_WIN[0] - TF_PAD, TF_WIN[1] + TF_PAD; on = on[(on + w0 >= 0) & (on + w1 <= x.size)]
    return np.stack([x[int(round(o)) + w0:int(round(o)) + w1] for o in on])
L_ex = log.loc[EXAMPLE[('blue', 5)]]; lp_ex = int(L_ex.val_laser_probe)
ac_d = int(np.floor(log.loc[EXAMPLE[('blue', 40)]].val_light_site))
ex_fr = C[(C.session.isin([EXAMPLE[('blue', 5)], EXAMPLE[('blue', 40)]])) & (C.role == 'recorded') & (C.measure == 'total') & (C.feature == 'stim freq')]
fr_d = int(ex_fr.groupby('deriv').db.mean().idxmax())
t_full = np.arange(TF_WIN[0] - TF_PAD, TF_WIN[1] + TF_PAD); keep = (t_full >= TF_WIN[0]) & (t_full < TF_WIN[1]); tk = t_full[keep]
fig = plt.figure(figsize=(21, 12.5))
outer = fig.add_gridspec(2, 1, hspace=0.32, left=0.05, right=0.99)
for ri, (role, probe, deriv) in enumerate([('laser', lp_ex, ac_d), ('recorded', 3 - lp_ex, fr_d)]):
    g = outer[ri].subgridspec(2, 5, width_ratios=[1.25, 1.25, 1.0, 1.0, 1.15], height_ratios=[0.8, 1.2], wspace=0.5, hspace=0.45)
    reg = 'AC' if role == 'laser' else 'Frontal'
    vmax = 12 if role == 'laser' else 3
    for ci, hz in enumerate((5, 40)):
        aL = fig.add_subplot(g[0, ci]); tfs = {}
        for col in ('blue', 'red'):
            X = epochs(EXAMPLE[(col, hz)], probe, deriv); m = X.mean(0)[keep]
            aL.plot(tk, m - m[(tk < 0)].mean(), color=COLOR[col], lw=1.0 if col == 'blue' else 1.3, alpha=0.95, label=f'{col} (n = {len(X)})')
            Pw = morlet_power(X)[:, keep]; tfs[col] = 10 * np.log10(Pw / Pw[:, (tk >= -500) & (tk < -100)].mean(1, keepdims=True))
        aL.axvspan(0, 1000, color='0.92', zorder=-1); aL.set_xlim(*TF_WIN); sns.despine(ax=aL)
        aL.set_title(f'{chr(65 + ri * 5 + ci)}  {reg}, {hz} Hz: mean LFP (sites {deriv}–{deriv + 1})', loc='left', fontsize=10.5, fontweight='bold')
        aL.set_ylabel('µV'); aL.legend(fontsize=8, frameon=False, loc='upper right', ncol=2)
        sub = g[1, ci].subgridspec(2, 1, hspace=0.12)
        for k, col in enumerate(('blue', 'red')):
            a = fig.add_subplot(sub[k]); cm = 'Blues' if col == 'blue' else 'Reds'
            im = a.pcolormesh(tk[::5], TF_F, np.clip(tfs[col][:, ::5], 0, None), cmap=cm, vmin=0, vmax=vmax, shading='auto', rasterized=True)
            a.axvline(0, color='k', lw=0.7); a.axvline(1000, color='k', lw=0.7, ls='--'); a.set_ylabel('Hz'); a.set_yticks([10, 30, 50])
            a.text(0.01, 0.92, col, transform=a.transAxes, fontsize=9, color=COLOR[col], va='top', fontweight='bold',
                   bbox=dict(fc='white', ec='none', alpha=0.7, pad=1))
            if k == 0: a.set_xticklabels([])
            else: a.set_xlabel('ms from train onset')
            if ci == 1: fig.colorbar(im, ax=a, fraction=0.05, pad=0.02, label='dB ↑')
    # C: group spectrum (stim vs baseline), penetration medians
    a = fig.add_subplot(g[:, 2])
    for cond in COND_ORDER:
        col, hz = cond.split()[0], int(cond.split()[1])
        ss = [r for r in psd_rows if r['role'] == role and r['color'] == col and r['hz'] == hz]
        if not ss: continue
        Y = np.array([r['db'] for r in ss]); fq = ss[0]['freqs']; mfq = fq <= 60
        mu, se = Y.mean(0)[mfq], Y.std(0)[mfq] / np.sqrt(len(Y))
        a.plot(fq[mfq], mu, color=COND_COL[cond], lw=1.6, label=f'{cond} (n = {len(Y)})'); a.fill_between(fq[mfq], mu - se, mu + se, color=COND_COL[cond], alpha=0.2, lw=0)
    a.axhline(0, color='0.5', lw=0.7); a.set(xlabel='Hz', ylabel='power change (dB, stim vs baseline)', xlim=(1, 60)); sns.despine(ax=a)
    a.set_title(f'{chr(67 + ri * 5)}  {reg}: spectrum, all penetrations', loc='left', fontsize=10.5, fontweight='bold'); a.legend(fontsize=8, frameon=False)
    # D: number of significant channels per penetration, stim-frequency power
    a = fig.add_subplot(g[:, 3]); d = P[(P.role == role) & (P.measure == 'total') & (P.feature == 'stim freq')].copy()
    sns.boxplot(data=d, x='condition', y='n_sig', order=COND_ORDER, palette=COND_COL, showfliers=False, boxprops=dict(alpha=0.35), linewidth=0.8, ax=a)
    sns.stripplot(data=d, x='condition', y='n_sig', order=COND_ORDER, palette=COND_COL, size=3.2, jitter=0.25, ax=a)
    a.set(ylim=(-0.5, 15.5), xlabel='', ylabel='channels modulated (of 15, FDR q < .05)'); a.tick_params(axis='x', labelrotation=30); sns.despine(ax=a)
    for x0, hz in [(0.5, 5), (2.5, 40)]:
        r_ = T[(T.role == role) & (T.measure == 'total') & (T.feature == 'stim freq') & (T.hz == hz)]
        if len(r_):
            p_ = r_.p_mw_nsig.iat[0]; a.text(x0, 15.2, f'p = {p_:.2g}' if p_ >= 0.001 else 'p < .001', ha='center', fontsize=8.5)
    a.set_title(f'{chr(68 + ri * 5)}  Channels with a stim-frequency\n    power change, per penetration', loc='left', fontsize=10.5, fontweight='bold')
    # E: AC spatial profile around the light site / frontal band summary (induced)
    a = fig.add_subplot(g[:, 4])
    if role == 'laser':
        d = C[(C.role == 'laser') & (C.measure == 'total') & (C.feature == 'stim freq') & C.dist_light.notna()].copy()
        d['dist'] = (d.dist_light * 0.15).round(2)
        for cond in COND_ORDER:
            m = d[d.condition == cond].groupby('dist').db.agg(['median', 'size']); m = m[m['size'] >= 3]
            if len(m): a.plot(m['median'], m.index, color=COND_COL[cond], lw=1.6, marker='o', ms=3, label=cond)
        a.axhline(0, color='k', lw=0.6, ls=':'); a.axvline(0, color='0.5', lw=0.7); a.invert_yaxis()
        a.set(xlabel='stim-frequency power change (dB, median)', ylabel='distance from light site (mm; + = deeper)')
        a.set_title('E  Spatial profile around the light\n    site (high-confidence sessions)', loc='left', fontsize=10.5, fontweight='bold')
        a.legend(fontsize=8, frameon=False, loc='lower right')
    else:
        d = P[(P.role == role) & (P.measure == 'induced') & (P.feature.isin(BANDS))].copy()
        d['band'] = pd.Categorical(d.feature.map(dict(zip(BANDS, BAND_LAB))), BAND_LAB)
        d['light'] = d.color
        sns.pointplot(data=d, x='band', y='db', hue='condition', hue_order=COND_ORDER, palette=COND_COL, dodge=0.5, estimator=np.median,
                      errorbar=('ci', 95), markersize=3.5, linewidth=1.2, linestyle='none', ax=a)
        a.axhline(0, color='0.5', lw=0.7); a.set(xlabel='', ylabel='induced power change (dB, penetration median)'); a.legend(fontsize=7.5, frameon=False)
        a.set_title('J  Frontal band power (ERP removed),\n    median ± 95% CI', loc='left', fontsize=10.5, fontweight='bold'); sns.despine(ax=a)
    fig.text(0.01, [0.9, 0.45][ri], ROLE_LAB[role], fontsize=14, fontweight='bold', rotation=90, va='top')
fig.suptitle('LFP power during AC stimulation: blue (ChR2) vs red (control). Example: 2021-10-22, superficial fibre, same placement',
             fontsize=14, x=0.02, ha='left', y=0.98)
fig.savefig(RES + '/figures/lfp_power_blue_vs_red.png', dpi=200, bbox_inches='tight')
print('example derivations: AC', ac_d, 'frontal', fr_d)
