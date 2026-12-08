"""Simplest blue vs red comparison (closed-loop-project convention): power spectrum -> dB -> blue minus red -> t-test.
Pairs = red session matched to the blue session(s) of the same day, frequency and laser probe (same placement), same fibre
where available (blue sessions averaged in dB). Unit of the group test = matched pair (day). Spectra: stim window 200-700 ms
(multitaper, 1 Hz grid; results/lfp_bandpower/), median over the probe's good bipolar channels.
  simple:            dB(blue stim PSD) - dB(red stim PSD)
  baseline-corrected: [dB(stim) - dB(base)]_blue - [dB(stim) - dB(base)]_red
Group: one-sample t-test of the difference vs 0 per frequency bin (BH-FDR over 1-60 Hz), and at the stimulation frequency
(5 and 40 Hz pairs pooled). Channels: Welch t-test, blue vs red trains, log power at the stimulation frequency (baseline-corrected),
BH-FDR over the probe's channels -> number of channels with blue > red per pair."""
import numpy as np, pandas as pd, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from scipy.stats import ttest_1samp, ttest_ind
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'
ROLE_LAB = {'laser': 'AC (stimulated probe)', 'recorded': 'Frontal (recorded probe)'}
HZ_COL = {5: '#1f3f8f', 40: '#5b9bd5'}
sns.set_theme(style='ticks', context='paper', font_scale=1.15)
def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n); prev = 1.0
    for rank, i in reversed(list(enumerate(o, 1))): prev = min(prev, p[i] * n / rank); q[i] = prev
    return q
fib = lambda f: 'superficial' if ('loc1' in str(f) or 'superficial' in str(f)) and 'deep' not in str(f) else 'deep'
log = pd.read_csv(RES + '/opto_log_curated.csv')
S = log[(log.val_analysis_set == 'AC stim -> VLPFC record') & (log.session != 'troy-opto-2021-08-13d')].copy()
S = S[[os.path.exists(f'{RES}/lfp_bandpower/{s}.npz') for s in S.session]]
S['hz'] = S.laser_freq.str.extract(r'(\d+)')[0].astype(int); S['fibre'] = S.laser_depth.map(fib)
pairs = []
for r in S[S.laser_color == 'red'].itertuples():
    b = S[(S.laser_color == 'blue') & (S.date == r.date) & (S.hz == r.hz) & (S.val_laser_probe == r.val_laser_probe)]
    if (b.fibre == r.fibre).any(): b = b[b.fibre == r.fibre]
    if len(b): pairs.append(dict(date=r.date, hz=r.hz, red=r.session, blue=list(b.session), fibre_match=bool((b.fibre == r.fibre).all()), lp=int(r.val_laser_probe)))
print(len(pairs), 'pairs:', [(p['date'], p['hz'], len(p['blue']), p['fibre_match']) for p in pairs])
Z = {s: np.load(f'{RES}/lfp_bandpower/{s}.npz') for s in S.session}
F = Z[pairs[0]['red']]['freqs']; FM = (F >= 1) & (F <= 60)
rows, spec, chan = [], [], []
for pr in pairs:
    for role in ('laser', 'recorded'):
        k = pr['lp'] if role == 'laser' else 3 - pr['lp']
        ok = Z[pr['red']][f'p{k}_ok'] & np.all([Z[b][f'p{k}_ok'] for b in pr['blue']], 0)
        dB = lambda s, w: 10 * np.log10(Z[s][f'p{k}_total_psd_{w}'][ok])            # (channels, freqs)
        blue_st = np.mean([dB(b, 'stim') for b in pr['blue']], 0); blue_bc = np.mean([dB(b, 'stim') - dB(b, 'base') for b in pr['blue']], 0)
        red_st, red_bc = dB(pr['red'], 'stim'), dB(pr['red'], 'stim') - dB(pr['red'], 'base')
        simple, corr = np.median(blue_st - red_st, 0), np.median(blue_bc - red_bc, 0)
        fi = int(np.argmin(np.abs(F - pr['hz'])))
        spec.append(dict(pr, role=role, simple=simple, corr=corr))
        rows.append(dict(date=pr['date'], hz=pr['hz'], role=role, red=pr['red'], blue='+'.join(pr['blue']), fibre_match=pr['fibre_match'],
                         simple_fstim_db=simple[fi], corrected_fstim_db=corr[fi], n_ch=int(ok.sum())))
        # channel test at the stimulation frequency: per-train log power, baseline-corrected by the session's mean baseline
        tr = lambda s: np.log10(Z[s][f'p{k}_total_fstim_stim'][:, ok]) - np.log10(Z[s][f'p{k}_total_fstim_base'][:, ok]).mean(0)
        xb = np.concatenate([tr(b) for b in pr['blue']]); xr = tr(pr['red'])
        t, p = ttest_ind(xb, xr, axis=0, equal_var=False); q = bh(p)
        rows[-1].update(n_ch_blue_gt_red=int(np.sum((q < 0.05) & (t > 0))), n_ch_red_gt_blue=int(np.sum((q < 0.05) & (t < 0))))
R = pd.DataFrame(rows); R.to_csv(RES + '/lfp_blue_minus_red_pairs.csv', index=False)
T = []
for role in ('laser', 'recorded'):
    for hz in (5, 40, 'pooled'):
        d = R[(R.role == role) & ((R.hz == hz) if hz != 'pooled' else True)]
        for m in ('simple_fstim_db', 'corrected_fstim_db'):
            t = ttest_1samp(d[m], 0) if len(d) >= 3 else None
            T.append(dict(role=role, hz=hz, measure=m, n_pairs=len(d), mean_db=d[m].mean(), sd=d[m].std(),
                          t=t.statistic if t else np.nan, p=t.pvalue if t else np.nan,
                          median_ch_blue_gt_red=d.n_ch_blue_gt_red.median(), median_ch_red_gt_blue=d.n_ch_red_gt_blue.median()))
T = pd.DataFrame(T); T.to_csv(RES + '/lfp_blue_minus_red_tests.csv', index=False)
pd.set_option('display.width', 220); print(T.round(3).to_string(index=False))
print(R[['date', 'hz', 'role', 'fibre_match', 'simple_fstim_db', 'corrected_fstim_db', 'n_ch', 'n_ch_blue_gt_red', 'n_ch_red_gt_blue']].round(2).to_string(index=False))

# ---------------- figure ----------------
fig = plt.figure(figsize=(17, 9.5)); g = fig.add_gridspec(2, 4, width_ratios=[1.3, 1.3, 0.8, 0.8], wspace=0.38, hspace=0.42)
for ri, role in enumerate(('laser', 'recorded')):
    for ci, hz in enumerate((5, 40)):
        a = fig.add_subplot(g[ri, ci]); sp = [s for s in spec if s['role'] == role and s['hz'] == hz]
        for key, ls, lab in [('simple', '-', 'stim PSD, blue − red'), ('corr', '--', 'baseline-corrected, blue − red')]:
            Y = np.array([s[key][FM] for s in sp]); mu = Y.mean(0)
            a.plot(F[FM], mu, color=HZ_COL[hz], ls=ls, lw=1.6, label=f'{lab} (n = {len(Y)} pairs)')
            if key == 'simple':
                for y in Y: a.plot(F[FM], y, color=HZ_COL[hz], lw=0.5, alpha=0.3)
                if len(Y) >= 3:
                    q = bh(ttest_1samp(Y, 0, axis=0).pvalue); sig = q < 0.05
                    a.scatter(F[FM][sig], np.full(sig.sum(), mu.max() * 1.08 + 0.2), s=8, color='k', marker='s')
                    if not sig.any(): a.text(0.98, 0.62, 'no bins survive FDR', transform=a.transAxes, ha='right', fontsize=8.5, color='0.35')
                else: a.text(0.98, 0.62, 'n < 3: no test', transform=a.transAxes, ha='right', fontsize=8.5, color='0.35')
        a.axhline(0, color='0.5', lw=0.7); a.axvline(hz, color='0.7', lw=0.8, ls=':')
        a.set(xlim=(1, 60), xlabel='Hz', ylabel='dB difference (blue − red)')
        a.set_title(f"{'ABCD'[ri * 2 + ci]}  {ROLE_LAB[role]}, {hz} Hz", loc='left', fontweight='bold', fontsize=11)
        a.legend(fontsize=8, frameon=False, loc='upper right'); sns.despine(ax=a)
    # stim-frequency difference per pair
    a = fig.add_subplot(g[ri, 2]); d = R[R.role == role]
    sns.stripplot(data=d, x='hz', y='simple_fstim_db', hue='hz', palette=HZ_COL, size=7, jitter=0.12, legend=False, ax=a)
    a.axhline(0, color='0.5', lw=0.7); a.set(xlabel='stimulation frequency (Hz)', ylabel='dB at stim frequency (blue − red)')
    tp = T[(T.role == role) & (T.hz == 'pooled') & (T.measure == 'simple_fstim_db')].iloc[0]
    a.set_title(f"{'EF'[ri]}  At the stim frequency\n    pooled t({int(tp.n_pairs) - 1}) = {tp.t:.2f}, p = {tp.p:.2g}", loc='left', fontweight='bold', fontsize=11); sns.despine(ax=a)
    # channels per pair
    a = fig.add_subplot(g[ri, 3])
    dd = d.melt(id_vars=['hz', 'date'], value_vars=['n_ch_blue_gt_red', 'n_ch_red_gt_blue'], var_name='dir', value_name='n')
    dd['dir'] = dd['dir'].map({'n_ch_blue_gt_red': 'blue > red', 'n_ch_red_gt_blue': 'red > blue'})
    sns.stripplot(data=dd, x='dir', y='n', hue='hz', palette=HZ_COL, size=7, jitter=0.15, dodge=True, ax=a)
    a.set(ylim=(-0.5, 15.5), xlabel='', ylabel='channels (of ≤ 15, FDR q < .05)'); a.legend(title='Hz', fontsize=8, frameon=False)
    a.set_title(f"{'GH'[ri]}  Channels differing at the\n    stim frequency, per pair", loc='left', fontweight='bold', fontsize=11); sns.despine(ax=a)
fig.suptitle('Blue minus red LFP power (dB), matched same-day pairs; black squares: one-sample t-test vs 0, FDR q < .05 over 1–60 Hz',
             fontsize=13, x=0.02, ha='left')
fig.savefig(RES + '/figures/lfp_psd_blue_minus_red.png', dpi=200, bbox_inches='tight')
