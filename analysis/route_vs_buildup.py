"""(1) Is there any early (5-30 ms) frontal response to AC stimulation? (2) Tests separating a fixed multi-step route
from a slow build-up (frontal recruited once enough AC activity has accumulated).
Blue and red AC-stim sessions with MUA (results/mua_chunked/) and LFP (.mat).
(1) Early window 5-30 ms vs late window 50-200 ms after train onset, frontal probe, every session:
    MUA = mean z over ALL 16 frontal sites (no site selection); LFP = evoked RMS of the 15 bipolar channels relative to the
    RMS of an equal-length pre-onset window (-30 to -5 ms), averaged over channels. Group: blue vs 0 and blue vs red;
    detection limit = upper 95% CI of the blue early effect, compared with the late effect.
(2) Predictions -- route: fixed delay; build-up: delay shortens when AC activity accumulates faster.
  a. Across sessions: frontal latency vs AC drive (AC spikes in the first 50 ms, laser probe, all sites).
  b. 5 vs 40 Hz: AC accumulates differently in the first 60 ms; compare frontal onset latency.
  c. Within session: split trains by AC spike count (3-50 ms, all laser-probe sites) at the median; frontal latency
     (half-peak, best frontal site, 1 ms bins, 3 ms smoothing) on high- vs low-AC trains (responder sessions)."""
import numpy as np, pandas as pd, os, h5py
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from matio import load_from_mat
from scipy.stats import wilcoxon, mannwhitneyu, spearmanr
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'; DATA = H + '/2025_macaque_opto'
WIN = (-500, 1000); E1 = np.arange(WIN[0], WIN[1] + 1); T1 = E1[:-1] + 0.5; BASE = T1 < 0
EARLY, LATE, PRE = (5, 30), (50, 200), (-30, -5)
COND_COL = {'blue 5 Hz': '#1f3f8f', 'blue 40 Hz': '#5b9bd5', 'red 5 Hz': '#b2182b', 'red 40 Hz': '#f4a582'}
sns.set_theme(style='ticks', context='paper', font_scale=1.12)
M = pd.read_csv(RES + '/mua_ac_stim_session_measures.csv').set_index('session')
inc = pd.read_csv(RES + '/session_inclusion.csv').set_index('session')
sm = lambda v, k=3: np.convolve(v, np.ones(k) / k, 'same')
def half_lat(v, t):
    s = sm(v); b = s[t < 0]; w = (t >= 3) & (t < 300); ys, ts = s[w], t[w]; pk = ys.max()
    if pk < b.mean() + 3 * b.std(): return np.nan
    return ts[np.argmax(ys >= b.mean() + (pk - b.mean()) / 2)]
rows, split_rows = [], []
for s, m in M.iterrows():
    f = f'{RES}/mua_chunked/{s}.npz'
    if not os.path.exists(f): continue
    z = np.load(f, allow_pickle=True); X, n_ms = z['xings'], z['n_ms']
    on = load_from_mat(f'{DATA}/{s}.mat', variable_names=['opto_event'])['opto_event']['laserOnset_ms'].to_numpy(float)
    on = on[np.isfinite(on)]; on = on[(on + WIN[0] >= 0) & (on + WIN[1] <= n_ms)]
    lp = int(inc.loc[s, 'laser_probe']); ac, fr = np.arange(16) + 16 * (lp - 1), np.arange(16) + 16 * (2 - lp)
    # per-train counts (trains x channels x ms)
    C = np.zeros((len(on), 32, len(T1)), np.float32)
    for c in range(32):
        x = X[c]
        for i, o in enumerate(on):
            C[i, c] = np.histogram(x[(x >= o + WIN[0]) & (x < o + WIN[1])] - o, E1)[0]
    rate = C.mean(0) * 1000
    zz = (rate - rate[:, BASE].mean(1, keepdims=True)) / (rate[:, BASE].std(1, keepdims=True) + 1e-9)
    zb = np.array([np.convolve(v, np.ones(5) / 5, 'same') for v in zz])            # 5 ms smoothing for window means
    w = lambda a, b: (T1 >= a) & (T1 < b)
    # z of the window mean relative to the distribution of baseline window means of the same length
    def win_z(rch, a, b):
        L = b - a; base = np.array([rch[(T1 >= t0) & (T1 < t0 + L)].mean() for t0 in range(-500, -L, L)])
        return (rch[w(a, b)].mean() - base.mean()) / (base.std() + 1e-9)
    fr_early = np.mean([win_z(rate[c], *EARLY) for c in fr]); fr_late = np.mean([win_z(rate[c], *LATE) for c in fr])
    ac_count = C[:, ac][:, :, w(3, 50)].sum((1, 2))                               # AC spikes per train, 3-50 ms
    frb = fr[np.argmax(zz[fr][:, w(50, 200)].mean(1))]
    r = dict(session=s, date=m.date, condition=m.condition, hz=int(m.condition.split()[1]), color=m.condition.split()[0],
             fr_responder=bool(m.fr_sig_sites > 0), ac_driven=bool(m.ac_driven), mua_early_z=fr_early, mua_late_z=fr_late,
             ac_drive_50=(ac_count.mean() - C[:, ac][:, :, w(-50, -3)].sum((1, 2)).mean()) / 47 * 1000 / 16,      # extra spikes/s per site
             fr_lat=half_lat(rate[frb], T1), ac_cum_60=C[:, ac][:, :, w(3, 60)].sum((1, 2)).mean() - C[:, ac][:, :, w(-60, -3)].sum((1, 2)).mean())
    if r['fr_responder'] and r['color'] == 'blue':
        hi = ac_count > np.median(ac_count); lo = ~hi
        if hi.sum() >= 10 and lo.sum() >= 10:
            lh = half_lat(C[hi, frb].mean(0) * 1000, T1); ll = half_lat(C[lo, frb].mean(0) * 1000, T1)
            split_rows.append(dict(session=s, condition=m.condition, lat_hiAC=lh, lat_loAC=ll,
                                   resp_hiAC=C[hi, frb][:, w(50, 200)].mean() * 1000 - C[hi, frb][:, BASE].mean() * 1000,
                                   resp_loAC=C[lo, frb][:, w(50, 200)].mean() * 1000 - C[lo, frb][:, BASE].mean() * 1000,
                                   ac_hi=ac_count[hi].mean(), ac_lo=ac_count[lo].mean(),
                                   psth_hi=sm(C[hi, frb].mean(0) * 1000, 5), psth_lo=sm(C[lo, frb].mean(0) * 1000, 5)))
    # LFP evoked RMS (frontal bipolar)
    with h5py.File(f'{DATA}/{s}.mat', 'r') as h: lfp = h['lfp'][()].T.astype(float)
    bip = np.diff(lfp[fr], axis=0); on2 = on[(on - 600 >= 0) & (on + 300 <= lfp.shape[1])]
    ep = np.stack([bip[:, int(round(o)) - 600:int(round(o)) + 300] for o in on2]).mean(0); tl = np.arange(-600, 300)
    ep -= ep[:, (tl >= -300) & (tl < 0)].mean(1, keepdims=True)
    rms = lambda a, b: np.sqrt((ep[:, (tl >= a) & (tl < b)] ** 2).mean(1))
    base_rms = np.array([rms(t0, t0 + 25) for t0 in range(-600, -25, 25)])          # (windows, ch)
    r['lfp_early'] = np.mean((rms(*EARLY) - base_rms.mean(0)) / (base_rms.std(0) + 1e-9))
    base150 = np.array([rms(t0, t0 + 150) for t0 in range(-600, -150, 150)])
    r['lfp_late'] = np.mean((rms(*LATE) - base150.mean(0)) / (base150.std(0) + 1e-9))
    rows.append(r)
R = pd.DataFrame(rows); R.to_csv(RES + '/route_vs_buildup_sessions.csv', index=False)
SP = pd.DataFrame(split_rows); SP.drop(columns=['psth_hi', 'psth_lo']).to_csv(RES + '/route_vs_buildup_trial_split.csv', index=False)
B, Rd = R[R.color == 'blue'], R[R.color == 'red']
print(f'(1) early vs late, frontal probe; blue n = {len(B)}, red n = {len(Rd)}')
for meas in ('mua_early_z', 'mua_late_z', 'lfp_early', 'lfp_late'):
    v = B[meas]; ci = np.percentile([np.mean(np.random.default_rng(i).choice(v, len(v))) for i in range(5000)], [2.5, 97.5])
    print(f'  {meas:12s} blue mean {v.mean():+.2f} (95% CI {ci[0]:+.2f} to {ci[1]:+.2f}), vs 0 p = {wilcoxon(v).pvalue:.2g}; red mean {Rd[meas].mean():+.2f}; blue vs red p = {mannwhitneyu(v, Rd[meas]).pvalue:.2g}')
Bresp = B[B.fr_responder]
print(f'  responders only (n = {len(Bresp)}): MUA early {Bresp.mua_early_z.mean():+.2f} (p = {wilcoxon(Bresp.mua_early_z).pvalue:.2g}), late {Bresp.mua_late_z.mean():+.2f}; '
      f'LFP early {Bresp.lfp_early.mean():+.2f} (p = {wilcoxon(Bresp.lfp_early).pvalue:.2g}), late {Bresp.lfp_late.mean():+.2f}')
print('(2a) frontal latency vs AC drive (responders):', np.round(spearmanr(Bresp.ac_drive_50, Bresp.fr_lat, nan_policy='omit'), 3), 'n =', Bresp.fr_lat.notna().sum())
for hz in (5, 40): d = Bresp[Bresp.hz == hz]; print(f'(2b) {hz} Hz: frontal latency median {d.fr_lat.median():.0f} ms (n = {d.fr_lat.notna().sum()}), AC spikes 3-60 ms above baseline {d.ac_cum_60.median():.1f}')
print('     5 vs 40 Hz latency Mann-Whitney p =', round(mannwhitneyu(Bresp[Bresp.hz == 5].fr_lat.dropna(), Bresp[Bresp.hz == 40].fr_lat.dropna()).pvalue, 3),
      '| AC accumulation 5 vs 40 p =', round(mannwhitneyu(Bresp[Bresp.hz == 5].ac_cum_60, Bresp[Bresp.hz == 40].ac_cum_60).pvalue, 3))
ok = SP.dropna(subset=['lat_hiAC', 'lat_loAC']); dsplit = ok.lat_hiAC - ok.lat_loAC
print(f'(2c) trial split (n = {len(ok)} sessions): AC spikes high {SP.ac_hi.mean():.1f} vs low {SP.ac_lo.mean():.1f}; frontal latency high-AC minus low-AC = {dsplit.median():+.1f} ms '
      f'(IQR {dsplit.quantile(.25):+.1f} to {dsplit.quantile(.75):+.1f}), Wilcoxon p = {wilcoxon(dsplit).pvalue:.2g}; response high vs low AC: {SP.resp_hiAC.median():.1f} vs {SP.resp_loAC.median():.1f} sp/s, p = {wilcoxon(SP.resp_hiAC, SP.resp_loAC).pvalue:.2g}')

# ---------------- figure ----------------
fig, ax = plt.subplots(1, 5, figsize=(22, 4.8), gridspec_kw=dict(wspace=0.42))
for j, (e, l, lab) in enumerate((('mua_early_z', 'mua_late_z', 'MUA (z, all 16 frontal sites)'), ('lfp_early', 'lfp_late', 'LFP evoked RMS (z, all channels)'))):
    a = ax[j]; d = R.melt(id_vars=['session', 'condition'], value_vars=[e, l], var_name='win', value_name='v')
    d['win'] = d.win.map({e: '5–30 ms', l: '50–200 ms'})
    sns.stripplot(data=d, x='win', y='v', hue='condition', hue_order=list(COND_COL), palette=COND_COL, dodge=True, size=3.5, ax=a, legend=(j == 0))
    sns.pointplot(data=d, x='win', y='v', hue='condition', hue_order=list(COND_COL), palette=COND_COL, dodge=0.6, estimator=np.mean, errorbar=('ci', 95),
                  markers='_', markersize=14, linestyle='none', color='k', ax=a, legend=False)
    a.axhline(0, color='0.5', lw=0.7); a.set(xlabel='window after train onset', ylabel=lab); sns.despine(ax=a)
    a.set_title(f"{'AB'[j]}  Frontal {'MUA' if j == 0 else 'LFP'}: early vs late", loc='left', fontweight='bold', fontsize=10.5)
    if j == 0: a.legend(fontsize=7.5, frameon=False, loc='upper left')
a = ax[2]; r_, p_ = spearmanr(Bresp.ac_drive_50, Bresp.fr_lat, nan_policy='omit')
sns.scatterplot(data=Bresp, x='ac_drive_50', y='fr_lat', hue='condition', palette=COND_COL, s=45, ax=a, legend=False)
a.set(xlabel='AC drive, first 50 ms (extra spikes/s per site)', ylabel='frontal latency (ms, half-peak)'); sns.despine(ax=a)
a.set_title(f'C  Latency vs AC drive (responders)\n    r = {r_:+.2f}, p = {p_:.2f} (build-up: r < 0)', loc='left', fontweight='bold', fontsize=10.5)
a = ax[3]
sns.stripplot(data=Bresp, x='condition', y='fr_lat', order=['blue 5 Hz', 'blue 40 Hz'], hue='condition', legend=False, palette=COND_COL, size=6, jitter=0.15, ax=a)
sns.pointplot(data=Bresp, x='condition', y='fr_lat', order=['blue 5 Hz', 'blue 40 Hz'], estimator=np.median, errorbar=None, color='k', markers='_', markersize=20, linestyle='none', ax=a)
p_hz = mannwhitneyu(Bresp[Bresp.hz == 5].fr_lat.dropna(), Bresp[Bresp.hz == 40].fr_lat.dropna()).pvalue
a.set(xlabel='', ylabel='frontal latency (ms, half-peak)'); sns.despine(ax=a)
a.set_title(f'D  5 vs 40 Hz latency\n    p = {p_hz:.2f} (build-up: 40 Hz earlier)', loc='left', fontweight='bold', fontsize=10.5)
a = ax[4]
if len(SP):
    t = T1; Hm = np.array([x for x in SP.psth_hi]); Lm = np.array([x for x in SP.psth_lo]); nrm = lambda Y: (Y - Y[:, t < 0].mean(1, keepdims=True)) / (Y[:, (t >= 30) & (t < 200)].max(1, keepdims=True) - Y[:, t < 0].mean(1, keepdims=True) + 1e-9)
    for Y, col, lab in ((nrm(Hm), '#1f3f8f', 'high-AC trains'), (nrm(Lm), '#9ecae1', 'low-AC trains')):
        mu, se = Y.mean(0), Y.std(0) / np.sqrt(len(Y)); a.plot(t, mu, color=col, lw=1.6, label=lab); a.fill_between(t, mu - se, mu + se, color=col, alpha=0.2, lw=0)
    a.set(xlim=(-50, 250), xlabel='ms from train onset', ylabel='frontal MUA (normalised)'); a.axvline(0, color='k', lw=0.6); a.legend(fontsize=8.5, frameon=False); sns.despine(ax=a)
    a.set_title(f'E  Trains split by AC activity (n = {len(ok)})\n    latency diff {dsplit.median():+.0f} ms, p = {wilcoxon(dsplit).pvalue:.2f}; build-up predicts earlier', loc='left', fontweight='bold', fontsize=10.5)
fig.suptitle('Early frontal response? (A–B) and fixed route vs build-up (C–E) — frontal responses to AC stimulation', fontsize=13, x=0.02, ha='left', y=1.07)
fig.savefig(RES + '/figures/route_vs_buildup.png', dpi=180, bbox_inches='tight')
