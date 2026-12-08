"""Onset latency of the MUA response to AC optogenetic stimulation: AC (laser probe) vs frontal (recorded probe).
Blue sessions with MUA (results/mua_chunked/). Train-onset PSTH, 1 ms bins, smoothed with a 3 ms centred boxcar.
Best site: AC = largest mean z over the train (0-1000 ms); frontal = largest mean z 50-200 ms.
Latency (two estimates, first pulse, search 3-300 ms):
  threshold = first of 3 consecutive ms above baseline mean + 3 SD (baseline -500 to 0 ms of the smoothed PSTH);
  half-peak = first time the smoothed PSTH reaches half its maximum in the search window;
  peak = time of that maximum.
AC sessions = AC driven; frontal sessions = >= 1 significant frontal site (results/mua_ac_stim_session_measures.csv).
5 Hz sessions also get per-pulse latencies (pulses 1-5, each in its own 200 ms window, threshold method on the pulse-aligned PSTH).
Paired test: Wilcoxon signed-rank on sessions with both."""
import numpy as np, pandas as pd, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from matio import load_from_mat
from scipy.stats import wilcoxon
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'; DATA = H + '/2025_macaque_opto'
WIN = (-500, 1500); EDGES = np.arange(WIN[0], WIN[1] + 1); T = EDGES[:-1] + 0.5; BASE = T < 0; SEARCH = (3, 300)
REG_COL = {'AC': '#2563c9', 'frontal': '#c8371e'}
sns.set_theme(style='ticks', context='paper', font_scale=1.15)
M = pd.read_csv(RES + '/mua_ac_stim_session_measures.csv').set_index('session')
inc = pd.read_csv(RES + '/session_inclusion.csv').set_index('session')
M = M[M.condition.str.startswith('blue')]
sm = lambda v: np.convolve(v, np.ones(3) / 3, 'same')       # 3 ms centred boxcar
def lat(v, t, base_mask, search):
    s = sm(v); b = s[base_mask]; thr = b.mean() + 3 * b.std(); w = (t >= search[0]) & (t < search[1]); ts, ys = t[w], s[w]
    above = ys > thr; run = np.flatnonzero(np.convolve(above.astype(int), np.ones(3, int), 'valid') == 3)
    l_thr = ts[run[0]] if len(run) else np.nan
    pk = ys.max(); half = b.mean() + (pk - b.mean()) / 2; l_half = ts[np.argmax(ys >= half)] if pk > thr else np.nan
    l_pk = ts[np.argmax(ys)] if pk > thr else np.nan
    return l_thr, l_half, s, l_pk
rows, curves, pulse_rows = [], [], []
for s, m in M.iterrows():
    f = f'{RES}/mua_chunked/{s}.npz'
    if not os.path.exists(f): continue
    z = np.load(f, allow_pickle=True); X, n_ms = z['xings'], z['n_ms']
    on = load_from_mat(f'{DATA}/{s}.mat', variable_names=['opto_event'])['opto_event']['laserOnset_ms'].to_numpy(float)
    on = on[np.isfinite(on)]; on = on[(on + WIN[0] >= 0) & (on + WIN[1] <= n_ms)]
    rate = np.array([np.histogram(np.concatenate([x[(x >= o + WIN[0]) & (x < o + WIN[1])] - o for o in on]), EDGES)[0] / len(on) * 1000 for x in X])
    zz = (rate - rate[:, BASE].mean(1, keepdims=True)) / (rate[:, BASE].std(1, keepdims=True) + 1e-9)
    lp = int(inc.loc[s, 'laser_probe']); ac_ch, fr_ch = np.arange(16) + 16 * (lp - 1), np.arange(16) + 16 * (2 - lp)
    acb = ac_ch[np.argmax(zz[ac_ch][:, (T >= 0) & (T < 1000)].mean(1))]; frb = fr_ch[np.argmax(zz[fr_ch][:, (T >= 50) & (T < 200)].mean(1))]
    hz = int(m.condition.split()[1]); r = dict(session=s, date=m.date, condition=m.condition, hz=hz, ac_driven=bool(m.ac_driven), fr_resp=bool(m.fr_sig_sites > 0))
    for reg, ch in (('AC', acb), ('frontal', frb)):
        lt, lh, s_, lpk = lat(rate[ch], T, BASE, SEARCH); r[f'{reg}_lat_thr'], r[f'{reg}_lat_half'], r[f'{reg}_lat_peak'], r[f'{reg}_site'] = lt, lh, lpk, int(ch % 16) + 1
        c = s_[(T >= -100) & (T < 400)]; c0 = s_[BASE].mean(); curves.append(dict(session=s, reg=reg, hz=hz, ok=r['ac_driven'] if reg == 'AC' else r['fr_resp'],
                                                                                    y=(c - c0) / (c.max() - c0 + 1e-9)))
        if hz == 5:
            for k in range(5):                                              # pulse-aligned windows (pulse k at 200*k ms)
                tt = T - 200 * k; wmask = (tt >= -20) & (tt < 180)
                lt_k, _, _, _ = lat(rate[ch][wmask], tt[wmask], (tt[wmask] < 0), (3, 180)) if True else (np.nan,)
                pulse_rows.append(dict(session=s, reg=reg, pulse=k + 1, lat=lt_k, ok=r['ac_driven'] if reg == 'AC' else r['fr_resp']))
    rows.append(r)
R = pd.DataFrame(rows); R.to_csv(RES + '/latency_ac_vs_frontal.csv', index=False)
PL = pd.DataFrame(pulse_rows)
for meth in ('thr', 'half', 'peak'):
    a = R[R.ac_driven][f'AC_lat_{meth}'].dropna(); fr = R[R.fr_resp][f'frontal_lat_{meth}'].dropna()
    both = R[R.ac_driven & R.fr_resp].dropna(subset=[f'AC_lat_{meth}', f'frontal_lat_{meth}'])
    d = both[f'frontal_lat_{meth}'] - both[f'AC_lat_{meth}']
    print(f"{meth:4s}: AC median {a.median():.0f} ms (IQR {a.quantile(.25):.0f}-{a.quantile(.75):.0f}, n={len(a)}); frontal median {fr.median():.0f} ms "
          f"(IQR {fr.quantile(.25):.0f}-{fr.quantile(.75):.0f}, n={len(fr)}); paired n={len(d)}: frontal - AC = {d.median():.0f} ms "
          f"(IQR {d.quantile(.25):.0f}-{d.quantile(.75):.0f}), Wilcoxon p = {wilcoxon(d).pvalue:.2g}")
print(R.groupby('hz')[['AC_lat_thr', 'frontal_lat_thr']].median())
pl = PL[PL.ok].groupby(['reg', 'pulse']).lat.agg(['median', 'count']); print(pl)
# population jackknife on normalised curves (half-peak of the mean)
tc = T[(T >= -100) & (T < 400)]
def half_lat(Y):
    m = sm(Y.mean(0)); w = (tc >= 3) & (tc < 300); return tc[w][np.argmax(m[w] >= 0.5 * m[w].max())]
jk = {}
for reg in ('AC', 'frontal'):
    Y = np.array([c['y'] for c in curves if c['reg'] == reg and c['ok']]); n = len(Y)
    full = half_lat(Y); loo = np.array([half_lat(np.delete(Y, i, 0)) for i in range(n)]); se = np.sqrt((n - 1) / n * ((loo - loo.mean()) ** 2).sum())
    jk[reg] = (full, se, n)
print('population half-peak (jackknife SE):', {k: (v[0], round(v[1], 1), v[2]) for k, v in jk.items()})

# ---------------- figure ----------------
fig, ax = plt.subplots(1, 4, figsize=(19, 4.8), gridspec_kw=dict(wspace=0.32))
a = ax[0]
for reg in ('AC', 'frontal'):
    for hz, ls in ((5, '-'), (40, '--')):
        Y = np.array([c['y'] for c in curves if c['reg'] == reg and c['ok'] and c['hz'] == hz])
        if not len(Y): continue
        mu, se = Y.mean(0), Y.std(0) / np.sqrt(len(Y))
        a.plot(tc, mu, color=REG_COL[reg], ls=ls, lw=1.5, label=f'{reg}, {hz} Hz (n = {len(Y)})'); a.fill_between(tc, mu - se, mu + se, color=REG_COL[reg], alpha=0.15, lw=0)
for reg in jk: a.axvline(jk[reg][0], color=REG_COL[reg], lw=0.8, ls=':')
a.axvline(0, color='k', lw=0.7); a.set(xlim=(-50, 300), xlabel='ms from train onset (first pulse)', ylabel='MUA (normalised to peak)')
a.legend(fontsize=8, frameon=False); sns.despine(ax=a)
a.set_title(f"A  Population (best site per session)\n    half-peak: AC {jk['AC'][0]:.0f} ± {jk['AC'][1]:.0f} ms, frontal {jk['frontal'][0]:.0f} ± {jk['frontal'][1]:.0f} ms", loc='left', fontweight='bold', fontsize=10.5)
a = ax[1]
for reg, sel in (('AC', R.ac_driven), ('frontal', R.fr_resp)):
    x = np.sort(R[sel][f'{reg}_lat_thr'].dropna()); a.step(np.r_[0, x], np.r_[0, np.arange(1, len(x) + 1) / len(x)], where='post', color=REG_COL[reg], lw=2,
                                                          label=f'{reg}: median {np.median(x):.0f} ms (n = {len(x)})')
a.set(xlim=(0, 300), ylim=(0, 1.02), xlabel='onset latency (ms, threshold)', ylabel='cumulative fraction of sessions'); a.legend(fontsize=8.5, frameon=False, loc='lower right'); sns.despine(ax=a)
a.set_title('B  Onset latency, all responsive sessions', loc='left', fontweight='bold', fontsize=10.5)
a = ax[2]; both = R[R.ac_driven & R.fr_resp].dropna(subset=['AC_lat_thr', 'frontal_lat_thr'])
sns.scatterplot(data=both, x='AC_lat_thr', y='frontal_lat_thr', hue='condition', palette={'blue 5 Hz': '#1f3f8f', 'blue 40 Hz': '#5b9bd5'}, s=45, ax=a)
a.plot([0, 200], [0, 200], color='0.6', lw=0.8, ls='--'); a.set(xlim=(0, 200), ylim=(0, 200), xlabel='AC latency (ms)', ylabel='frontal latency (ms)')
d = both.frontal_lat_thr - both.AC_lat_thr; a.legend(fontsize=8, frameon=False)
a.set_title(f'C  Same session (n = {len(both)}): frontal − AC\n    = {d.median():.0f} ms (IQR {d.quantile(.25):.0f}–{d.quantile(.75):.0f}), p = {wilcoxon(d).pvalue:.2g}', loc='left', fontweight='bold', fontsize=10.5); sns.despine(ax=a)
a = ax[3]
sns.pointplot(data=PL[PL.ok], x='pulse', y='lat', hue='reg', palette=REG_COL, estimator=np.median, errorbar=('ci', 95), dodge=0.25, markersize=5, ax=a)
a.set(xlabel='pulse within the 5 Hz train', ylabel='latency from pulse onset (ms, median ± 95% CI)', ylim=(0, 150)); a.legend(fontsize=8.5, frameon=False); sns.despine(ax=a)
a.set_title('D  5 Hz: latency to each pulse', loc='left', fontweight='bold', fontsize=10.5)
fig.suptitle('MUA onset latency to AC optogenetic stimulation (blue): AC (stimulated probe) vs frontal (recorded probe)', fontsize=13, x=0.02, ha='left', y=1.06)
fig.savefig(RES + '/figures/latency_ac_vs_frontal.png', dpi=180, bbox_inches='tight')
