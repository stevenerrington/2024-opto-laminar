"""Cross-correlograms (CCG) between AC (laser probe) and frontal MUA, corrected for stimulus locking.
lag = t_frontal - t_AC (positive = frontal after AC). 2 ms bins, lags -200..+200 ms.
Windows per train: stimulation 50-1000 ms after onset (sustained period, onset transient excluded) and spontaneous
-700 to -100 ms (gap between trains). Shift predictor: AC spikes of train i with frontal spikes of train i+k, k = 1..10
(circular); corrected CCG = raw - mean shift predictor, z = corrected / SD of shift predictors (per bin).
Pairs: in each session, pooled responsive AC sites x pooled responsive frontal sites (results/mua_responsive_pairs.csv);
comparison sets = all 16 sites pooled per probe in blue sessions without a responsive pair, and red sessions.
Also every individual responsive site pair (z-scored CCG). Window means: forward +20..+120 ms, reverse -120..-20 ms,
zero lag -10..+10 ms. Cached per session in results/ccg/."""
import numpy as np, pandas as pd, os, time
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from matio import load_from_mat
from scipy.stats import wilcoxon
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'; DATA = H + '/2025_macaque_opto'
OUT = RES + '/ccg'; os.makedirs(OUT, exist_ok=True)
MAXLAG, BIN, NSHIFT = 200, 2, 10; LAG_E = np.arange(-MAXLAG, MAXLAG + BIN, BIN); LAGS = LAG_E[:-1] + BIN / 2
WINDOWS = {'stim': (50, 1000), 'spont': (-700, -100)}
FWD, REV, ZERO = (20, 120), (-120, -20), (-10, 10)
P = pd.read_csv(RES + '/mua_responsive_pairs.csv').set_index('session')
inc = pd.read_csv(RES + '/session_inclusion.csv').set_index('session')
def ccg(A, F, shift=0):
    n = len(A); h = np.zeros(len(LAGS))
    for i in range(n):
        a, f = A[i], F[(i + shift) % n]
        if len(a) and len(f):
            d = (f[None, :] - a[:, None]).ravel(); h += np.histogram(d[np.abs(d) < MAXLAG], LAG_E)[0]
    return h
def per_train(x, on, w): return [x[(x >= o + w[0]) & (x < o + w[1])] - o for o in on]
t0 = time.time()
for s, r in P.iterrows():
    out = f'{OUT}/{s}.npz'
    if os.path.exists(out): continue
    if time.time() - t0 > 150: break
    z = np.load(f'{RES}/mua_chunked/{s}.npz', allow_pickle=True); X = z['xings']
    on = load_from_mat(f'{DATA}/{s}.mat', variable_names=['opto_event'])['opto_event']['laserOnset_ms'].to_numpy(float)
    on = np.sort(on[np.isfinite(on)]); on = on[(on - 800 >= 0) & (on + 1000 <= z['n_ms'])]
    lp = int(inc.loc[s, 'laser_probe'])
    both = r.n_ac > 0 and r.n_fr > 0
    acs = [16 * (lp - 1) + int(v) - 1 for v in str(r.ac_sites).split()] if both else list(range(16 * (lp - 1), 16 * lp))
    frs = [16 * (2 - lp) + int(v) - 1 for v in str(r.fr_sites).split()] if both else list(range(16 * (2 - lp), 16 * (3 - lp)))
    res = dict(pair_set='responsive' if both else 'all sites', n_trains=len(on))
    for wn, w in WINDOWS.items():
        A = per_train(np.sort(np.concatenate([X[c] for c in acs])), on, w); F = per_train(np.sort(np.concatenate([X[c] for c in frs])), on, w)
        raw = ccg(A, F); sh = np.array([ccg(A, F, k) for k in range(1, NSHIFT + 1)])
        res[f'{wn}_raw'], res[f'{wn}_shift_mean'], res[f'{wn}_shift_sd'] = raw, sh.mean(0), sh.std(0)
        res[f'{wn}_nA'], res[f'{wn}_nF'] = sum(map(len, A)), sum(map(len, F))
        if both:                                                     # individual site pairs
            zs = []
            for ca in acs:
                Aa = per_train(X[ca], on, w)
                for cf in frs:
                    Ff = per_train(X[cf], on, w); rw = ccg(Aa, Ff); shp = np.array([ccg(Aa, Ff, k) for k in range(1, NSHIFT + 1)])
                    zs.append((rw - shp.mean(0)) / (shp.std(0) + 1))
            res[f'{wn}_pair_z'] = np.array(zs)
    np.savez_compressed(out, **res)
done = sum(os.path.exists(f'{OUT}/{s}.npz') for s in P.index)
print(f'{done} of {len(P)} sessions cached ({time.time() - t0:.0f} s)')

# ---------------- analysis ----------------
M = pd.read_csv(RES + '/mua_ac_stim_session_measures.csv').set_index('session')
sm = lambda v: np.convolve(v, np.ones(5) / 5, 'same')
wm = lambda v, w: v[(LAGS >= w[0]) & (LAGS < w[1])].mean()
rows, curves = [], []
for s in P.index:
    z = np.load(f'{OUT}/{s}.npz'); cond = M.loc[s, 'condition']
    grp = 'blue, responsive pair' if str(z['pair_set']) == 'responsive' else ('red' if cond.startswith('red') else 'blue, no responsive pair')
    r = dict(session=s, condition=cond, group=grp)
    for wn in WINDOWS:
        zc = (z[f'{wn}_raw'] - z[f'{wn}_shift_mean']) / (z[f'{wn}_shift_sd'] + 1)
        pct = 100 * (z[f'{wn}_raw'] - z[f'{wn}_shift_mean']) / (z[f'{wn}_shift_mean'].mean() + 1e-9)
        r.update({f'{wn}_fwd': wm(zc, FWD), f'{wn}_rev': wm(zc, REV), f'{wn}_zero': wm(zc, ZERO), f'{wn}_nA': int(z[f'{wn}_nA']), f'{wn}_nF': int(z[f'{wn}_nF'])})
        curves.append(dict(session=s, group=grp, win=wn, z=sm(zc), pct=sm(pct)))
        if f'{wn}_pair_z' in z.files:
            pz = np.array([sm(v) for v in z[f'{wn}_pair_z']])
            r[f'{wn}_pairs'] = len(pz); r[f'{wn}_pairs_fwd_sig'] = int(np.sum([wm(v, FWD) > 2 for v in pz])); r[f'{wn}_pairs_rev_sig'] = int(np.sum([wm(v, REV) > 2 for v in pz]))
    rows.append(r)
R = pd.DataFrame(rows); R.to_csv(RES + '/ccg_ac_frontal_sessions.csv', index=False)
for grp, g in R.groupby('group'):
    print(f'{grp} (n = {len(g)})')
    for wn in WINDOWS:
        f_, r_, z0 = g[f'{wn}_fwd'], g[f'{wn}_rev'], g[f'{wn}_zero']
        pf = wilcoxon(f_).pvalue if len(g) >= 5 else np.nan; pa = wilcoxon(f_, r_).pvalue if len(g) >= 5 else np.nan; pz = wilcoxon(z0).pvalue if len(g) >= 5 else np.nan
        print(f'   {wn:5s}: forward z {f_.median():+.2f} (p={pf:.2g}) | reverse {r_.median():+.2f} | fwd-rev p={pa:.2g} | zero-lag {z0.median():+.2f} (p={pz:.2g})')
rp = R[R.group == 'blue, responsive pair']
for wn in WINDOWS: print(f'site pairs {wn}: {rp[f"{wn}_pairs"].sum()} pairs; forward z>2: {rp[f"{wn}_pairs_fwd_sig"].sum()}, reverse z>2: {rp[f"{wn}_pairs_rev_sig"].sum()}')

# ---------------- figure ----------------
GC = {'blue, responsive pair': '#1f3f8f', 'blue, no responsive pair': '0.55', 'red': '#c0392b'}
fig, ax = plt.subplots(1, 4, figsize=(20, 4.8), gridspec_kw=dict(wspace=0.32, width_ratios=[1.2, 1.2, 1.2, 1]))
for j, wn in enumerate(WINDOWS):
    a = ax[j]
    for grp in GC:
        Y = np.array([c['z'] for c in curves if c['group'] == grp and c['win'] == wn])
        if not len(Y): continue
        mu, se = Y.mean(0), Y.std(0) / np.sqrt(len(Y)); a.plot(LAGS, mu, color=GC[grp], lw=1.5, label=f'{grp} (n = {len(Y)})'); a.fill_between(LAGS, mu - se, mu + se, color=GC[grp], alpha=0.18, lw=0)
    a.axvline(0, color='k', lw=0.6); a.axhline(0, color='0.6', lw=0.6); a.axvspan(*FWD, color='#fde0dd', alpha=0.5, zorder=-1)
    a.set(xlim=(-200, 200), xlabel='lag (ms; + = frontal after AC)', ylabel='CCG, shift-corrected (z)'); a.legend(fontsize=8, frameon=False); sns.despine(ax=a)
    a.set_title(f"{'AB'[j]}  {'Stimulation, 50–1000 ms' if wn == 'stim' else 'Spontaneous, −700 to −100 ms'}", loc='left', fontweight='bold', fontsize=11)
a = ax[2]; Y = np.array([c['z'] for c in curves if c['group'] == 'blue, responsive pair' and c['win'] == 'stim']); order = np.argsort([-wm(y, FWD) for y in Y])
im = a.pcolormesh(LAGS, np.arange(len(Y)), Y[order], cmap='RdBu_r', vmin=-3, vmax=3, shading='nearest', rasterized=True)
labs = [c['session'][10:] for c in curves if c['group'] == 'blue, responsive pair' and c['win'] == 'stim']
a.set_yticks(range(len(Y))); a.set_yticklabels([labs[i] for i in order], fontsize=7); a.axvline(0, color='k', lw=0.6)
a.set(xlabel='lag (ms)', xlim=(-200, 200)); fig.colorbar(im, ax=a, fraction=0.04, pad=0.02, label='z')
a.set_title('C  Each responsive-pair session (stimulation)', loc='left', fontweight='bold', fontsize=11)
a = ax[3]; d = R.melt(id_vars=['session', 'group'], value_vars=['stim_rev', 'stim_zero', 'stim_fwd', 'spont_rev', 'spont_zero', 'spont_fwd'], var_name='w', value_name='z')
d['window'] = d.w.str.split('_').str[1].map({'rev': 'reverse\n−120…−20', 'zero': 'zero\n±10', 'fwd': 'forward\n+20…+120'}); d['period'] = d.w.str.split('_').str[0]
sns.pointplot(data=d[d.group == 'blue, responsive pair'], x='window', y='z', hue='period', palette={'stim': '#1f3f8f', 'spont': '#9ecae1'}, estimator=np.median,
              errorbar=('ci', 95), dodge=0.3, order=['reverse\n−120…−20', 'zero\n±10', 'forward\n+20…+120'], ax=a)
a.axhline(0, color='0.6', lw=0.6); a.set(xlabel='lag window (ms)', ylabel='CCG z (median, 95% CI)'); a.legend(fontsize=8, frameon=False, title=None); sns.despine(ax=a)
a.set_title('D  Responsive pairs: lag windows', loc='left', fontweight='bold', fontsize=11)
fig.suptitle('AC → frontal MUA cross-correlograms, corrected for stimulus locking (shift predictor). Pooled responsive AC sites × pooled responsive frontal sites per session',
             fontsize=12.5, x=0.02, ha='left', y=1.05)
fig.savefig(RES + '/figures/ccg_ac_frontal.png', dpi=180, bbox_inches='tight')
