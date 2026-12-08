"""Frontal MUA responses to AC optogenetic stimulation: example sessions and population averages.
MUA = threshold crossings from the raw 32 kHz data (results/mua_chunked/, mua_ac_stim.ipynb); 5 ms bins, z-scored to the
-500 to 0 ms baseline per site. Examples: the strongest blue 5 and 40 Hz sessions (same day, 2022-02-04) and two
AC-driven days (2021-10-18d, 2021-07-14c); same-day blue vs red (2021-10-25a vs 10-25e). Responder = >= 1 frontal site with
a significant 50-200 ms increase (results/mua_ac_stim_session_measures.csv)."""
import numpy as np, pandas as pd, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from matio import load_from_mat
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'; DATA = H + '/2025_macaque_opto'
WIN, BIN = (-500, 1500), 5; EDGES = np.arange(WIN[0], WIN[1] + BIN, BIN); TC = EDGES[:-1] + BIN / 2; BASE = TC < 0
EXAMPLES = ['troy-opto-2022-02-04a', 'troy-opto-2022-02-04b', 'troy-opto-2021-10-18d', 'troy-opto-2021-07-14c']
PAIR = ('troy-opto-2021-10-25a', 'troy-opto-2021-10-25e')
COND_COL = {'blue 5 Hz': '#1f3f8f', 'blue 40 Hz': '#5b9bd5', 'red 5 Hz': '#b2182b', 'red 40 Hz': '#f4a582'}
sns.set_theme(style='ticks', context='paper', font_scale=1.12)
log = pd.read_csv(RES + '/opto_log_curated.csv').set_index('session')
M = pd.read_csv(RES + '/mua_ac_stim_session_measures.csv').set_index('session')
inc = pd.read_csv(RES + '/session_inclusion.csv').set_index('session')
def psth(s):
    z = np.load(f'{RES}/mua_chunked/{s}.npz', allow_pickle=True); X, n_ms = z['xings'], z['n_ms']
    on = load_from_mat(f'{DATA}/{s}.mat', variable_names=['opto_event'])['opto_event']['laserOnset_ms'].to_numpy(float)
    on = on[np.isfinite(on)]; on = on[(on + WIN[0] >= 0) & (on + WIN[1] <= n_ms)]
    rate = np.array([np.histogram(np.concatenate([x[(x >= o + WIN[0]) & (x < o + WIN[1])] - o for o in on]), EDGES)[0] / len(on) / (BIN / 1000) for x in X])
    zz = (rate - rate[:, BASE].mean(1, keepdims=True)) / (rate[:, BASE].std(1, keepdims=True) + 1e-9)
    lp = int(inc.loc[s, 'laser_probe']); fr, ac = np.arange(16) + 16 * (2 - lp), np.arange(16) + 16 * (lp - 1)
    return dict(rate_fr=rate[fr], z_fr=zz[fr], rate_ac=rate[ac], z_ac=zz[ac], n=len(on))
smooth = lambda v, k=3: np.convolve(v, np.ones(k) / k, 'same')
win_on = (TC >= 50) & (TC < 200)
fig = plt.figure(figsize=(19, 12.5)); g = fig.add_gridspec(3, 4, height_ratios=[1, 0.85, 0.95], hspace=0.5, wspace=0.3)
for j, s in enumerate(EXAMPLES):
    d = psth(s); cond = M.loc[s, 'condition']; hz = int(cond.split()[1])
    a = fig.add_subplot(g[0, j])
    im = a.pcolormesh(TC, np.arange(1, 17), np.array([smooth(v) for v in d['z_fr']]), cmap='RdBu_r', vmin=-4, vmax=4, shading='nearest', rasterized=True)
    a.invert_yaxis(); a.axvline(0, color='k', lw=0.7); a.axvline(1000, color='k', lw=0.7, ls='--'); a.set(xlim=(-300, 1300), ylabel='frontal site (1 = superficial)')
    a.set_title(f"{'ABCD'[j]}  {s[10:]} · {cond} · {M.loc[s, 'fibre']} fibre\n    frontal MUA, all sites ({log.loc[s, 'val_probe%d_area_mri' % (3 - int(inc.loc[s, 'laser_probe']))]})",
                loc='left', fontweight='bold', fontsize=10)
    if j == 3: fig.colorbar(im, ax=a, fraction=0.05, pad=0.02, label='z vs baseline')
    best = int(np.argmax(d['z_fr'][:, win_on].mean(1)))
    a2 = fig.add_subplot(g[1, j]); r = smooth(d['rate_fr'][best], 3)
    a2.plot(TC, r, color=COND_COL[cond], lw=1.2); a2.axvspan(0, 1000, color='0.94', zorder=-1)
    for p in np.arange(0, 1000, 1000 / hz): a2.axvline(p, ymin=0.95, ymax=1, color=COND_COL[cond], lw=0.5 if hz == 40 else 1.5)
    a2.set(xlim=(-300, 1300), ylabel='spikes/s (MUA)', xlabel='ms from train onset'); sns.despine(ax=a2)
    a3 = a2.twinx(); acb = int(np.argmax(d['z_ac'][:, (TC >= 0) & (TC < 1000)].mean(1)))
    a3.plot(TC, smooth(d['z_ac'][acb], 3), color='0.6', lw=0.7, alpha=0.8); a3.set_yticks([]); a3.set_ylim(-3, np.percentile(d['z_ac'][acb], 99.5) * 2.2)
    a2.set_title(f"    best frontal site {best + 1}; grey = AC laser-probe site {acb + 1} (scaled)\n    latency {M.loc[s, 'fr_latency']:.0f} ms, {M.loc[s, 'fr_sig_sites']:.0f} sig. sites, {d['n']} trains",
                 loc='left', fontsize=9.5)
# same-day blue vs red
a = fig.add_subplot(g[2, 0:2]); dB, dR = psth(PAIR[0]), psth(PAIR[1])
best = int(np.argmax(dB['z_fr'][:, win_on].mean(1)))
for d, s in ((dB, PAIR[0]), (dR, PAIR[1])):
    cond = M.loc[s, 'condition'] if s in M.index else f"{log.loc[s, 'laser_color']} {int(str(log.loc[s, 'laser_freq']).split()[0])} Hz"
    a.plot(TC, smooth(d['rate_fr'][best], 3), color=COND_COL[cond], lw=1.3, label=f'{cond} ({s[10:]}, {d["n"]} trains)')
a.axvspan(0, 1000, color='0.94', zorder=-1)
for p in np.arange(0, 1000, 200): a.axvline(p, ymin=0.95, ymax=1, color='k', lw=1.2)
a.set(xlim=(-300, 1300), xlabel='ms from train onset', ylabel='spikes/s (MUA)'); a.legend(fontsize=9, frameon=False); sns.despine(ax=a)
a.set_title(f'E  Same day, same placement and fibre: blue vs red, frontal site {best + 1}', loc='left', fontweight='bold', fontsize=10.5)
# population: best frontal site per session, z
rows = {}
for s in M.index:
    if not os.path.exists(f'{RES}/mua_chunked/{s}.npz'): continue
    d = psth(s); b = int(np.argmax(d['z_fr'][:, win_on].mean(1)))
    rows[s] = smooth(d['z_fr'][b], 3)
for j, hz in enumerate((5, 40)):
    a = fig.add_subplot(g[2, 2 + j])
    for lab, sel, col in [('blue, responder', lambda s: M.loc[s, 'condition'] == f'blue {hz} Hz' and M.loc[s, 'fr_sig_sites'] > 0, COND_COL[f'blue {hz} Hz']),
                          ('blue, non-responder', lambda s: M.loc[s, 'condition'] == f'blue {hz} Hz' and M.loc[s, 'fr_sig_sites'] == 0, '0.55'),
                          ('red', lambda s: M.loc[s, 'condition'] == f'red {hz} Hz', COND_COL[f'red {hz} Hz'])]:
        Y = np.array([v for s, v in rows.items() if sel(s)])
        if not len(Y): continue
        mu, se = Y.mean(0), Y.std(0) / np.sqrt(len(Y))
        a.plot(TC, mu, color=col, lw=1.5, label=f'{lab} (n = {len(Y)})'); a.fill_between(TC, mu - se, mu + se, color=col, alpha=0.2, lw=0)
    a.axvspan(0, 1000, color='0.94', zorder=-1); a.axhline(0, color='0.5', lw=0.6)
    a.set(xlim=(-300, 1300), xlabel='ms from train onset', ylabel='z (best frontal site per session)'); a.legend(fontsize=8.5, frameon=False); sns.despine(ax=a)
    a.set_title(f"{'FG'[j]}  Population, {hz} Hz (mean ± SEM)", loc='left', fontweight='bold', fontsize=10.5)
fig.suptitle('Frontal MUA responses to AC optogenetic stimulation (blue light): examples, same-day red control and population averages',
             fontsize=13, x=0.02, ha='left')
fig.savefig(RES + '/figures/frontal_mua_examples.png', dpi=180, bbox_inches='tight')
print('done')
