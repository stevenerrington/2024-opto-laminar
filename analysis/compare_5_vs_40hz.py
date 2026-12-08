"""5 Hz vs 40 Hz blue AC stimulation, paired within day and fibre (same placement and light site; sessions of the same
frequency averaged). Measures: AC MUA drive (log2 train/baseline, best laser-probe site), AC driven (yes/no); frontal MUA
response (mean z 50-200 ms over significant sites), responder (>= 1 site), onset latency (half-peak, best site); frontal ERP
detection (best |t|, results/frontal_erp_session_detection.csv); frontal induced band power (median over channels, ERP removed,
results/lfp_bluered_penetration.csv); onset/sustained ratio of the MUA (0-200 ms vs 300-1000 ms, best site).
Tests: Wilcoxon signed-rank on pairs; exact McNemar (binomial on discordant pairs) for yes/no measures."""
import numpy as np, pandas as pd, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from matio import load_from_mat
from scipy.stats import wilcoxon, binomtest
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'; DATA = H + '/2025_macaque_opto'
C5, C40 = '#1f3f8f', '#5b9bd5'
sns.set_theme(style='ticks', context='paper', font_scale=1.12)
M = pd.read_csv(RES + '/mua_ac_stim_session_measures.csv'); M = M[M.condition.str.startswith('blue')].copy(); M['hz'] = M.condition.str.extract(r'(\d+)')[0].astype(int)
L = pd.read_csv(RES + '/latency_ac_vs_frontal.csv')[['session', 'frontal_lat_half', 'AC_lat_half']]
E = pd.read_csv(RES + '/frontal_erp_session_detection.csv'); E = E[E.probe == 'frontal'][['session', 'best_t', 'sig']].rename(columns={'best_t': 'erp_best_t', 'sig': 'erp_sig'})
E['erp_best_t'] = E.erp_best_t.abs()
PW = pd.read_csv(RES + '/lfp_bluered_penetration.csv'); PW = PW[(PW.role == 'recorded') & (PW.measure == 'induced') & (PW.feature.isin(['theta', 'alpha', 'beta', 'low gamma', 'high gamma']))]
PW = PW.pivot_table(index='session', columns='feature', values='db').add_prefix('fr_pow_').reset_index()
inc = pd.read_csv(RES + '/session_inclusion.csv').set_index('session')
# MUA time courses and onset/sustained ratios
WIN, BIN = (-500, 1300), 5; EDG = np.arange(WIN[0], WIN[1] + BIN, BIN); TC = EDG[:-1] + BIN / 2; BASE = TC < 0
curves, ratio = {}, []
for s in M.session:
    z = np.load(f'{RES}/mua_chunked/{s}.npz', allow_pickle=True); X = z['xings']
    on = load_from_mat(f'{DATA}/{s}.mat', variable_names=['opto_event'])['opto_event']['laserOnset_ms'].to_numpy(float)
    on = on[np.isfinite(on)]; on = on[(on + WIN[0] >= 0) & (on + WIN[1] <= z['n_ms'])]
    rate = np.array([np.histogram(np.concatenate([x[(x >= o + WIN[0]) & (x < o + WIN[1])] - o for o in on]), EDG)[0] / len(on) / (BIN / 1000) for x in X])
    zz = (rate - rate[:, BASE].mean(1, keepdims=True)) / (rate[:, BASE].std(1, keepdims=True) + 1e-9)
    lp = int(inc.loc[s, 'laser_probe']); ac, fr = np.arange(16) + 16 * (lp - 1), np.arange(16) + 16 * (2 - lp)
    acb = ac[np.argmax(zz[ac][:, (TC >= 0) & (TC < 1000)].mean(1))]; frb = fr[np.argmax(zz[fr][:, (TC >= 50) & (TC < 200)].mean(1))]
    curves[s] = dict(ac=zz[acb], fr=zz[frb])
    on_s = lambda v: v[(TC >= 0) & (TC < 200)].mean(); su = lambda v: v[(TC >= 300) & (TC < 1000)].mean()
    ratio.append(dict(session=s, ac_sustained_frac=su(zz[acb]) / (on_s(zz[acb]) + 1e-9), fr_onset_z=zz[frb][(TC >= 50) & (TC < 200)].mean(), fr_sustained_z=su(zz[frb])))
S = M.merge(L, on='session', how='left').merge(E, on='session', how='left').merge(PW, on='session', how='left').merge(pd.DataFrame(ratio), on='session')
S['fr_responder'] = S.fr_sig_sites > 0
num = ['ac_max_log2', 'fr_resp', 'frontal_lat_half', 'AC_lat_half', 'erp_best_t', 'ac_sustained_frac', 'fr_onset_z', 'fr_sustained_z'] + [c for c in S if c.startswith('fr_pow_')]
bools = ['ac_driven', 'fr_responder', 'erp_sig']
G = S.groupby(['date', 'fibre', 'hz']).agg({**{c: 'mean' for c in num}, **{c: 'max' for c in bools}, 'session': lambda v: '+'.join(x[20:] for x in v)}).reset_index()
W5 = G[G.hz == 5].set_index(['date', 'fibre']); W40 = G[G.hz == 40].set_index(['date', 'fibre']); idx = W5.index.intersection(W40.index)
W5, W40 = W5.loc[idx], W40.loc[idx]
pairs = pd.concat([W5.add_suffix('_5'), W40.add_suffix('_40')], axis=1).reset_index(); pairs.to_csv(RES + '/compare_5_vs_40hz_pairs.csv', index=False)
print(f'{len(idx)} day x fibre pairs ({len(set(d for d, _ in idx))} days)')
res = []
for c in num:
    a, b = W5[c], W40[c]; ok = a.notna() & b.notna()
    if ok.sum() >= 5:
        res.append(dict(measure=c, n=int(ok.sum()), median_5=a[ok].median(), median_40=b[ok].median(), median_diff_40_minus_5=(b[ok] - a[ok]).median(), p=wilcoxon(a[ok], b[ok]).pvalue))
for c in bools:
    a, b = W5[c].astype(bool), W40[c].astype(bool); n10, n01 = int((a & ~b).sum()), int((~a & b).sum())
    res.append(dict(measure=c, n=len(a), median_5=a.mean(), median_40=b.mean(), median_diff_40_minus_5=b.mean() - a.mean(),
                    p=binomtest(n01, n01 + n10).pvalue if n01 + n10 else 1.0, note=f'only 5 Hz: {n10}, only 40 Hz: {n01}'))
T = pd.DataFrame(res); T.to_csv(RES + '/compare_5_vs_40hz_tests.csv', index=False)
pd.set_option('display.width', 200); print(T.round(3).to_string(index=False))

# ---------------- figure ----------------
fig = plt.figure(figsize=(20, 9.5)); g = fig.add_gridspec(2, 5, wspace=0.42, hspace=0.45)
def paired(a, col, lab, title, letter):
    ax = fig.add_subplot(g[a]); x5, x40 = W5[col], W40[col]; ok = x5.notna() & x40.notna()
    for v5, v40 in zip(x5[ok], x40[ok]): ax.plot([0, 1], [v5, v40], color='0.7', lw=0.8)
    ax.scatter(np.zeros(ok.sum()), x5[ok], color=C5, s=22, zorder=3); ax.scatter(np.ones(ok.sum()), x40[ok], color=C40, s=22, zorder=3)
    ax.plot([0, 1], [x5[ok].median(), x40[ok].median()], color='k', lw=2.2, marker='_', ms=20, zorder=4)
    p = T.loc[T.measure == col, 'p'].iat[0]; ax.set(xticks=[0, 1], xticklabels=['5 Hz', '40 Hz'], xlim=(-0.4, 1.4), ylabel=lab); sns.despine(ax=ax)
    ax.set_title(f'{letter}  {title}\n    n = {ok.sum()}, p = {p:.2g}', loc='left', fontweight='bold', fontsize=10.5)
paired((0, 0), 'ac_max_log2', 'AC MUA drive (log2 train/baseline)', 'AC drive', 'A')
paired((0, 1), 'fr_resp', 'frontal MUA response (z, 50–200 ms)', 'Frontal MUA response', 'B')
paired((0, 2), 'frontal_lat_half', 'frontal latency (ms, half-peak)', 'Frontal latency', 'C')
paired((0, 3), 'erp_best_t', 'frontal ERP (best |t|)', 'Frontal ERP', 'D')
ax = fig.add_subplot(g[0, 4]); r = T.set_index('measure')
labs = {'ac_driven': 'AC driven', 'fr_responder': 'frontal MUA\nresponder', 'erp_sig': 'frontal ERP\nsignificant'}
xs = np.arange(3); ax.bar(xs - 0.2, [r.loc[k, 'median_5'] for k in labs], 0.38, color=C5, label='5 Hz'); ax.bar(xs + 0.2, [r.loc[k, 'median_40'] for k in labs], 0.38, color=C40, label='40 Hz')
for x, k in zip(xs, labs): ax.text(x, max(r.loc[k, 'median_5'], r.loc[k, 'median_40']) + 0.04, f"p = {r.loc[k, 'p']:.2g}", ha='center', fontsize=8.5)
ax.set(xticks=xs, xticklabels=list(labs.values()), ylim=(0, 1.05), ylabel='fraction of pairs'); ax.legend(fontsize=8.5, frameon=False); sns.despine(ax=ax)
ax.set_title('E  Proportions (McNemar)', loc='left', fontweight='bold', fontsize=10.5)
for j, (reg, lab) in enumerate((('ac', 'AC (best laser-probe site)'), ('fr', 'Frontal (best site)'))):
    ax = fig.add_subplot(g[1, 2 * j:2 * j + 2])
    for hz, col in ((5, C5), (40, C40)):
        ss = [s for d_, f_ in idx for s in S[(S.date == d_) & (S.fibre == f_) & (S.hz == hz)].session]
        Y = np.array([curves[s][reg] for s in ss]); Y = np.array([np.convolve(y, np.ones(3) / 3, 'same') for y in Y]); mu, se = Y.mean(0), Y.std(0) / np.sqrt(len(Y))
        ax.plot(TC, mu, color=col, lw=1.4, label=f'{hz} Hz (n = {len(Y)} sessions)'); ax.fill_between(TC, mu - se, mu + se, color=col, alpha=0.2, lw=0)
    ax.axvspan(0, 1000, color='0.95', zorder=-1); ax.axhline(0, color='0.6', lw=0.6); ax.set(xlim=(-300, 1300), xlabel='ms from train onset', ylabel='MUA (z)')
    ax.legend(fontsize=8.5, frameon=False); sns.despine(ax=ax); ax.set_title(f"{'FG'[j]}  {lab}: MUA, paired days", loc='left', fontweight='bold', fontsize=10.5)
ax = fig.add_subplot(g[1, 4]); bands = ['theta', 'alpha', 'beta', 'low gamma', 'high gamma']
dd = pd.DataFrame({b: W40[f'fr_pow_{b}'] - W5[f'fr_pow_{b}'] for b in bands}).melt(var_name='band', value_name='d')
sns.pointplot(data=dd, x='band', y='d', estimator=np.median, errorbar=('ci', 95), color='k', linestyle='none', ax=ax)
sns.stripplot(data=dd, x='band', y='d', color='0.6', size=3, alpha=0.6, ax=ax)
for i, b in enumerate(bands): ax.text(i, ax.get_ylim()[1] * 0.92, f"p={T.set_index('measure').loc[f'fr_pow_{b}', 'p']:.2f}", ha='center', fontsize=7.5)
ax.axhline(0, color='0.6', lw=0.6); ax.set(xlabel='', ylabel='frontal induced power, 40 − 5 Hz (dB)'); ax.tick_params(axis='x', labelrotation=30); sns.despine(ax=ax)
ax.set_title('H  Frontal induced power (40 − 5 Hz)', loc='left', fontweight='bold', fontsize=10.5)
fig.suptitle(f'5 Hz vs 40 Hz blue AC stimulation, paired within day and fibre ({len(idx)} pairs, {len(set(d for d, _ in idx))} days)', fontsize=13, x=0.02, ha='left')
fig.savefig(RES + '/figures/compare_5_vs_40hz.png', dpi=180, bbox_inches='tight')

# ---------------- figure 2: 5 Hz and 40 Hz shown separately ----------------
EP_T = np.arange(-1000, 1500); KT = EP_T[(EP_T >= -500) & (EP_T < 1300)]; TFF = np.geomspace(4, 80, 28)
fig, ax = plt.subplots(2, 4, figsize=(21, 8.5), gridspec_kw=dict(wspace=0.3, hspace=0.42))
for i, (hz, col) in enumerate(((5, C5), (40, C40))):
    ss = [s for d_, f_ in idx for s in S[(S.date == d_) & (S.fibre == f_) & (S.hz == hz)].session]
    for j, (reg, lab) in enumerate((('ac', 'AC MUA (best laser-probe site)'), ('fr', 'Frontal MUA (best site)'))):
        a = ax[i, j]; Y = np.array([np.convolve(curves[s][reg], np.ones(3) / 3, 'same') for s in ss]); mu, se = Y.mean(0), Y.std(0) / np.sqrt(len(Y))
        a.plot(TC, mu, color=col, lw=1.3); a.fill_between(TC, mu - se, mu + se, color=col, alpha=0.25, lw=0)
        a.axvspan(0, 1000, color='0.95', zorder=-1); a.axhline(0, color='0.6', lw=0.6)
        for p in np.arange(0, 1000, 1000 / hz): a.axvline(p, ymin=0.96, ymax=1, color='k', lw=0.4 if hz == 40 else 1.4)
        a.set(xlim=(-300, 1300), ylabel='MUA (z)', xlabel='ms from train onset' if i else ''); sns.despine(ax=a)
        a.set_title(f"{'ABCD'[j] if i == 0 else 'EFGH'[j]}  {hz} Hz · {lab}\n    mean ± SEM, n = {len(ss)} sessions", loc='left', fontweight='bold', fontsize=10.5)
    E2 = [np.load(f'{RES}/lfp_pairs/{s}.npz') for s in ss]
    a = ax[i, 2]; Y = np.array([e['erp_rms_z'] for e in E2]); mu, se = Y.mean(0), Y.std(0) / np.sqrt(len(Y))
    a.plot(KT, mu, color=col, lw=1.3); a.fill_between(KT, mu - se, mu + se, color=col, alpha=0.25, lw=0); a.axvspan(0, 1000, color='0.95', zorder=-1); a.axhline(0, color='0.6', lw=0.6)
    a.set(xlim=(-300, 1300), ylabel='frontal ERP strength (RMS, z)', xlabel='ms from train onset' if i else ''); sns.despine(ax=a)
    a.set_title(f"{'C' if i == 0 else 'G'}  {hz} Hz · Frontal evoked LFP", loc='left', fontweight='bold', fontsize=10.5)
    a = ax[i, 3]; Y = np.array([e['tf_db'] for e in E2]).mean(0)
    im = a.pcolormesh(KT, TFF, Y, cmap='RdBu_r', vmin=-1.5, vmax=1.5, shading='auto', rasterized=True); a.set_yscale('log')
    a.set_yticks([4, 8, 16, 32, 64]); a.set_yticklabels([4, 8, 16, 32, 64]); a.axvline(0, color='k', lw=0.6); a.axvline(1000, color='k', lw=0.6, ls='--')
    a.set(xlim=(-300, 1300), ylabel='Hz', xlabel='ms from train onset' if i else ''); fig.colorbar(im, ax=a, fraction=0.05, pad=0.02, label='dB')
    a.set_title(f"{'D' if i == 0 else 'H'}  {hz} Hz · Frontal induced power (ERP removed)", loc='left', fontweight='bold', fontsize=10.5)
fig.suptitle(f'5 Hz (top) and 40 Hz (bottom) blue AC stimulation, same days and fibres ({len(idx)} pairs, {len(set(d for d, _ in idx))} days); ticks = light pulses',
             fontsize=13, x=0.02, ha='left')
fig.savefig(RES + '/figures/compare_5_vs_40hz_separate.png', dpi=180, bbox_inches='tight')
