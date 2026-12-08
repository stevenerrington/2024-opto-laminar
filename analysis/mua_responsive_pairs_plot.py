"""MUA in the sessions with responsive AC and frontal sites (results/mua_responsive_pairs.csv).
Each panel: mean z (2 ms bins, 3-bin smoothing, baseline -500 to 0 ms) across the session's responsive AC (laser-probe) sites
and responsive frontal sites, aligned to train onset; thin lines = individual sites. Last panel: average over sessions."""
import numpy as np, pandas as pd, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from matio import load_from_mat
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'; DATA = H + '/2025_macaque_opto'
WIN, BIN = (-300, 1300), 2; EDGES = np.arange(WIN[0], WIN[1] + BIN, BIN); TC = EDGES[:-1] + BIN / 2; BASE = TC < 0
REG = {'AC': '#2563c9', 'frontal': '#c8371e'}
sns.set_theme(style='ticks', context='paper', font_scale=1.0)
P = pd.read_csv(RES + '/mua_responsive_pairs.csv'); P = P[(P.n_ac > 0) & (P.n_fr > 0)].sort_values('n_pairs', ascending=False)
inc = pd.read_csv(RES + '/session_inclusion.csv').set_index('session')
sm = lambda v: np.convolve(v, np.ones(3) / 3, 'same')
def zpsth(s, chans):
    z = np.load(f'{RES}/mua_chunked/{s}.npz', allow_pickle=True); X, n_ms = z['xings'], z['n_ms']
    on = load_from_mat(f'{DATA}/{s}.mat', variable_names=['opto_event'])['opto_event']['laserOnset_ms'].to_numpy(float)
    on = on[np.isfinite(on)]; on = on[(on - 500 >= 0) & (on + WIN[1] <= n_ms)]
    out = []
    for c in chans:
        x = X[c]; r = np.histogram(np.concatenate([x[(x >= o + WIN[0]) & (x < o + WIN[1])] - o for o in on]), EDGES)[0] / len(on) / (BIN / 1000)
        out.append(sm((r - r[BASE].mean()) / (r[BASE].std() + 1e-9)))
    return np.array(out), len(on)
n = len(P); ncol = 5; nrow = int(np.ceil((n + 1) / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 2.9 * nrow), sharex=True); axes = axes.ravel()
pop = {'AC': {5: [], 40: []}, 'frontal': {5: [], 40: []}}
for a, r in zip(axes, P.itertuples()):
    lp = int(inc.loc[r.session, 'laser_probe']); hz = int(r.condition.split()[1])
    acc = [16 * (lp - 1) + int(x) - 1 for x in str(r.ac_sites).split()]; frc = [16 * (2 - lp) + int(x) - 1 for x in str(r.fr_sites).split()]
    (Za, ntr), (Zf, _) = zpsth(r.session, acc), zpsth(r.session, frc)
    a2 = a.twinx()                                            # frontal on its own scale (right axis)
    for Z, reg, ax_ in ((Za, 'AC', a), (Zf, 'frontal', a2)):
        if reg == 'frontal':
            for zz in Z: ax_.plot(TC, zz, color=REG[reg], lw=0.4, alpha=0.25)
        ax_.plot(TC, Z.mean(0), color=REG[reg], lw=1.3 if reg == 'frontal' else 0.9, alpha=1 if reg == 'frontal' else 0.75,
                 label=f'{reg} ({len(Z)} site{"s" if len(Z) > 1 else ""})')
        pop[reg][hz].append(Z.mean(0) / max(Z.mean(0)[(TC >= 0) & (TC < 300)].max(), 1e-9))
    mf = Zf.mean(0); a2.set_ylim(-2.5, max(np.percentile(mf, 99.8) * 1.3, 2)); a2.tick_params(axis='y', colors=REG['frontal'], labelsize=7)
    a2.spines['right'].set_color(REG['frontal']); a.tick_params(axis='y', colors=REG['AC'], labelsize=7)
    a.axvspan(0, 1000, color='0.94', zorder=-1); a.axhline(0, color='0.6', lw=0.5)
    for p in np.arange(0, 1000, 1000 / hz): a.axvline(p, ymin=0.96, ymax=1, color='k', lw=0.4 if hz == 40 else 1.2)
    a.set_ylim(-3, np.percentile(Za.mean(0), 99.8) * 1.15)
    a.set_title(f'{r.session[10:]} · {r.condition} · {r.fibre}\nAC {r.ac_sites} → {r.fr_area} {r.fr_sites}', fontsize=8.5, loc='left')
    h1, l1 = a.get_legend_handles_labels(); h2, l2 = a2.get_legend_handles_labels(); a.legend(h1 + h2, l1 + l2, fontsize=7, frameon=False, loc='upper right')
    a.spines['top'].set_visible(False); a2.spines['top'].set_visible(False)
a = axes[n]
for reg in ('AC', 'frontal'):
    for hz, ls in ((5, '-'), (40, '--')):
        Y = np.array(pop[reg][hz]); mu, se = Y.mean(0), Y.std(0) / np.sqrt(len(Y))
        a.plot(TC, mu, color=REG[reg], ls=ls, lw=1.4, label=f'{reg} {hz} Hz (n = {len(Y)})'); a.fill_between(TC, mu - se, mu + se, color=REG[reg], alpha=0.15, lw=0)
a.axvspan(0, 1000, color='0.94', zorder=-1); a.axhline(0, color='0.6', lw=0.5); a.set_title('All sessions (normalised to peak 0–300 ms)', fontsize=9, loc='left', fontweight='bold')
a.legend(fontsize=7, frameon=False); sns.despine(ax=a)
for a in axes[n + 1:]: a.axis('off')
for a in axes[-ncol:]: a.set_xlabel('ms from train onset')
for i in range(0, len(axes), ncol): axes[i].set_ylabel('AC MUA (z)', color=REG['AC'])
fig.suptitle(f'MUA in sessions with responsive AC and frontal sites ({n} blue sessions, {P.n_pairs.sum()} AC × frontal site pairs). Blue = AC mean (left axis); red = frontal mean, thin = single frontal sites (right axis)',
             fontsize=12, x=0.01, ha='left')
fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig(RES + '/figures/mua_responsive_pairs.png', dpi=170)
