"""Distribution of LFP effect sizes during AC stimulation, and examples of a strong and a weak effect.
Effect size = change in power at the stimulation frequency (dB, stim 200-700 ms vs baseline -600 to -100 ms), from
results/lfp_bluered_channel_stats.csv (lfp_power_blue_vs_red.py). Penetration effect = median over its bipolar channels;
best channel = the channel with the largest change. Also d_z (paired Cohen's d across trains, log power) per channel.
Red light gives the null distribution of the same statistic. Examples are blue penetrations at the 90th (strong) and
25th (weak) percentile of the penetration effect, 5 Hz, for each probe."""
import numpy as np, pandas as pd, h5py, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from matio import load_from_mat
from scipy.signal import fftconvolve
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'; DATA = H + '/2025_macaque_opto'
COND_ORDER = ['blue 5 Hz', 'blue 40 Hz', 'red 5 Hz', 'red 40 Hz']
COND_COL = {'blue 5 Hz': '#1f3f8f', 'blue 40 Hz': '#5b9bd5', 'red 5 Hz': '#b2182b', 'red 40 Hz': '#f4a582'}
ROLE_LAB = {'laser': 'AC (stimulated probe)', 'recorded': 'Frontal (recorded probe)'}
EX_COL = {'strong': '#1f3f8f', 'weak': '#7f8fbf'}
sns.set_theme(style='ticks', context='paper', font_scale=1.15)
log = pd.read_csv(RES + '/opto_log_curated.csv').set_index('session')
C = pd.read_csv(RES + '/lfp_bluered_channel_stats.csv')
C = C[(C.measure == 'total') & (C.feature == 'stim freq')]
# paired d_z per channel from the per-train cache
dz = []
for s, g in C.groupby('session'):
    z = np.load(f'{RES}/lfp_bandpower/{s}.npz'); lp = int(log.loc[s].val_laser_probe)
    for role, k in (('laser', lp), ('recorded', 3 - lp)):
        d = np.log10(z[f'p{k}_total_fstim_stim']) - np.log10(z[f'p{k}_total_fstim_base'])
        for ch in g[g.role == role].deriv: dz.append(dict(session=s, role=role, deriv=ch, dz=d[:, ch - 1].mean() / d[:, ch - 1].std(ddof=1)))
C = C.merge(pd.DataFrame(dz), on=['session', 'role', 'deriv'])
P = C.groupby(['session', 'date', 'condition', 'role']).agg(median_db=('db', 'median'), best_db=('db', 'max'), median_dz=('dz', 'median'),
                                                           best_dz=('dz', 'max'), best_ch=('db', lambda v: int(C.loc[v.idxmax(), 'deriv'])),
                                                           n_sig_up=('sig', lambda v: int(np.sum(v > 0)))).reset_index()
P.to_csv(RES + '/lfp_effect_size_penetration.csv', index=False)
# red null: 95th percentile of the red penetration effects
ex = {}
for role in ('laser', 'recorded'):
    b = P[(P.role == role) & (P.condition == 'blue 5 Hz')].sort_values('median_db').reset_index(drop=True)
    for lab, q in (('strong', 0.9), ('weak', 0.25)):
        ex[(role, lab)] = b.iloc[int(round(q * (len(b) - 1)))]
summ = P.groupby(['role', 'condition']).agg(n=('median_db', 'size'), median_db=('median_db', 'median'), q10=('median_db', lambda v: v.quantile(.1)),
                                            q90=('median_db', lambda v: v.quantile(.9)), median_best_db=('best_db', 'median'), median_dz=('median_dz', 'median'))
red_max = P[P.condition.str.startswith('red')].groupby('role').median_db.max()
summ['frac_above_red_max'] = [np.mean(P[(P.role == r) & (P.condition == c)].median_db > red_max[r]) for r, c in summ.index]
print(summ.round(2).to_string())
print({k: (v.session, round(v.median_db, 2), int(v.best_ch)) for k, v in ex.items()})

# ---------------- figure ----------------
TF_F = np.arange(2, 41, 1.0); WIN, PAD = (-500, 1500), 1000
def epochs(s, probe, deriv):
    f = f'{DATA}/{s}.mat'
    with h5py.File(f, 'r') as h: lfp = h['lfp'][()].T.astype(float)
    ch = np.arange(16) + 16 * (probe - 1); x = lfp[ch[deriv]] - lfp[ch[deriv - 1]]
    on = load_from_mat(f, variable_names=['opto_event'])['opto_event']['laserOnset_ms'].to_numpy(float); on = on[np.isfinite(on)]
    on = on[(on + WIN[0] - PAD >= 0) & (on + WIN[1] + PAD <= x.size)]
    return np.stack([x[int(round(o)) + WIN[0] - PAD:int(round(o)) + WIN[1] + PAD] for o in on])
def tf_db(X):
    out = []
    for f in TF_F:
        n = np.clip(f / 2, 3, 10); sd = n / (2 * np.pi * f); tt = np.arange(-4 * sd, 4 * sd, 1e-3)
        w = np.exp(2j * np.pi * f * tt) * np.exp(-tt ** 2 / (2 * sd ** 2)); w /= np.abs(w).sum()
        out.append((np.abs(fftconvolve(X, w[None], mode='same', axes=1)) ** 2).mean(0))
    Pw = np.array(out)[:, PAD:-PAD]; t = np.arange(*WIN)
    return t, 10 * np.log10(Pw / Pw[:, (t >= -500) & (t < -100)].mean(1, keepdims=True))
fig = plt.figure(figsize=(19, 11)); g = fig.add_gridspec(2, 4, width_ratios=[1.25, 1, 1, 1], wspace=0.42, hspace=0.45)
for ri, role in enumerate(('laser', 'recorded')):
    a = fig.add_subplot(g[ri, 0]); d = P[P.role == role]
    lo, hi = np.percentile(d.median_db, [0.5, 99.5]); bins = np.linspace(min(lo, -1), hi + 0.5, 30)
    for cond in COND_ORDER:
        v = d[d.condition == cond].median_db
        if cond.startswith('blue'): a.hist(v, bins=bins, color=COND_COL[cond], alpha=0.55, label=f'{cond} (n = {len(v)})')
        else: a.plot(v, np.full(len(v), -0.6 - 0.6 * (cond == 'red 40 Hz')), '|', ms=14, mew=2.2, color=COND_COL[cond], label=f'{cond} (n = {len(v)})')
    for lab in ('strong', 'weak'):
        e = ex[(role, lab)]; a.axvline(e.median_db, color='k', lw=1, ls='-' if lab == 'strong' else '--')
        a.text(e.median_db, a.get_ylim()[1] * 0.55, f' {lab}', fontsize=9, va='top', rotation=90)
    a.axvline(0, color='0.5', lw=0.7)
    a.set(xlabel='power change at the stim frequency (dB, median over channels)', ylabel='penetrations')
    a.set_title(f"{'AE'[ri]}  {ROLE_LAB[role]}: effect sizes", loc='left', fontweight='bold', fontsize=11)
    a.legend(fontsize=8, frameon=False, loc='upper right'); sns.despine(ax=a)
    for ci, lab in enumerate(('strong', 'weak')):
        e = ex[(role, lab)]; L = log.loc[e.session]; lp = int(L.val_laser_probe); k = lp if role == 'laser' else 3 - lp; ch = int(e.best_ch)
        X = epochs(e.session, k, ch); t = np.arange(*WIN); m = X.mean(0)[PAD:-PAD]
        sub = g[ri, 1 + ci].subgridspec(2, 1, height_ratios=[0.8, 1], hspace=0.12)
        a1 = fig.add_subplot(sub[0]); a1.plot(t, m - m[t < 0].mean(), color=EX_COL[lab], lw=1); a1.axvspan(0, 1000, color='0.93', zorder=-1)
        a1.set_xlim(*WIN); a1.set_xticklabels([]); a1.set_ylabel('µV'); sns.despine(ax=a1)
        a1.set_title(f"{'BCFG'[ri * 2 + ci]}  {lab.capitalize()}: {e.session[10:]} (sites {ch}–{ch + 1})\n"
                     f"    {e.median_db:+.1f} dB median · {e.best_db:+.1f} dB best · {e.n_sig_up}/15 ch", loc='left', fontweight='bold', fontsize=10)
        tt, D = tf_db(X); a2 = fig.add_subplot(sub[1]); v = 12 if role == 'laser' else 3
        im = a2.pcolormesh(tt[::5], TF_F, D[:, ::5], cmap='RdBu_r', vmin=-v, vmax=v, shading='auto', rasterized=True)
        a2.axvline(0, color='k', lw=0.7); a2.axvline(1000, color='k', lw=0.7, ls='--'); a2.set(ylabel='Hz', xlabel='ms from train onset')
        if ci == 1: fig.colorbar(im, ax=a2, fraction=0.05, pad=0.02, label='dB')
    # spectra of the two examples (best channel, stim vs baseline)
    a = fig.add_subplot(g[ri, 3])
    for lab in ('strong', 'weak'):
        e = ex[(role, lab)]; L = log.loc[e.session]; lp = int(L.val_laser_probe); k = lp if role == 'laser' else 3 - lp
        z = np.load(f'{RES}/lfp_bandpower/{e.session}.npz'); fq = z['freqs']; fm = (fq >= 1) & (fq <= 40)
        okidx = np.flatnonzero(z[f'p{k}_ok']); row = int(e.best_ch) - 1
        a.plot(fq[fm], 10 * np.log10(z[f'p{k}_total_psd_stim'][row][fm] / z[f'p{k}_total_psd_base'][row][fm]), color=EX_COL[lab], lw=1.6,
               ls='-' if lab == 'strong' else '--', label=f'{lab} ({e.session[10:]})')
    a.axhline(0, color='0.5', lw=0.7); a.axvline(5, color='0.7', ls=':', lw=0.8)
    a.set(xlabel='Hz', ylabel='power change (dB)', xlim=(1, 40)); a.legend(fontsize=8.5, frameon=False); sns.despine(ax=a)
    a.set_title(f"{'DH'[ri]}  Example spectra\n    (best channel, stim vs baseline)", loc='left', fontweight='bold', fontsize=11)
fig.suptitle('Effect sizes: power change at the stimulation frequency per penetration (red light = null), with strong (90th pct) and weak (25th pct) blue 5 Hz examples',
             fontsize=13, x=0.02, ha='left')
fig.savefig(RES + '/figures/lfp_effect_size_distribution.png', dpi=200, bbox_inches='tight')
