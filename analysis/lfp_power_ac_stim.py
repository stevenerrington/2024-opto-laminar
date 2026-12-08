"""LFP power during AC optogenetic stimulation: example session (raw LFP + time-frequency) and statistics over
every penetration and bipolar channel. Inputs: results/lfp_bandpower/ (lfp_bandpower_extract.py), results/tf_ac_stim/
(ac_stim_timefreq.ipynb), raw .mat LFP, validated log results/opto_log_curated.csv.
Channel test: Wilcoxon signed-rank across trains on log band power (stim 200-700 ms vs baseline -600 to -100 ms),
BH-FDR across 15 channels x 5 bands within each penetration. Penetration value: median dB over good channels.
Group test: penetrations averaged within day, Wilcoxon vs 0 per condition, Holm across bands within role x measure x condition."""
import numpy as np, pandas as pd, h5py, os, glob, re
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from matio import load_from_mat
from scipy.stats import wilcoxon, mannwhitneyu
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'; DATA = H + '/2025_macaque_opto'
BANDS = ['theta', 'alpha', 'beta', 'low gamma', 'high gamma']
BAND_LAB = ['θ\n4–9', 'α\n8–13', 'β\n13–30', 'low γ\n30–60', 'high γ\n60–150']
COND_ORDER = ['blue 5 Hz', 'blue 40 Hz', 'red 5 Hz', 'red 40 Hz']
COND_COL = {'blue 5 Hz': '#08519c', 'blue 40 Hz': '#6baed6', 'red 5 Hz': '#a50f15', 'red 40 Hz': '#fb6a4a'}
ROLE_LAB = {'laser': 'AC (laser probe)', 'recorded': 'Frontal (recorded probe)'}
EXAMPLE = {'blue 5 Hz': 'troy-opto-2021-09-03b', 'blue 40 Hz': 'troy-opto-2021-09-03a'}   # same day, placement and fibre (loc1)
sns.set_theme(style='ticks', context='paper', font_scale=1.15)

def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n); prev = 1.0
    for rank, i in reversed(list(enumerate(o, 1))): prev = min(prev, p[i] * n / rank); q[i] = prev
    return q
def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); n = len(p); adj = np.empty(n); run = 0
    for rank, i in enumerate(o): run = max(run, min(1, (n - rank) * p[i])); adj[i] = run
    return adj

# ---------------- channel and penetration statistics ----------------
log = pd.read_csv(RES + '/opto_log_curated.csv').set_index('session')
rows = []
for f in sorted(glob.glob(RES + '/lfp_bandpower/*.npz')):
    s = os.path.basename(f)[:-4]; z = np.load(f); L = log.loc[s]; lp = int(L.val_laser_probe)
    cond = f"{L.laser_color} {int(str(L.laser_freq).split()[0])} Hz"
    for k in (1, 2):
        role = 'laser' if k == lp else 'recorded'; ok = z[f'p{k}_ok']
        for meas in ('total', 'induced'):
            b, st = z[f'p{k}_{meas}_band_base'], z[f'p{k}_{meas}_band_stim']          # (trials, 15, 5)
            for d in range(15):
                for j, band in enumerate(BANDS):
                    x, y = np.log10(st[:, d, j]), np.log10(b[:, d, j])
                    p = wilcoxon(x, y).pvalue if np.any(x != y) else 1.0
                    rows.append(dict(session=s, date=L.date, condition=cond, fibre=L.laser_depth, role=role, probe=k, deriv=d + 1,
                                     ok=bool(ok[d]), measure=meas, band=band, db=10 * np.log10(st[:, d, j].mean() / b[:, d, j].mean()),
                                     p=p, n_trains=b.shape[0]))
C = pd.DataFrame(rows)
C = C[C.ok].copy()
C['q'] = C.groupby(['session', 'probe', 'measure']).p.transform(bh)
C['sig'] = np.where(C.q < 0.05, np.sign(C.db), 0)
C.to_csv(RES + '/lfp_power_channel_stats.csv', index=False)
Pn = C.groupby(['session', 'date', 'condition', 'role', 'measure', 'band']).agg(db=('db', 'median'), frac_up=('sig', lambda v: np.mean(v > 0)),
                                                                                frac_down=('sig', lambda v: np.mean(v < 0)), n_ch=('db', 'size')).reset_index()
Pn.to_csv(RES + '/lfp_power_penetration.csv', index=False)
D = Pn.groupby(['date', 'condition', 'role', 'measure', 'band']).db.mean().reset_index()
T = []
for (role, meas, cond), g in D.groupby(['role', 'measure', 'condition']):
    ps, out = [], []
    for band in BANDS:
        v = g[g.band == band].db.values
        p = wilcoxon(v).pvalue if len(v) >= 5 and np.any(v != 0) else np.nan
        out.append(dict(role=role, measure=meas, condition=cond, band=band, n_days=len(v), median_db=np.median(v), p=p)); ps.append(p)
    pa = np.full(len(ps), np.nan); okp = ~np.isnan(ps); pa[okp] = holm(np.array(ps)[okp]) if okp.any() else []
    for o_, a in zip(out, pa): o_['p_holm'] = a
    T += out
T = pd.DataFrame(T)
# blue vs red at day level (same frequency)
for (role, meas, band, hz), g in D.assign(hz=D.condition.str.extract(r'(\d+) Hz')[0]).groupby(['role', 'measure', 'band', 'hz']):
    bl, rd = g[g.condition.str.startswith('blue')].db, g[g.condition.str.startswith('red')].db
    if len(rd) >= 3: T.loc[(T.role == role) & (T.measure == meas) & (T.band == band) & (T.condition == f'blue {hz} Hz'), 'p_blue_vs_red'] = mannwhitneyu(bl, rd).pvalue
T.to_csv(RES + '/lfp_power_day_tests.csv', index=False)
print(T[(T.measure == 'induced')].pivot_table(index=['role', 'condition'], columns='band', values='median_db').reindex(columns=BANDS).round(2).to_string())
print(T[(T.measure == 'induced')].pivot_table(index=['role', 'condition'], columns='band', values='p_holm').reindex(columns=BANDS).round(4).to_string())
print(T[(T.measure == 'total')].pivot_table(index=['role', 'condition'], columns='band', values='median_db').reindex(columns=BANDS).round(2).to_string())
print(T[(T.measure == 'total')].pivot_table(index=['role', 'condition'], columns='band', values='p_holm').reindex(columns=BANDS).round(4).to_string())
print(C.groupby(['role', 'measure', 'condition']).sig.agg(up=lambda v: np.mean(v > 0), down=lambda v: np.mean(v < 0)).round(3).to_string())
print('penetrations per condition:', Pn.drop_duplicates('session').condition.value_counts().to_dict(), 'days:', Pn.date.nunique(), 'channels:', C.drop_duplicates(['session', 'probe', 'deriv']).shape[0])

# ---------------- figure: example session (left) + statistics over all penetrations (right) ----------------
TFT = np.arange(-500, 1500, 5) + 2.5; FREQS = np.geomspace(3, 150, 40); TF_BASE = (TFT >= -500) & (TFT < -100)
def raw_epochs(s, probe, deriv, win=(-500, 1500)):
    f = f'{DATA}/{s}.mat'
    with h5py.File(f, 'r') as h: lfp = h['lfp'][()].T.astype(float)
    ch = np.arange(16) + 16 * (probe - 1); bip = lfp[ch[deriv]] - lfp[ch[deriv - 1]]      # derivation d = site d+1 - site d
    on = load_from_mat(f, variable_names=['opto_event'])['opto_event']['laserOnset_ms'].to_numpy(float); on = on[np.isfinite(on)]
    on = on[(on + win[0] >= 0) & (on + win[1] <= bip.size)]
    return np.arange(*win), np.stack([bip[int(round(o)) + win[0]:int(round(o)) + win[1]] for o in on])
fig = plt.figure(figsize=(19, 10.5))
gs = fig.add_gridspec(1, 2, width_ratios=[1.05, 1], wspace=0.2)
gl = gs[0].subgridspec(4, 2, hspace=0.42, wspace=0.12, height_ratios=[0.8, 1, 0.8, 1])
gr = gs[1].subgridspec(2, 2, hspace=0.38, wspace=0.12)
ex_info = {}
for j, (cond, s) in enumerate(EXAMPLE.items()):
    L = log.loc[s]; lp = int(L.val_laser_probe); rp = 3 - lp
    ac_d = int(np.floor(L.val_light_site))                                            # derivation spanning the light site
    cs = C[(C.session == s) & (C.role == 'recorded') & (C.measure == 'total')]
    fr_d = int(cs.assign(a=cs.db.abs()).groupby('deriv').a.median().idxmax())         # most modulated frontal derivation
    ex_info[cond] = (s, ac_d, fr_d)
    for i, (role, probe, d, regname) in enumerate([('laser', lp, ac_d, 'AC'), ('recorded', rp, fr_d, 'Frontal')]):
        t, X = raw_epochs(s, probe, d)
        a = fig.add_subplot(gl[2 * i, j]); rng = np.random.default_rng(1); pick = rng.choice(len(X), 3, replace=False)
        off = np.percentile(np.abs(X), 99) * 1.4
        for n, tr in enumerate(pick): a.plot(t, X[tr] + off * (n + 1), color='0.55', lw=0.5)
        a.plot(t, X.mean(0), color='k', lw=1.0)
        hz = int(cond.split()[1]); pulses = np.arange(0, 1000, 1000 / hz)
        a.vlines(pulses, -off * 0.9, -off * 0.7, color=COND_COL[cond], lw=0.8 if hz == 40 else 2)
        a.set_xlim(-500, 1500); a.set_yticks([]); sns.despine(ax=a, left=True)
        a.plot([1420, 1420], [off * 0.2, off * 0.2 + 100], color='k', lw=1.5); a.text(1440, off * 0.2 + 50, '100 µV', fontsize=8, va='center')
        a.set_title(f'{regname}, {cond}: raw bipolar LFP (sites {d}–{d + 1})\n3 single trains (grey) and mean of {len(X)} (black)', fontsize=10, loc='left')
        if i == 1: a.set_xlabel('')
        z = np.load(f'{RES}/tf_ac_stim/{s}.npz'); P = z[f'power_p{probe}'][d - 1]
        db = 10 * np.log10(P / P[:, TF_BASE].mean(1, keepdims=True))
        a2 = fig.add_subplot(gl[2 * i + 1, j]); v = 15 if role == 'laser' else 2
        m = a2.pcolormesh(TFT, FREQS, db, cmap='RdBu_r', vmin=-v, vmax=v, shading='auto', rasterized=True)
        a2.set_yscale('log'); a2.set_yticks([4, 8, 16, 30, 60, 120]); a2.set_yticklabels([4, 8, 16, 30, 60, 120]); a2.set_ylabel('Hz')
        a2.axvline(0, color='k', lw=0.8); a2.axvline(1000, color='k', lw=0.8, ls='--'); a2.set_xlim(-500, 1500)
        a2.set_title(f'{regname}: power vs baseline (same channel)', fontsize=10, loc='left')
        if j == 1: fig.colorbar(m, ax=a2, fraction=0.04, pad=0.02, label='dB')
        if i == 1: a2.set_xlabel('ms from train onset')
# right: penetration medians by band
for i, role in enumerate(['laser', 'recorded']):
    for j, meas in enumerate(['total', 'induced']):
        a = fig.add_subplot(gr[i, j]); d = Pn[(Pn.role == role) & (Pn.measure == meas)].copy()
        d['band'] = pd.Categorical(d.band.map(dict(zip(BANDS, BAND_LAB))), BAND_LAB)
        sns.boxplot(data=d, x='band', y='db', hue='condition', hue_order=COND_ORDER, palette=COND_COL, showfliers=False, width=0.75,
                    boxprops=dict(alpha=0.35), linewidth=0.8, ax=a, legend=False)
        sns.stripplot(data=d, x='band', y='db', hue='condition', hue_order=COND_ORDER, palette=COND_COL, dodge=True, size=2.6, ax=a,
                      legend=(i == 0 and j == 1))
        a.axhline(0, color='0.4', lw=0.7)
        lim = {'laser': (-3, 9) if meas == 'total' else (-2.5, 2.5), 'recorded': (-1.5, 1.5)}[role]; a.set_ylim(*lim)
        tt = T[(T.role == role) & (T.measure == meas)]
        for bi, band in enumerate(BANDS):
            for ci, cond in enumerate(COND_ORDER):
                r_ = tt[(tt.band == band) & (tt.condition == cond)]
                if len(r_) and r_.p_holm.iat[0] < 0.05:
                    p_ = r_.p_holm.iat[0]; a.text(bi + (ci - 1.5) * 0.19, lim[1] * 0.9, '***' if p_ < 0.001 else '**' if p_ < 0.01 else '*',
                                                  ha='center', fontsize=7, color=COND_COL[cond])
        a.set_xlabel(''); a.set_ylabel('dB (penetration median)' if j == 0 else '')
        a.set_title(f'{ROLE_LAB[role]}: {meas} power' + (' (ERP removed)' if meas == 'induced' else ''), fontsize=10.5, loc='left')
        a.tick_params(axis='x', labelsize=9); sns.despine(ax=a)
        if i == 0 and j == 1: a.legend(fontsize=8, frameon=False, loc='lower right', title=None, markerscale=2)
n_pen = Pn.drop_duplicates('session').condition.value_counts()
fig.text(0.53, 0.035, f"Each dot = one penetration (median over its bipolar channels); stim 200–700 ms vs baseline −600 to −100 ms; stimulation harmonics excluded.\n"
         f"n = {n_pen.get('blue 5 Hz',0)}/{n_pen.get('blue 40 Hz',0)}/{n_pen.get('red 5 Hz',0)}/{n_pen.get('red 40 Hz',0)} penetrations "
         f"(blue 5/blue 40/red 5/red 40 Hz), {Pn.date.nunique()} days. Stars: day-level Wilcoxon vs 0, Holm across bands (* < .05, ** < .01, *** < .001).",
         fontsize=9, ha='left', va='top', color='0.25')
fig.suptitle(f"LFP power during AC stimulation — example: {EXAMPLE['blue 5 Hz'][10:20]} (blue, superficial fibre)", fontsize=14, x=0.07, ha='left', y=0.98)
fig.savefig(RES + '/figures/lfp_power_ac_stim.png', dpi=200, bbox_inches='tight')
print('example channels', ex_info)
