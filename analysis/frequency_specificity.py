"""Does frequency-specific AC stimulation produce frequency-specific effects in AC and frontal cortex?
Two strict tests the power analyses did not cover:
 1. Inter-trial phase coherence (ITPC) at the stimulation frequency: do responses phase-lock to 5 / 40 Hz?
 2. AC-frontal coherence at the stimulation frequency itself (not broad bands), induced LFP (ERP removed).
Also: spectral peak at f_stim (dB above the local 1/f fit), and the post-train window (1100-1600 ms) to test whether
any entrainment outlasts the train.
Design: for each session, f_stim (5 or 40 Hz) is the "matched" frequency and the other (40 or 5 Hz) is the "unmatched"
control frequency measured in the SAME data - a within-session control for frequency specificity.
Windows: stim 200-1000 ms, baseline -900 to -100 ms, post 1100-1600 ms (500 ms, so 5 Hz has ~2.5 cycles: treat with care).
Bipolar LFP; frontal channels = responsive-site derivations where available, else all 15; AC = light-site derivations.
Cached per session in results/freqspec/."""
import numpy as np, pandas as pd, os, time, h5py
from matio import load_from_mat
from scipy.signal.windows import dpss
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'; DATA = H + '/2025_macaque_opto'
OUT = RES + '/freqspec'; os.makedirs(OUT, exist_ok=True)
EP = (-1000, 1700); T = np.arange(*EP)
WINS = {'base': (-900, -100), 'stim': (200, 1000), 'post': (1100, 1600)}
NW, NTAP = 3, 5
P = pd.read_csv(RES + '/mua_responsive_pairs.csv').set_index('session')
inc = pd.read_csv(RES + '/session_inclusion.csv').set_index('session')
log = pd.read_csv(RES + '/opto_log_curated.csv').set_index('session')
def derivs(sites): s = set(sites); return sorted({d for d in range(1, 16) if d in s or d + 1 in s})
def mt(x, L):
    """x: (trials, ch, L) -> complex (trials, ch, taper, freq) on a 1 Hz grid."""
    tap = dpss(L, NW, NTAP); x = x - x.mean(-1, keepdims=True)
    return np.fft.rfft(x[:, :, None, :] * tap, n=1000, axis=-1)
t0 = time.time(); n_done = 0
for s in P.index:
    out = f'{OUT}/{s}.npz'
    if os.path.exists(out): n_done += 1; continue
    if time.time() - t0 > 150: break
    f = f'{DATA}/{s}.mat'
    with h5py.File(f, 'r') as h: lfp = h['lfp'][()].T.astype(float)
    on = load_from_mat(f, variable_names=['opto_event'])['opto_event']['laserOnset_ms'].to_numpy(float); on = on[np.isfinite(on)]
    on = on[(on + EP[0] >= 0) & (on + EP[1] <= lfp.shape[1])]
    if len(on) < 10: continue
    lp = int(inc.loc[s, 'laser_probe']); r = P.loc[s]; both = r.n_ac > 0 and r.n_fr > 0
    L_ = log.loc[s]; ls = L_.val_light_site
    acd = derivs([int(v) for v in str(r.ac_sites).split()]) if both else (derivs([int(np.floor(ls)), int(np.ceil(ls))]) if np.isfinite(ls) else list(range(1, 16)))
    frd = derivs([int(v) for v in str(r.fr_sites).split()]) if both else list(range(1, 16))
    bip = {k: np.diff(lfp[np.arange(16) + 16 * (k - 1)], axis=0) for k in (1, 2)}
    ep = lambda k, ds: np.stack([bip[k][[d - 1 for d in ds], int(round(o)) + EP[0]:int(round(o)) + EP[1]] for o in on])
    Ac, Fr = ep(lp, acd), ep(3 - lp, frd)
    res = dict(n_trains=len(on), ac_derivs=np.array(acd), fr_derivs=np.array(frd), pair=both)
    for wn, (a, b) in WINS.items():
        i0, L = int(np.flatnonzero(T == a)[0]), b - a
        A, F = Ac[:, :, i0:i0 + L], Fr[:, :, i0:i0 + L]
        Xa, Xf = mt(A, L), mt(F, L)                                   # (trials, ch, taper, freq)
        for nm, X in (('ac', Xa), ('fr', Xf)):
            ph = X / (np.abs(X) + 1e-20)
            res[f'{wn}_{nm}_itpc'] = np.abs(ph.mean(0)).mean((0, 1)).astype(np.float32)        # over trials, then ch+taper
            res[f'{wn}_{nm}_pow'] = (np.abs(X) ** 2).mean((0, 1, 2)).astype(np.float32)
        # induced (ERP removed) coherence AC x frontal, averaged over channel pairs
        Ai, Fi = A - A.mean(0, keepdims=True), F - F.mean(0, keepdims=True)
        Ya, Yf = mt(Ai, L), mt(Fi, L)
        co = []
        for i in range(Ya.shape[1]):
            for j in range(Yf.shape[1]):
                sab = (Ya[:, i] * np.conj(Yf[:, j])).mean((0, 1)); saa = (np.abs(Ya[:, i]) ** 2).mean((0, 1)); sbb = (np.abs(Yf[:, j]) ** 2).mean((0, 1))
                co.append(np.abs(sab) / np.sqrt(saa * sbb + 1e-20))
        res[f'{wn}_coh'] = np.mean(co, 0).astype(np.float32)
        res[f'{wn}_n_pairs'] = len(co)
    res['freqs'] = np.fft.rfftfreq(1000, 1e-3)[:161].astype(np.float32)
    for k in list(res):
        if isinstance(res[k], np.ndarray) and res[k].ndim == 1 and res[k].size == 501: res[k] = res[k][:161]
    np.savez_compressed(out, **res); n_done += 1
print(f'{n_done} of {len(P)} sessions cached ({time.time() - t0:.0f} s)')

# ---------------- analysis ----------------
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from scipy.stats import wilcoxon, mannwhitneyu
sns.set_theme(style='ticks', context='paper', font_scale=1.12)
M = pd.read_csv(RES + '/mua_ac_stim_session_measures.csv').set_index('session')
FQ = np.arange(161)
def pk(v, f, half=2):                     # value at f minus the local 1/f shoulder (f +/- 3-6 Hz), in dB for power
    sh = np.r_[v[max(f - 6, 0):f - half], v[f + half + 1:f + 7]]
    return v[f], np.nanmean(sh)
rows, store = [], {}
for s in P.index:
    fp = f'{OUT}/{s}.npz'
    if not os.path.exists(fp): continue
    z = np.load(fp); cond = M.loc[s, 'condition']; hz = int(cond.split()[1]); other = 40 if hz == 5 else 5
    r = dict(session=s, date=M.loc[s, 'date'], condition=cond, color=cond.split()[0], hz=hz, n_trains=int(z['n_trains']), pair=bool(z['pair']))
    for nm in ('ac', 'fr'):
        for wn in ('base', 'stim', 'post'):
            r[f'{nm}_itpc_{wn}'] = float(z[f'{wn}_{nm}_itpc'][hz]); r[f'{nm}_itpc_un_{wn}'] = float(z[f'{wn}_{nm}_itpc'][other])
        r[f'{nm}_itpc_gain'] = r[f'{nm}_itpc_stim'] - r[f'{nm}_itpc_base']                 # matched frequency
        r[f'{nm}_itpc_gain_un'] = r[f'{nm}_itpc_un_stim'] - r[f'{nm}_itpc_un_base']        # unmatched control frequency
        r[f'{nm}_itpc_gain_post'] = r[f'{nm}_itpc_post'] - r[f'{nm}_itpc_base']
        a, sh = pk(z[f'stim_{nm}_pow'], hz); r[f'{nm}_peak_db'] = 10 * np.log10(a / sh)
        a, sh = pk(z[f'stim_{nm}_pow'], other); r[f'{nm}_peak_db_un'] = 10 * np.log10(a / sh)
    for wn in ('base', 'stim', 'post'):
        r[f'coh_{wn}'] = float(z[f'{wn}_coh'][hz]); r[f'coh_un_{wn}'] = float(z[f'{wn}_coh'][other])
    r['coh_gain'] = r['coh_stim'] - r['coh_base']; r['coh_gain_un'] = r['coh_un_stim'] - r['coh_un_base']; r['coh_gain_post'] = r['coh_post'] - r['coh_base']
    rows.append(r); store[s] = {k: z[k] for k in z.files if z[k].ndim == 1 and z[k].size == 161}
R = pd.DataFrame(rows); R.to_csv(RES + '/frequency_specificity_sessions.csv', index=False)
B = R[R.color == 'blue']; RD = R[R.color == 'red']
print(f'blue n = {len(B)} (5 Hz {sum(B.hz == 5)}, 40 Hz {sum(B.hz == 40)}), red n = {len(RD)}')
res = []
for nm, lab in (('ac', 'AC'), ('fr', 'frontal')):
    for hz in (5, 40, 'both'):
        d = B if hz == 'both' else B[B.hz == hz]
        g, gu = d[f'{nm}_itpc_gain'], d[f'{nm}_itpc_gain_un']
        res.append(dict(signal=lab, hz=hz, n=len(d), itpc_gain=g.median(), p_vs0=wilcoxon(g).pvalue, itpc_gain_unmatched=gu.median(),
                        p_matched_vs_unmatched=wilcoxon(g, gu).pvalue, peak_db=d[f'{nm}_peak_db'].median(), p_peak=wilcoxon(d[f'{nm}_peak_db']).pvalue,
                        post_gain=d[f'{nm}_itpc_gain_post'].median(), p_post=wilcoxon(d[f'{nm}_itpc_gain_post']).pvalue))
for hz in (5, 40, 'both'):
    d = B if hz == 'both' else B[B.hz == hz]
    res.append(dict(signal='AC-frontal coherence', hz=hz, n=len(d), itpc_gain=d.coh_gain.median(), p_vs0=wilcoxon(d.coh_gain).pvalue,
                    itpc_gain_unmatched=d.coh_gain_un.median(), p_matched_vs_unmatched=wilcoxon(d.coh_gain, d.coh_gain_un).pvalue,
                    peak_db=np.nan, p_peak=np.nan, post_gain=d.coh_gain_post.median(), p_post=wilcoxon(d.coh_gain_post).pvalue))
TT = pd.DataFrame(res); TT.to_csv(RES + '/frequency_specificity_tests.csv', index=False)
pd.set_option('display.width', 240); print(TT.round(4).to_string(index=False))
for nm, lab in (('ac', 'AC'), ('fr', 'frontal')):
    print(f'{lab} ITPC gain blue vs red: p = {mannwhitneyu(B[f"{nm}_itpc_gain"], RD[f"{nm}_itpc_gain"]).pvalue:.3g} '
          f'(blue {B[f"{nm}_itpc_gain"].median():+.3f}, red {RD[f"{nm}_itpc_gain"].median():+.3f})')
print('coherence gain blue vs red: p =', round(mannwhitneyu(B.coh_gain, RD.coh_gain).pvalue, 3))
fr_pair = B[B.pair]; print(f'frontal ITPC gain, pair sessions only (n = {len(fr_pair)}): {fr_pair.fr_itpc_gain.median():+.3f}, p = {wilcoxon(fr_pair.fr_itpc_gain).pvalue:.3g}')

# ---------------- figure ----------------
R['responder'] = R.session.map(M.fr_sig_sites) > 0
CH = {5: '#1f3f8f', 40: '#5b9bd5'}; RCH = {5: '#b2182b', 40: '#f4a582'}
fig = plt.figure(figsize=(21, 10)); g = fig.add_gridspec(2, 4, wspace=0.34, hspace=0.46)
def spec(ax, key, lab, letter, ylim=None, base_key=None):
    for hz, col, cols in ((5, CH[5], 'blue'), (40, CH[40], 'blue'), (5, RCH[5], 'red'), (40, RCH[40], 'red')):
        ss = R[(R.hz == hz) & (R.color == cols)].session
        Y = np.array([store[s][key] - (store[s][base_key] if base_key else 0) for s in ss if s in store])
        if len(Y) < 3: continue
        mu, se = Y.mean(0), Y.std(0) / np.sqrt(len(Y))
        ax.plot(FQ, mu, color=col, lw=1.5, ls='-' if cols == 'blue' else '--', label=f'{cols} {hz} Hz (n = {len(Y)})')
        ax.fill_between(FQ, mu - se, mu + se, color=col, alpha=0.18, lw=0)
    for f in (5, 40): ax.axvline(f, color='0.75', lw=0.8, ls=':')
    ax.axhline(0, color='0.6', lw=0.6); ax.set(xlim=(2, 60), xlabel='Hz', ylabel=lab)
    if ylim: ax.set_ylim(*ylim)
    ax.legend(fontsize=7.5, frameon=False); sns.despine(ax=ax)
    ax.set_title(letter, loc='left', fontweight='bold', fontsize=10.5)
spec(fig.add_subplot(g[0, 0]), 'stim_ac_itpc', 'AC ITPC change (stim − baseline)', 'A  AC phase locking', base_key='base_ac_itpc')
spec(fig.add_subplot(g[0, 1]), 'stim_fr_itpc', 'frontal ITPC change', 'B  Frontal phase locking', ylim=(-0.03, 0.06), base_key='base_fr_itpc')
spec(fig.add_subplot(g[0, 2]), 'stim_coh', 'Δ AC–frontal coherence (induced)', 'C  AC–frontal coherence change', ylim=(-0.03, 0.05), base_key='base_coh')
a = fig.add_subplot(g[0, 3]); d = R[R.color == 'blue'].melt(id_vars=['session', 'hz'], value_vars=['ac_itpc_gain', 'ac_itpc_gain_un'], var_name='f', value_name='v')
d['f'] = d.f.map({'ac_itpc_gain': 'matched\n(f stim)', 'ac_itpc_gain_un': 'unmatched\n(other f)'})
sns.boxplot(data=d, x='f', y='v', hue='hz', palette=CH, showfliers=False, boxprops=dict(alpha=0.4), linewidth=0.8, ax=a)
sns.stripplot(data=d, x='f', y='v', hue='hz', palette=CH, dodge=True, size=2.8, ax=a, legend=False)
a.axhline(0, color='0.6', lw=0.6); a.set(xlabel='', ylabel='AC ITPC change'); a.legend(title='stim', fontsize=8, frameon=False); sns.despine(ax=a)
a.set_title('D  AC: matched vs unmatched frequency\n    (both p < 1e-6)', loc='left', fontweight='bold', fontsize=10.5)
for j, (hz, ttl) in enumerate(((5, '5 Hz (theta)'), (40, '40 Hz (gamma)'))):
    a = fig.add_subplot(g[1, j]); d = R[(R.hz == hz)].copy()
    d['grp'] = np.where(d.color == 'red', 'red', np.where(d.responder, 'blue, MUA responder', 'blue, non-responder'))
    sns.stripplot(data=d, x='grp', y='fr_itpc_gain', order=['blue, MUA responder', 'blue, non-responder', 'red'],
                  hue='grp', hue_order=['blue, MUA responder', 'blue, non-responder', 'red'], palette={'blue, MUA responder': CH[hz], 'blue, non-responder': '0.6', 'red': RCH[hz]}, size=6, jitter=0.18, legend=False, ax=a)
    for i, gname in enumerate(['blue, MUA responder', 'blue, non-responder', 'red']):
        v = d[d.grp == gname].fr_itpc_gain
        if len(v): a.plot([i - 0.28, i + 0.28], [v.median()] * 2, color='k', lw=2)
    a.axhline(0, color='0.6', lw=0.6); a.set(xlabel='', ylabel='frontal ITPC change at f stim'); a.tick_params(axis='x', labelrotation=18); sns.despine(ax=a)
    sub = d[(d.color == 'blue') & d.responder]
    p = wilcoxon(sub.fr_itpc_gain).pvalue if len(sub) >= 5 else np.nan
    a.set_title(f"{'EF'[j]}  Frontal phase locking, {ttl}\n    responders: {sub.fr_itpc_gain.median():+.3f}, p = {p:.3g}", loc='left', fontweight='bold', fontsize=10.5)
a = fig.add_subplot(g[1, 2]); d = R[R.color == 'blue'].melt(id_vars=['session', 'hz'], value_vars=['coh_gain', 'coh_gain_un'], var_name='f', value_name='v')
d['f'] = d.f.map({'coh_gain': 'matched', 'coh_gain_un': 'unmatched'})
sns.pointplot(data=d, x='f', y='v', hue='hz', palette=CH, estimator=np.median, errorbar=('ci', 95), dodge=0.3, linestyle='none', markersize=5, ax=a)
a.axhline(0, color='0.6', lw=0.6); a.set(xlabel='', ylabel='Δ AC–frontal coherence'); a.legend(title='stim', fontsize=8, frameon=False); sns.despine(ax=a)
a.set_title('G  Coherence: matched vs unmatched\n    5 Hz matched p = 0.03 (vs red p = 0.015)', loc='left', fontweight='bold', fontsize=10.5)
a = fig.add_subplot(g[1, 3]); d = R[R.color == 'blue'].melt(id_vars=['session', 'hz'], value_vars=['ac_itpc_gain', 'ac_itpc_gain_post'], var_name='w', value_name='v')
d['w'] = d.w.map({'ac_itpc_gain': 'during train\n200–1000 ms', 'ac_itpc_gain_post': 'after train\n1100–1600 ms'})
sns.pointplot(data=d, x='w', y='v', hue='hz', palette=CH, estimator=np.median, errorbar=('ci', 95), dodge=0.3, linestyle='none', markersize=5, ax=a)
a.axhline(0, color='0.6', lw=0.6); a.set(xlabel='', ylabel='AC ITPC change'); a.legend(title='stim', fontsize=8, frameon=False); sns.despine(ax=a)
a.set_title('H  AC: does phase locking outlast the train?\n    5 Hz +0.10, 40 Hz +0.02 (both p < .001)', loc='left', fontweight='bold', fontsize=10.5)
fig.suptitle('Frequency specificity: phase locking at the stimulation frequency and AC–frontal coherence (bipolar LFP; within-session unmatched frequency as control)',
             fontsize=13, x=0.02, ha='left', y=1.0)
fig.savefig(RES + '/figures/frequency_specificity.png', dpi=180, bbox_inches='tight')
