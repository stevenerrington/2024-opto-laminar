"""LFP evoked response and oscillatory activity in sessions with responsive AC and frontal MUA (results/mua_responsive_pairs.csv),
compared with blue sessions without a responsive pair and red sessions. Bipolar LFP.
Channels: derivations touching the responsive sites (pair sessions); all 15 derivations otherwise.
  ERP strength = RMS across the chosen frontal derivations of the trial-averaged LFP, z-scored to the -500..0 ms baseline.
  Frontal induced power (trains minus their mean ERP), Morlet 4-80 Hz, dB vs -500..-100 ms.
  AC-frontal coherence of the induced LFP (multitaper, NW = 2), stim 200-700 ms vs baseline -600..-100 ms, averaged over
  AC x frontal derivation pairs (up to 4 x 4, those nearest the responsive sites). Removing the ERP removes the stimulus-locked
  light artefact and evoked response, so a coherence change reflects trial-by-trial coupling.
Cached per session in results/lfp_pairs/."""
import numpy as np, pandas as pd, os, time, h5py
from matio import load_from_mat
from scipy.signal import fftconvolve
from scipy.signal.windows import dpss
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'; DATA = H + '/2025_macaque_opto'
OUT = RES + '/lfp_pairs'; os.makedirs(OUT, exist_ok=True)
EP = (-1000, 1500); T = np.arange(*EP); KEEP = (T >= -500) & (T < 1300)
TFF = np.geomspace(4, 80, 28); WL = 500; TAP = dpss(WL, 2, 3); NFFT = 1000; FQ = np.fft.rfftfreq(NFFT, 1e-3); FK = FQ <= 100
P = pd.read_csv(RES + '/mua_responsive_pairs.csv').set_index('session'); inc = pd.read_csv(RES + '/session_inclusion.csv').set_index('session')
def bank():
    out = []
    for f in TFF:
        n = np.clip(f / 2, 3, 8); sd = n / (2 * np.pi * f); tt = np.arange(-4 * sd, 4 * sd, 1e-3)
        w = np.exp(2j * np.pi * f * tt) * np.exp(-tt ** 2 / (2 * sd ** 2)); out.append(w / np.abs(w).sum())
    return out
BANK = bank()
def derivs(sites):           # derivation d (1-based) spans sites d and d+1
    s = set(sites); return sorted({d for d in range(1, 16) if d in s or d + 1 in s})
def coh(A, F, a0):           # A, F: (trials, ch, samples); window starting at index a0
    a = A[:, :, a0:a0 + WL]; f = F[:, :, a0:a0 + WL]
    a = a - a.mean(-1, keepdims=True); f = f - f.mean(-1, keepdims=True)
    Xa = np.fft.rfft(a[:, :, None] * TAP, n=NFFT, axis=-1)[..., FK]; Xf = np.fft.rfft(f[:, :, None] * TAP, n=NFFT, axis=-1)[..., FK]
    out = []
    for i in range(Xa.shape[1]):
        for j in range(Xf.shape[1]):
            Sab = (Xa[:, i] * np.conj(Xf[:, j])).mean((0, 1)); Saa = (np.abs(Xa[:, i]) ** 2).mean((0, 1)); Sbb = (np.abs(Xf[:, j]) ** 2).mean((0, 1))
            out.append(np.abs(Sab) / np.sqrt(Saa * Sbb))
    return np.mean(out, 0)
t0 = time.time()
for s, r in P.iterrows():
    out = f'{OUT}/{s}.npz'
    if os.path.exists(out): continue
    if time.time() - t0 > 150: break
    f = f'{DATA}/{s}.mat'
    with h5py.File(f, 'r') as h: lfp = h['lfp'][()].T.astype(float)
    on = load_from_mat(f, variable_names=['opto_event'])['opto_event']['laserOnset_ms'].to_numpy(float); on = on[np.isfinite(on)]
    on = on[(on + EP[0] >= 0) & (on + EP[1] <= lfp.shape[1])]
    lp = int(inc.loc[s, 'laser_probe']); both = r.n_ac > 0 and r.n_fr > 0
    acd = derivs([int(v) for v in str(r.ac_sites).split()]) if both else list(range(1, 16))
    frd = derivs([int(v) for v in str(r.fr_sites).split()]) if both else list(range(1, 16))
    bip = {k: np.diff(lfp[np.arange(16) + 16 * (k - 1)], axis=0) for k in (1, 2)}
    ep = lambda k, ds: np.stack([bip[k][[d - 1 for d in ds], int(round(o)) + EP[0]:int(round(o)) + EP[1]] for o in on])   # trials, ch, t
    Fr, Ac = ep(3 - lp, frd), ep(lp, acd)
    erp = Fr.mean(0); erp = erp - erp[:, (T >= -300) & (T < 0)].mean(1, keepdims=True); rms = np.sqrt((erp ** 2).mean(0))
    rms_z = (rms - rms[(T >= -500) & (T < 0)].mean()) / (rms[(T >= -500) & (T < 0)].std() + 1e-9)
    ind = Fr - Fr.mean(0, keepdims=True)
    pw = np.zeros((len(TFF), KEEP.sum()))
    for c in range(ind.shape[1]):
        for i, w in enumerate(BANK): pw[i] += (np.abs(fftconvolve(ind[:, c], w[None], mode='same', axes=1)) ** 2).mean(0)[KEEP]
    tk = T[KEEP]; db = 10 * np.log10(pw / pw[:, (tk >= -500) & (tk < -100)].mean(1, keepdims=True))
    Ai = Ac - Ac.mean(0, keepdims=True)
    pick = lambda arr, ds: arr[:, np.linspace(0, len(ds) - 1, min(4, len(ds))).round().astype(int)]
    Ai4, Fi4 = pick(Ai, acd), pick(ind, frd)
    cb, cs = coh(Ai4, Fi4, int(np.flatnonzero(T == -600)[0])), coh(Ai4, Fi4, int(np.flatnonzero(T == 200)[0]))
    np.savez_compressed(out, erp_rms_z=rms_z[KEEP].astype(np.float32), tf_db=db.astype(np.float32), coh_base=cb.astype(np.float32), coh_stim=cs.astype(np.float32),
                        n_trains=len(on), pair_set='responsive' if both else 'all', best_erp=erp[np.argmax(np.abs(erp[:, (T >= 50) & (T < 250)]).max(1))][KEEP].astype(np.float32))
done = sum(os.path.exists(f'{OUT}/{s}.npz') for s in P.index); print(f'{done} of {len(P)} cached ({time.time() - t0:.0f} s)')

# ---------------- analysis + figure ----------------
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from scipy.stats import wilcoxon, mannwhitneyu
sns.set_theme(style='ticks', context='paper', font_scale=1.12)
M = pd.read_csv(RES + '/mua_ac_stim_session_measures.csv').set_index('session')
tk = T[KEEP]; fq = FQ[FK]
BANDS = {'θ 4–8': (4, 8), 'α 8–13': (8, 13), 'β 13–30': (13, 30), 'γ 30–80': (30, 80)}
GC = {'blue, responsive pair': '#1f3f8f', 'blue, no responsive pair': '0.55', 'red': '#c0392b'}
rows, D = [], {}
for s in P.index:
    z = np.load(f'{OUT}/{s}.npz'); cond = M.loc[s, 'condition']
    grp = 'blue, responsive pair' if str(z['pair_set']) == 'responsive' else ('red' if cond.startswith('red') else 'blue, no responsive pair')
    D[s] = dict(grp=grp, **{k: z[k] for k in ('erp_rms_z', 'tf_db', 'coh_base', 'coh_stim', 'best_erp')})
    r = dict(session=s, condition=cond, group=grp, erp_peak_z=z['erp_rms_z'][(tk >= 50) & (tk < 250)].max(), erp_peak_lat=tk[(tk >= 50) & (tk < 250)][np.argmax(z['erp_rms_z'][(tk >= 50) & (tk < 250)])])
    w = (tk >= 200) & (tk < 700)
    for b, (lo, hi) in BANDS.items():
        r[f'pow {b}'] = z['tf_db'][(TFF >= lo) & (TFF < hi)][:, w].mean()
        fm = (fq >= lo) & (fq < hi); r[f'dcoh {b}'] = (z['coh_stim'][fm] - z['coh_base'][fm]).mean()
    rows.append(r)
R = pd.DataFrame(rows); R.to_csv(RES + '/lfp_erp_osc_pairs_sessions.csv', index=False)
print(R.groupby('group')[['erp_peak_z', 'erp_peak_lat'] + [c for c in R if c.startswith('pow') or c.startswith('dcoh')]].median().round(3).T.to_string())
gp, gn, gr = (R[R.group == g] for g in GC)
for c in ['erp_peak_z'] + [c for c in R if c.startswith('pow') or c.startswith('dcoh')]:
    print(f'{c:12s} pair vs 0 p={wilcoxon(gp[c]).pvalue:.3g} | pair vs no-pair p={mannwhitneyu(gp[c], gn[c]).pvalue:.3g} | blue(all) vs red p={mannwhitneyu(pd.concat([gp[c], gn[c]]), gr[c]).pvalue:.3g}')
fig = plt.figure(figsize=(20, 9.5)); g = fig.add_gridspec(2, 4, wspace=0.34, hspace=0.42)
a = fig.add_subplot(g[0, 0:2])
for grp in GC:
    Y = np.array([d['erp_rms_z'] for d in D.values() if d['grp'] == grp]); mu, se = Y.mean(0), Y.std(0) / np.sqrt(len(Y))
    a.plot(tk, mu, color=GC[grp], lw=1.4, label=f'{grp} (n = {len(Y)})'); a.fill_between(tk, mu - se, mu + se, color=GC[grp], alpha=0.18, lw=0)
a.axvspan(0, 1000, color='0.95', zorder=-1); a.axhline(0, color='0.6', lw=0.6); a.set(xlim=(-300, 1300), xlabel='ms from train onset', ylabel='frontal ERP strength (RMS, z)')
a.legend(fontsize=8.5, frameon=False); sns.despine(ax=a)
a.set_title(f"A  Frontal evoked response (pair sessions: peak z {gp.erp_peak_z.median():.1f} at {gp.erp_peak_lat.median():.0f} ms)", loc='left', fontweight='bold', fontsize=11)
a = fig.add_subplot(g[0, 2])
Y = np.array([d['best_erp'] / np.abs(d['best_erp'][(tk >= 50) & (tk < 250)]).max() * np.sign(d['best_erp'][(tk >= 50) & (tk < 250)][np.argmax(np.abs(d['best_erp'][(tk >= 50) & (tk < 250)]))])
              for d in D.values() if d['grp'] == 'blue, responsive pair'])
for y in Y: a.plot(tk, y, color='#1f3f8f', lw=0.5, alpha=0.35)
a.plot(tk, Y.mean(0), color='k', lw=1.6); a.axvspan(0, 1000, color='0.95', zorder=-1); a.set(xlim=(-200, 600), xlabel='ms from train onset', ylabel='ERP (normalised, peak-aligned sign)')
a.set_title('B  Pair sessions: largest frontal ERP\n    (one channel per session; black = mean)', loc='left', fontweight='bold', fontsize=11); sns.despine(ax=a)
a = fig.add_subplot(g[0, 3]); Y = np.array([d['tf_db'] for d in D.values() if d['grp'] == 'blue, responsive pair']).mean(0)
im = a.pcolormesh(tk, TFF, Y, cmap='RdBu_r', vmin=-1.5, vmax=1.5, shading='auto', rasterized=True); a.set_yscale('log'); a.set_yticks([4, 8, 16, 32, 64]); a.set_yticklabels([4, 8, 16, 32, 64])
a.axvline(0, color='k', lw=0.6); a.axvline(1000, color='k', lw=0.6, ls='--'); a.set(xlim=(-300, 1300), xlabel='ms from train onset', ylabel='Hz'); fig.colorbar(im, ax=a, fraction=0.05, label='dB')
a.set_title('C  Pair sessions: frontal induced power\n    (ERP removed), mean', loc='left', fontweight='bold', fontsize=11)
a = fig.add_subplot(g[1, 0:2]); d = R.melt(id_vars=['session', 'group'], value_vars=[f'pow {b}' for b in BANDS], var_name='band', value_name='dB'); d['band'] = d.band.str[4:]
sns.pointplot(data=d, x='band', y='dB', hue='group', hue_order=list(GC), palette=GC, estimator=np.median, errorbar=('ci', 95), dodge=0.45, linestyle='none', markersize=5, ax=a)
sns.stripplot(data=d, x='band', y='dB', hue='group', hue_order=list(GC), palette=GC, dodge=True, size=2.5, alpha=0.4, ax=a, legend=False)
a.axhline(0, color='0.6', lw=0.6); a.set(xlabel='', ylabel='frontal induced power, 200–700 ms (dB)', ylim=(-2.5, 2.5)); a.legend(fontsize=8.5, frameon=False); sns.despine(ax=a)
a.set_title('D  Frontal oscillatory power during stimulation (median ± 95% CI)', loc='left', fontweight='bold', fontsize=11)
a = fig.add_subplot(g[1, 2])
for grp in GC:
    Y = np.array([d_['coh_stim'] - d_['coh_base'] for d_ in D.values() if d_['grp'] == grp]); mu, se = Y.mean(0), Y.std(0) / np.sqrt(len(Y))
    a.plot(fq, mu, color=GC[grp], lw=1.4, label=grp); a.fill_between(fq, mu - se, mu + se, color=GC[grp], alpha=0.18, lw=0)
a.axhline(0, color='0.6', lw=0.6); a.set(xlim=(2, 80), xlabel='Hz', ylabel='Δ coherence AC–frontal (stim − baseline)'); a.legend(fontsize=8, frameon=False); sns.despine(ax=a)
a.set_title('E  AC–frontal coherence change\n    (induced LFP, ERP removed)', loc='left', fontweight='bold', fontsize=11)
a = fig.add_subplot(g[1, 3]); d = R.melt(id_vars=['session', 'group'], value_vars=[f'dcoh {b}' for b in BANDS], var_name='band', value_name='dcoh'); d['band'] = d.band.str[5:]
sns.pointplot(data=d, x='band', y='dcoh', hue='group', hue_order=list(GC), palette=GC, estimator=np.median, errorbar=('ci', 95), dodge=0.45, linestyle='none', markersize=5, ax=a, legend=False)
a.axhline(0, color='0.6', lw=0.6); a.set(xlabel='', ylabel='Δ coherence (median ± 95% CI)'); sns.despine(ax=a)
a.set_title('F  Coherence change by band', loc='left', fontweight='bold', fontsize=11)
fig.suptitle('Frontal LFP during AC stimulation in sessions with responsive AC and frontal MUA: evoked response, induced power and AC–frontal coherence',
             fontsize=12.5, x=0.02, ha='left')
fig.savefig(RES + '/figures/lfp_erp_osc_pairs.png', dpi=180, bbox_inches='tight')
