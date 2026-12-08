"""Do any placements look laminar? Spontaneous-LFP signatures per placement (day x probe; sessions of the same day and
depth pooled), from results/laminar_spont/ (laminar_spont_extract.py).
 1. FLIP (Mendoza-Halliday et al. 2024): relative power per frequency across contacts; alpha-beta (10-30 Hz) should rise
    with depth and gamma (50-150 Hz) fall, crossing near layer 4. Quality = (r_ab - r_gamma)/2 (Spearman vs site).
    Done on the probe common-average-referenced LFP (CAR) and on CSD (sites 2-15).
 2. Gain-free check: slope of log(gamma/alpha-beta power) with depth (contact gain cancels). Expected < 0.
 3. Correlation blocks: gamma-band CAR correlation; best split of the probe into two contiguous blocks
    (within-block minus between-block mean correlation); the boundary should sit near the FLIP crossover.
A placement is 'laminar-consistent' if: CAR FLIP quality >= 0.5 with the crossover in grey matter, CSD FLIP quality >= 0.3,
gamma/alpha-beta slope < 0, and the correlation boundary within 2 contacts of the CAR crossover."""
import numpy as np, pandas as pd, os, glob
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from scipy.stats import spearmanr, linregress
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'
AB, GM = (10, 30), (50, 150); LINE = [(48, 52), (98, 102), (148, 152)]
Q_CAR, Q_CSD, MAX_DIST = 0.5, 0.3, 2
sns.set_theme(style='ticks', context='paper', font_scale=1.1)
log = pd.read_csv(RES + '/opto_log_curated.csv').set_index('session')
ca = pd.read_csv(RES + '/contacts_atlas.csv', usecols=['session', 'probe', 'site', 'region'])
MASTER = {'auditory core/belt (incl. RTp)': 'auditory', 'rostral STG / STS': 'auditory', 'temporal pole': 'auditory', 'area 44': 'frontal',
          'area 45': 'frontal', 'other vlPFC': 'frontal', 'premotor / M1': 'frontal', 'frontal operculum (PrCO / G)': 'frontal'}
def bmask(f, b):
    m = (f >= b[0]) & (f <= b[1])
    for lo, hi in LINE: m &= ~((f >= lo) & (f <= hi))
    return m
def flip(P, f, sites):
    rel = P / P.max(0, keepdims=True); ab = rel[:, bmask(f, AB)].mean(1); gm = rel[:, bmask(f, GM)].mean(1)
    q = (spearmanr(sites, ab)[0] - spearmanr(sites, gm)[0]) / 2; d = gm - ab
    sc = np.flatnonzero(np.diff(np.sign(d)) < 0); cross = np.nan
    if len(sc):
        score = [d[max(i - 2, 0):i + 1].mean() - d[i + 1:i + 4].mean() for i in sc]; i = sc[int(np.argmax(score))]
        cross = sites[i] + d[i] / (d[i] - d[i + 1])
    return dict(rel=rel, ab=ab, gm=gm, q=q, cross=cross)
def blocks(Cm):
    best = (np.nan, -np.inf)
    for k in range(2, 15):
        a, b = Cm[:k, :k], Cm[k:, k:]; w = np.r_[a[np.triu_indices(k, 1)], b[np.triu_indices(16 - k, 1)]].mean(); x = Cm[:k, k:].mean()
        if w - x > best[1]: best = (k + 0.5, w - x)
    return best
# placements: same date, probe and logged depth
rows, store = [], {}
for f_ in sorted(glob.glob(RES + '/laminar_spont/*.npz')):
    s = os.path.basename(f_)[:-4]; L = log.loc[s]
    for k in (1, 2): rows.append(dict(session=s, date=L.date, probe=k, depth=L[f'probe{k}_depth'], file=f_))
S = pd.DataFrame(rows)
out = []
for (date, k, depth), g in S.groupby(['date', 'probe', 'depth']):
    Z = [np.load(x) for x in g.file]; w = np.array([z['n_windows'] for z in Z], float)
    if w.sum() < 20: continue
    f = Z[0]['freqs']
    avg = lambda key: np.exp(np.average([np.log(z[f'p{k}_{key}'] + 1e-12) for z in Z], axis=0, weights=w))
    car, csd, mono = avg('car'), avg('csd'), avg('mono'); cg = np.average([z[f'p{k}_corr_gamma'] for z in Z], axis=0, weights=w)
    sites = np.arange(1, 17); fc, fs = flip(car, f, sites), flip(csd, f, np.arange(2, 16)); fm = flip(mono, f, sites)
    ratio = np.log10(car[:, bmask(f, GM)].mean(1) / car[:, bmask(f, AB)].mean(1)); slope = linregress(sites, ratio).slope
    bnd, contrast = blocks(cg)
    first = g.session.iloc[0]; reg = ca[(ca.session == first) & (ca.probe == k)].sort_values('site').region.to_numpy()
    grey = ~np.isin(reg, ['white matter / outside CHARM']) if len(reg) == 16 else np.ones(16, bool)
    area = pd.Series([MASTER.get(r) for r in reg if r in MASTER]).mode()
    area = area.iat[0] if len(area) else 'other'
    reg_mode = pd.Series([r for r in reg if r != 'white matter / outside CHARM']).mode()
    cg_in = bool(grey[int(np.clip(round(fc['cross']) - 1, 0, 15))]) if np.isfinite(fc['cross']) else False
    lam = (fc['q'] >= Q_CAR) and cg_in and (fs['q'] >= Q_CSD) and (slope < 0) and np.isfinite(fc['cross']) and abs(bnd - fc['cross']) <= MAX_DIST
    key = (date, k, depth)
    store[key] = dict(fc=fc, fs=fs, cg=cg, f=f, grey=grey, bnd=bnd)
    out.append(dict(date=date, probe=k, depth_mm=depth, n_sessions=len(g), sessions='+'.join(x[20:] for x in g.session), master_area=area,
                    region=reg_mode.iat[0] if len(reg_mode) else 'white matter', n_grey=int(grey.sum()),
                    q_mono=fm['q'], q_car=fc['q'], cross_car=fc['cross'], cross_in_grey=cg_in, q_csd=fs['q'], cross_csd=fs['cross'],
                    gamma_ab_slope=slope, corr_boundary=bnd, corr_contrast=contrast, laminar_consistent=bool(lam)))
R = pd.DataFrame(out)
R['score'] = R.q_car.clip(-1, 1) + R.q_csd.clip(-1, 1) - (R.corr_boundary - R.cross_car).abs().fillna(16) / 8
R.to_csv(RES + '/laminar_signatures_placements.csv', index=False)
print(len(R), 'placements;', R.laminar_consistent.sum(), 'laminar-consistent')
print(R.groupby('master_area').agg(n=('date', 'size'), laminar=('laminar_consistent', 'sum'), q_mono=('q_mono', 'median'), q_car=('q_car', 'median'),
                                   q_csd=('q_csd', 'median'), slope_neg=('gamma_ab_slope', lambda v: np.mean(v < 0))).round(2).to_string())
pd.set_option('display.width', 250)
print(R.sort_values('score', ascending=False).head(15)[['date', 'probe', 'depth_mm', 'sessions', 'master_area', 'region', 'n_grey', 'q_mono', 'q_car',
      'cross_car', 'cross_in_grey', 'q_csd', 'cross_csd', 'gamma_ab_slope', 'corr_boundary', 'corr_contrast', 'laminar_consistent']].round(2).to_string(index=False))
import pickle; pickle.dump(store, open(RES + '/laminar_signatures_maps.pkl', 'wb'))

# ---------------- figure ----------------
rng = np.random.default_rng(0)
null = []                                                    # FLIP quality expected from profiles with no depth order
for _ in range(2000):
    a, b = rng.permutation(16), rng.permutation(16); null.append((spearmanr(np.arange(16), a)[0] - spearmanr(np.arange(16), b)[0]) / 2)
null_lo, null_hi = np.percentile(null, [2.5, 97.5])
adj = np.zeros(15); n = 0
for f_ in sorted(glob.glob(RES + '/laminar_spont/*.npz')):
    z = np.load(f_)
    for k in (1, 2): adj += np.diag(z[f'p{k}_corr_gamma'], 1); n += 1
adj /= n
top = R.sort_values('score', ascending=False).head(3)
fig = plt.figure(figsize=(18, 10)); g = fig.add_gridspec(2, 4, wspace=0.35, hspace=0.45)
a = fig.add_subplot(g[0, 0:2])
d = R.melt(id_vars=['date', 'probe'], value_vars=['q_mono', 'q_car', 'q_csd'], var_name='ref', value_name='q')
d['ref'] = d.ref.map({'q_mono': 'monopolar', 'q_car': 'common-average ref.', 'q_csd': 'CSD'})
sns.histplot(data=d, x='q', hue='ref', bins=np.linspace(-1, 1, 41), element='step', fill=False, linewidth=1.6, ax=a,
             palette={'monopolar': '0.5', 'common-average ref.': '#1f3f8f', 'CSD': '#c0392b'})
a.axvspan(null_lo, null_hi, color='0.9', zorder=-1, label='random depth order (95%)'); a.axvline(Q_CAR, color='k', ls='--', lw=0.8)
a.set(xlabel='FLIP quality (+1 = gamma superficial, alpha-beta deep)', ylabel='placements')
a.set_title(f'A  FLIP quality across {len(R)} placements (day × probe): centred on 0', loc='left', fontweight='bold'); sns.despine(ax=a)
a = fig.add_subplot(g[0, 2])
a.plot(np.arange(1.5, 16), adj, 'o-', color='#1f3f8f'); a.axvline(8.5, color='#c0392b', ls='--', lw=1)
a.set(xlabel='between sites', ylabel='gamma-band correlation, neighbours', xticks=[1.5, 4.5, 8.5, 12.5, 15.5])
a.set_title('B  Neighbour correlation dips\n    between sites 8 and 9', loc='left', fontweight='bold'); sns.despine(ax=a)
a = fig.add_subplot(g[0, 3])
a.hist(R.corr_boundary, bins=np.arange(1, 17), color='0.6'); a.axvline(8.5, color='#c0392b', ls='--', lw=1)
a.set(xlabel='best two-block boundary (site)', ylabel='placements')
a.set_title(f'C  Correlation "boundary" sits at\n    8.5 in {np.mean(R.corr_boundary == 8.5):.0%} of placements', loc='left', fontweight='bold'); sns.despine(ax=a)
for j, r in enumerate(top.itertuples()):
    m = store[(r.date, r.probe, r.depth_mm)]; a = fig.add_subplot(g[1, j])
    im = a.pcolormesh(m['f'], np.arange(1, 17), m['fc']['rel'], cmap='viridis', vmin=0.5, vmax=1, shading='nearest', rasterized=True)
    a.invert_yaxis(); a.set(xlim=(2, 150), xlabel='Hz', ylabel='site (1 = superficial)')
    a2 = a.twiny(); a2.plot(m['fc']['ab'], np.arange(1, 17), color='#c0392b', lw=1.8, label='α-β 10–30'); a2.plot(m['fc']['gm'], np.arange(1, 17), color='w', lw=1.8, label='γ 50–150')
    a2.set_xlim(0.3, 1.05); a2.set_xticks([]); a2.legend(fontsize=7.5, loc='lower right', frameon=True)
    for i, gr in enumerate(m['grey']):
        if not gr: a.add_patch(plt.Rectangle((2, i + 0.5), 5, 1, color='0.85', zorder=5))
    if np.isfinite(r.cross_car): a.axhline(r.cross_car, color='w', ls='--', lw=1)
    a.set_title(f"{'DEF'[j]}  Best: {r.date} probe {r.probe} ({r.region[:22]})\n    FLIP q: CAR {r.q_car:.2f}, CSD {r.q_csd:.2f}", loc='left', fontweight='bold', fontsize=9.5)
a = fig.add_subplot(g[1, 3])
sns.scatterplot(data=R, x='q_car', y='q_csd', hue='master_area', palette={'auditory': '#2563c9', 'frontal': '#c8371e', 'other': '0.6'}, s=25, ax=a)
a.axvline(Q_CAR, color='k', ls='--', lw=0.8); a.axhline(Q_CSD, color='k', ls='--', lw=0.8); a.axvline(0, color='0.8', lw=0.6); a.axhline(0, color='0.8', lw=0.6)
a.set(xlim=(-0.6, 0.6), ylim=(-0.6, 0.6), xlabel='FLIP quality, CAR', ylabel='FLIP quality, CSD'); a.legend(fontsize=8, frameon=False)
a.set_title(f'G  CAR vs CSD (r = {np.corrcoef(R.q_car, R.q_csd)[0, 1]:.2f});\n    none pass both thresholds', loc='left', fontweight='bold'); sns.despine(ax=a)
fig.suptitle('Laminar signatures in the spontaneous LFP (between laser trains): no placement shows a consistent FLIP / CSD / correlation laminar profile',
             fontsize=13, x=0.02, ha='left')
fig.savefig(RES + '/figures/laminar_signatures.png', dpi=180, bbox_inches='tight')
