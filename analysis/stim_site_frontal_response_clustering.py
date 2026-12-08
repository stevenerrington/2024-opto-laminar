"""Are the AC stimulation sites that evoke a frontal response clustered in one place?
Sessions: blue AC-stim -> frontal sessions with MUA (results/mua_ac_stim_session_measures.csv).
Frontal response: MUA at the frontal probe, 50-200 ms after train onset (fr_resp = mean z of significant sites; responder = >= 1
significant frontal site). Stimulation site = light site on the laser probe (high-confidence sessions: light-artefact site;
otherwise the fibre's typical site: superficial 4.5, deep 9.5), placed in Troy's MRI (contacts_atlas i/j/k -> mm).
Unit = stimulation site (day x fibre; 5 and 40 Hz sessions pooled), because sessions of a day share the placement.
Tests: (1) Mantel - do nearby sites have similar responses? (Spearman between pairwise distance and |difference in response|,
10,000 permutations of responses across sites); (2) responder vs non-responder centroid distance (permutation);
(3) response by AC subregion (CHARM label at the light site); (4) the same Mantel test for the frontal recording site."""
import numpy as np, pandas as pd, os, nibabel as nib
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from scipy.stats import spearmanr, kruskal
from scipy.spatial.distance import pdist, squareform
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'
VOX = np.array([0.62857145, 0.62857145, 0.63]); NPERM = 10000; rng = np.random.default_rng(1)
NOMINAL = {'superficial': 4.5, 'deep': 9.5}
sns.set_theme(style='ticks', context='paper', font_scale=1.15)
log = pd.read_csv(RES + '/opto_log_curated.csv').set_index('session')
M = pd.read_csv(RES + '/mua_ac_stim_session_measures.csv'); M = M[M.condition.str.startswith('blue')].copy()
ca = pd.read_csv(RES + '/contacts_atlas.csv', usecols=['session', 'probe', 'site', 'i', 'j', 'k', 'region', 'charm_L6_nearest'])
def site_xyz(s, probe, site):
    c = ca[(ca.session == s) & (ca.probe == probe)].set_index('site'); lo, hi = int(np.floor(site)), int(np.ceil(site))
    p = (c.loc[lo, ['i', 'j', 'k']].to_numpy(float) + c.loc[hi, ['i', 'j', 'k']].to_numpy(float)) / 2
    return p * VOX, c.loc[lo, 'charm_L6_nearest'], c.loc[lo, 'region']
rows = []
for r in M.itertuples():
    L = log.loc[r.session]; lp = int(L.val_laser_probe); hi_conf = str(L.val_laser_confidence).startswith('high')
    site = L.val_light_site if hi_conf and np.isfinite(L.val_light_site) else NOMINAL.get(r.fibre, 7.5)
    xyz, lab, reg = site_xyz(r.session, lp, site)
    fxyz, _, freg = site_xyz(r.session, 3 - lp, 8.5)                       # frontal probe: middle of the probe
    rows.append(dict(session=r.session, date=r.date, condition=r.condition, fibre=r.fibre, light_site=site, light_site_source='artefact' if hi_conf else 'fibre nominal',
                     x=xyz[0], y=xyz[1], z=xyz[2], charm=lab, region=reg, fx=fxyz[0], fy=fxyz[1], fz=fxyz[2], frontal_region=freg,
                     fr_resp=r.fr_resp, responder=r.fr_sig_sites > 0, ac_driven=r.ac_driven, fr_latency=r.fr_latency))
S = pd.DataFrame(rows)
G = S.groupby(['date', 'fibre']).agg(x=('x', 'mean'), y=('y', 'mean'), z=('z', 'mean'), fx=('fx', 'mean'), fy=('fy', 'mean'), fz=('fz', 'mean'),
                                     charm=('charm', 'first'), region=('region', 'first'), n=('session', 'size'), fr_resp=('fr_resp', 'mean'),
                                     frac_resp=('responder', 'mean'), frac_ac=('ac_driven', 'mean')).reset_index()
G['responder'] = G.frac_resp >= 0.5
G.to_csv(RES + '/stim_site_frontal_response.csv', index=False)
def mantel(P, v):
    d = pdist(P); dv = pdist(v[:, None]); obs = spearmanr(d, dv)[0]
    null = np.array([spearmanr(d, pdist(rng.permutation(v)[:, None]))[0] for _ in range(NPERM)])
    return obs, (np.sum(null >= obs) + 1) / (NPERM + 1)
P, F = G[['x', 'y', 'z']].to_numpy(), G[['fx', 'fy', 'fz']].to_numpy()
res = {}
for lab, Q in (('stim site', P), ('frontal site', F)):
    for meas in ('fr_resp', 'frac_resp'):
        res[(lab, meas)] = mantel(Q, G[meas].to_numpy())
lab_ = G.responder.to_numpy()
cd = lambda l: np.linalg.norm(P[l].mean(0) - P[~l].mean(0))
obs_c = cd(lab_); null_c = np.array([cd(rng.permutation(lab_)) for _ in range(NPERM)]); p_c = (np.sum(null_c >= obs_c) + 1) / (NPERM + 1)
spread = lambda Q: np.sqrt(((Q - Q.mean(0)) ** 2).sum(1)).mean()
print(f'{len(S)} blue sessions, {len(G)} stimulation sites ({G.date.nunique()} days); responder sites (>= half of sessions): {G.responder.sum()}')
for k, v in res.items(): print(f'Mantel {k[0]:12s} {k[1]:9s}: rho = {v[0]:+.3f}, p = {v[1]:.3f}')
print(f'centroid distance responders vs not: {obs_c:.2f} mm (null 95th pct {np.percentile(null_c, 95):.2f}), p = {p_c:.3f}')
print(f'mean distance to centroid: responders {spread(P[lab_]):.2f} mm, non-responders {spread(P[~lab_]):.2f} mm')
by = G.groupby('charm').agg(n=('fr_resp', 'size'), fr_resp=('fr_resp', 'mean'), frac_resp=('frac_resp', 'mean')).sort_values('n', ascending=False)
print(by.round(2).to_string())
kk = [g.fr_resp.values for _, g in G.groupby('charm') if len(g) >= 3]; p_kw = kruskal(*kk).pvalue if len(kk) >= 2 else np.nan
print('Kruskal-Wallis fr_resp by CHARM label (groups n>=3):', round(p_kw, 3))
for ax_, nm in zip('xyz', ['ML (i)', 'AP (j)', 'DV (k)']): print(nm, 'Spearman with fr_resp:', np.round(spearmanr(G[ax_], G.fr_resp), 3))

# ---------------- figure ----------------
T1 = np.asarray(nib.load(H + '/2024-aglt-sequence/data/TROUK1_T1_chamberAligned.nii.gz').dataobj, float); gl, gh = np.percentile(T1, [1, 99.5])
fig = plt.figure(figsize=(18, 10)); g = fig.add_gridspec(2, 4, wspace=0.4, hspace=0.38)
vmax = np.nanpercentile(np.abs(G.fr_resp), 95)
for ci, (name, hx, vx, fix, xl, xh) in enumerate([('Coronal', 'x', 'z', 'y', 'medial', 'lateral'), ('Sagittal', 'y', 'z', 'x', 'posterior', 'anterior')]):
    a = fig.add_subplot(g[0, ci]); ax_idx = {'x': 0, 'y': 1, 'z': 2}
    sl = int(round(G[fix].median() / VOX[ax_idx[fix]])); img = np.take(T1, sl, axis=ax_idx[fix])
    ext = [0, img.shape[0] * VOX[ax_idx[hx]], 0, img.shape[1] * VOX[2]]
    a.imshow(img.T, cmap='gray', origin='lower', extent=ext, vmin=gl, vmax=gh * 1.3, interpolation='bilinear')
    jit = rng.normal(0, 0.08, len(G))
    sc = a.scatter(G[hx] + jit, G[vx], c=G.fr_resp, cmap='RdBu_r', vmin=-vmax, vmax=vmax, s=30 + 70 * G.n / G.n.max(),
                   edgecolors=np.where(G.responder, 'k', 'none'), linewidths=1.3, zorder=5)
    a.set_xlim(G[hx].min() - 6, G[hx].max() + 6); a.set_ylim(G[vx].min() - 6, G[vx].max() + 6); a.set_xticks([]); a.set_yticks([])
    a.text(0.01, 0.5, xl, transform=a.transAxes, rotation=90, va='center', color='w', fontsize=9); a.text(0.99, 0.5, xh, transform=a.transAxes, rotation=90, va='center', ha='right', color='w', fontsize=9)
    a.set_title(f"{'AB'[ci]}  AC stimulation sites, {name.lower()} (projected)", loc='left', fontweight='bold', fontsize=11)
    if ci == 1: fig.colorbar(sc, ax=a, fraction=0.04, pad=0.02, label='frontal MUA (z)')
a = fig.add_subplot(g[0, 2:])
d = G.copy(); d['label'] = d.charm.fillna('?')
order = d.groupby('label').fr_resp.mean().sort_values(ascending=False).index
sns.stripplot(data=d, x='label', y='fr_resp', order=order, hue='responder', palette={True: '#1f3f8f', False: '0.6'}, size=7, jitter=0.15, ax=a)
a.axhline(0, color='0.5', lw=0.7); a.set(xlabel='CHARM label at the light site', ylabel='frontal MUA response (z)'); a.tick_params(axis='x', labelrotation=30)
a.legend(title='responder site', fontsize=8, frameon=False); sns.despine(ax=a)
a.set_title(f'C  Frontal response by AC subregion at the light site (Kruskal–Wallis p = {p_kw:.2f})', loc='left', fontweight='bold', fontsize=11)
a = fig.add_subplot(g[1, 0])
D, DV = squareform(pdist(P)), squareform(pdist(G.fr_resp.to_numpy()[:, None])); iu = np.triu_indices(len(G), 1)
a.scatter(D[iu], DV[iu], s=6, color='#1f3f8f', alpha=0.35); bins = np.arange(0, D[iu].max() + 1, 1.0)
bm = [np.median(DV[iu][(D[iu] >= b) & (D[iu] < b + 1)]) if np.any((D[iu] >= b) & (D[iu] < b + 1)) else np.nan for b in bins]
a.plot(bins + 0.5, bm, color='k', lw=2, label='median per 1 mm')
a.set(xlabel='distance between stimulation sites (mm)', ylabel='|difference in frontal response| (z)'); a.legend(fontsize=8, frameon=False); sns.despine(ax=a)
a.set_title(f"D  Mantel: rho = {res[('stim site', 'fr_resp')][0]:+.2f}, p = {res[('stim site', 'fr_resp')][1]:.2f}", loc='left', fontweight='bold', fontsize=11)
a = fig.add_subplot(g[1, 1])
a.hist(null_c, bins=40, color='0.75'); a.axvline(obs_c, color='#c0392b', lw=2)
a.set(xlabel='responder vs non-responder centroid distance (mm)', ylabel='permutations'); sns.despine(ax=a)
a.set_title(f'E  Centroid separation: {obs_c:.2f} mm, p = {p_c:.2f}', loc='left', fontweight='bold', fontsize=11)
for j, (ax_, nm) in enumerate(zip('yz', ['AP position (mm)', 'DV position (mm)'])):
    a = fig.add_subplot(g[1, 2 + j]); r_, p_ = spearmanr(G[ax_], G.fr_resp)
    sns.scatterplot(data=G, x=ax_, y='fr_resp', hue='fibre', palette={'superficial': '#e6550d', 'deep': '#54278f'}, size='n', sizes=(25, 90), ax=a, legend=(j == 1))
    a.axhline(0, color='0.5', lw=0.7); a.set(xlabel=nm + (' (+ = anterior)' if ax_ == 'y' else ' (+ = dorsal)'), ylabel='frontal MUA response (z)'); sns.despine(ax=a)
    a.set_title(f"{'FG'[j]}  Spearman r = {r_:+.2f}, p = {p_:.2f}", loc='left', fontweight='bold', fontsize=11)
    if j == 1: a.legend(fontsize=7.5, frameon=False, loc='upper right')
fig.suptitle(f'Do AC stimulation sites that evoke a frontal MUA response cluster? {len(G)} stimulation sites (day × fibre; {len(S)} blue sessions, '
             f'{G.date.nunique()} days). Outlined = responder site (≥ half of its sessions with a significant frontal site)', fontsize=12.5, x=0.02, ha='left')
fig.savefig(RES + '/figures/stim_site_frontal_response_clustering.png', dpi=180, bbox_inches='tight')
