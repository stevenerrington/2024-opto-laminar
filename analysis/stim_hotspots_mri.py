"""Stimulation hotspots on Troy's MRI (TROUK1_T1_chamberAligned, native space).

One point per recording = the light site (contact pair with the largest light artefact) on the
validated laser probe, high-confidence sessions only. Density = sum of 3-D Gaussians (sigma 1 mm)
in units of recordings per mm^3 smoothing kernel. Slices go through each hotspot peak.
"""
import numpy as np, pandas as pd, nibabel as nib, matplotlib, os
matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from scipy.ndimage import gaussian_filter
H = os.environ['HOME'] + '/mnt'
REPO = H + '/2024-opto-laminar'; MRI = H + '/2024-aglt-sequence/data/TROUK1_T1_chamberAligned.nii.gz'
SIGMA_MM, VOX = 1.0, 0.62857145
COLOR = 'blue'                         # red is the control light
MASTER = {'Auditory core/belt': 'auditory', 'Rostral STG / STS': 'auditory', 'Temporal pole': 'auditory',
          'Area 44': 'frontal', 'Area 45': 'frontal', 'Other vlPFC': 'frontal', 'Premotor (PMv/F5)': 'frontal', 'Frontal operculum': 'frontal'}
CMAP = {'auditory': 'Blues', 'frontal': 'Reds'}

S = pd.read_excel(REPO + '/dev/troy_opto_data_log.xlsx', 'Sessions')
C = pd.read_csv(REPO + '/results/contacts_atlas.csv', usecols=['session', 'probe', 'site', 'i', 'j', 'k'])
hi = S[S['Laser probe confidence'].str.startswith('high') & (S.Light == COLOR) & S['Light site (contact pair)'].notna()]
pts = []
for _, r in hi.iterrows():
    c = C[(C.session == r['Session']) & (C.probe == r['Laser probe (validated)'])].set_index('site')
    s = r['Light site (contact pair)']; lo, up = int(np.floor(s)), int(np.ceil(s))
    if lo not in c.index or up not in c.index: continue
    p = (c.loc[lo, ['i', 'j', 'k']].values + c.loc[up, ['i', 'j', 'k']].values) / 2
    pts.append(dict(session=r['Session'], i=p[0], j=p[1], k=p[2], master=r['Stimulated master area'],
                    area=r['Stimulated area (MRI)'], hz=r['Freq (Hz)']))
P = pd.DataFrame(pts); P.to_csv(REPO + '/results/stim_hotspot_points.csv', index=False)
print(len(P), 'light sites;', P.master.value_counts().to_dict())

im = nib.load(MRI); T1 = np.asarray(im.dataobj, float)
def density(df):
    g = np.zeros(T1.shape)
    for r in df.itertuples():
        ix = np.round([r.i, r.j, r.k]).astype(int)
        g[tuple(ix)] += 1
    return gaussian_filter(g, SIGMA_MM / VOX) * (2 * np.pi) ** 1.5 * (SIGMA_MM / VOX) ** 3   # scaled so one isolated site peaks at 1
dens = {m: density(P[P.master == m]) for m in ('auditory', 'frontal')}

from matplotlib.colors import LinearSegmentedColormap
sns.set_theme(style='white', font_scale=0.9)
HUE = {'auditory': '#3b8bff', 'frontal': '#ff4b2b'}
def rgba(d, hue, vmax):
    """density -> RGBA with alpha ramping in from 10% of the peak (no hard mask edges)"""
    c = np.array(matplotlib.colors.to_rgb(hue)); x = np.clip(d / vmax, 0, 1)
    a = np.clip((x - 0.04) / 0.35, 0, 1) ** 0.7 * 0.92
    out = np.zeros(d.shape + (4,)); out[..., :3] = c * (1 - 0.6 * x[..., None] ** 2) + 0.6 * x[..., None] ** 2; out[..., 3] = a
    return np.clip(out, 0, 1)
pk = {m: np.unravel_index(np.argmax(d), d.shape) for m, d in dens.items()}
ctr = np.mean([pk['auditory'], pk['frontal']], 0).round().astype(int)
SLAB = 4                                       # +/- voxels (~2.5 mm) collapsed by max for coronal/sagittal
HALF = 34                                      # half field of view in voxels (~21 mm)
lo = lambda ax: (max(ctr[ax] - HALF, 0), min(ctr[ax] + HALF, T1.shape[ax] - 1))
vmax = max(d.max() for d in dens.values())
gl, gh = np.percentile(T1, 1), np.percentile(T1, 99.5)
views = [('Coronal', 1, (0, 2), 'medial', 'lateral', 'ventral', 'dorsal'),
         ('Sagittal', 0, (1, 2), 'posterior', 'anterior', 'ventral', 'dorsal')]
fig, ax = plt.subplots(1, 4, figsize=(17, 5.2), facecolor='black', gridspec_kw=dict(wspace=0.04))
def show(a, mri, layers, xr, yr, title, xl, xh, yl, yh, pts=None):
    a.imshow(mri.T, cmap='gray', origin='lower', vmin=gl, vmax=gh, interpolation='bilinear')
    for m, d in layers:
        vm = dens[m].max()
        a.imshow(rgba(d, HUE[m], vm).transpose(1, 0, 2), origin='lower', interpolation='bilinear')
        a.contour(d.T, levels=[0.25 * vm, 0.5 * vm, 0.75 * vm], colors=[HUE[m]], linewidths=[0.6, 0.9, 1.2], origin='lower')
    if pts is not None:
        for m, x, y in pts: a.scatter(x, y, s=2.5, c='white', edgecolors='none', alpha=0.45)
    a.set_xlim(*xr); a.set_ylim(*yr); a.set_xticks([]); a.set_yticks([]); a.set_title(title, color='w', fontsize=11)
    for sp in a.spines.values(): sp.set_visible(False)
    kw = dict(color='#bbbbbb', fontsize=8, transform=a.transAxes)
    a.text(0.02, 0.5, xl, ha='left', va='center', rotation=90, **kw); a.text(0.98, 0.5, xh, ha='right', va='center', rotation=90, **kw)
    a.text(0.3, 0.02, yl, ha='center', va='bottom', **kw); a.text(0.5, 0.98, yh, ha='center', va='top', **kw)
    a.plot([xr[1] - 4 - 5 / VOX, xr[1] - 4], [yr[0] + 4] * 2, color='w', lw=2)
    a.text(xr[1] - 4 - 2.5 / VOX, yr[0] + 6, '5 mm', color='w', fontsize=8, ha='center')
for a, (name, fx, (ax0, ax1), xl, xh, yl, yh) in zip(ax[:2], views):
    sl = slice(ctr[fx] - SLAB, ctr[fx] + SLAB + 1)
    take = lambda v: v[(slice(None),) * fx + (sl,)].max(axis=fx) if fx else v[sl].max(axis=0)
    mri = np.take(T1, ctr[fx], axis=fx)
    names = 'ijk'
    pts = [(r.master, getattr(r, names[ax0]), getattr(r, names[ax1])) for r in P.itertuples() if abs(getattr(r, names[fx]) - ctr[fx]) <= SLAB]
    show(a, mri, [(m, take(d)) for m, d in dens.items()], lo(ax0), lo(ax1),
         f'{name} ({SLAB * 2 * VOX:.0f} mm slab, max)', xl, xh, yl, yh, pts)
for a, m in zip(ax[2:], ('auditory', 'frontal')):
    k = pk[m][2]; sl = slice(k - SLAB, k + SLAB + 1)
    pts = [(r.master, r.i, r.j) for r in P.itertuples() if abs(r.k - k) <= SLAB]
    show(a, T1[:, :, k], [(mm, d[:, :, sl].max(axis=2)) for mm, d in dens.items()], lo(0), lo(1),
         f'Axial through {m} hotspot', 'medial', 'lateral', 'posterior', 'anterior', pts)
from matplotlib.lines import Line2D
leg = [Line2D([], [], marker='s', ls='', ms=11, color=HUE[m], label=f"{m.capitalize()} stimulation (n = {(P.master == m).sum()}): " +
              ', '.join(f'{k} {v}' for k, v in P[P.master == m].area.fillna('n/a').value_counts().head(3).items())) for m in ('auditory', 'frontal')]
leg.append(Line2D([], [], marker='o', ls='', ms=4, color='white', label='individual light sites'))
fig.legend(handles=leg, loc='lower center', ncol=3, frameon=False, labelcolor='w', fontsize=9, bbox_to_anchor=(0.5, 0.06))
fig.suptitle(f"Stimulation hotspots on Troy's MRI: light sites from {len(P)} high-confidence blue-light recordings \n1 mm Gaussian density, each map scaled to its own peak; contours at 25/50/75% of peak",
             color='w', fontsize=12, y=1.0)
fig.savefig(REPO + '/results/figures/stim_hotspots_mri.png', dpi=200, facecolor='black', bbox_inches='tight')
print({m: tuple(int(x) for x in v) for m, v in pk.items()}, 'peak recordings-equivalent', {m: round(float(d.max()), 1) for m, d in dens.items()})
