"""Every contact of every penetration (86 AC-stim sessions) on Troy's MRI; fill opacity = light-evoked MUA effect.
Laser probe: train z (0-1000 ms); recorded probe: onset z (50-200 ms). Contacts drawn to scale (150 µm tall);
penetrations sharing a grid hole are spread side by side within that hole (<= 0.3 mm offset)."""
import numpy as np, pandas as pd, nibabel as nib, matplotlib, os
matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from matplotlib.collections import PatchCollection
from matplotlib.patches import Rectangle
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'
MRI = H + '/2024-aglt-sequence/data/TROUK1_T1_chamberAligned.nii.gz'; VOX = 0.62857145
ZMAX = {'laser': 8.0, 'recorded': 2.0}            # z giving full opacity
HUE = {'laser': '#2f8cff', 'recorded': '#ff5a36'}
E = pd.read_csv(RES + '/mua_contact_effects.csv')
C = pd.read_csv(RES + '/contacts_atlas.csv', usecols=['session', 'probe', 'site', 'i', 'j', 'k'])
E = E.merge(C, on=['session', 'probe', 'site'])
T1 = np.asarray(nib.load(MRI).dataobj, float); gl, gh = np.percentile(T1, [1, 99.5])
E['alpha'] = [np.sqrt(np.clip(z / ZMAX[r], 0, 1)) for z, r in zip(E.effect_z, E.role)]   # sqrt so moderate effects stay visible
sns.set_theme(style='white', font_scale=0.95)
VIEWS = {'Coronal': ('i', 'j', 'medial', 'lateral'), 'Sagittal': ('j', 'i', 'posterior', 'anterior')}
def layout(hx):
    pen = E.groupby(['session', 'probe'])[[hx]].first().reset_index()
    pen['slot'] = pen.groupby(hx).cumcount(); pen['nslot'] = pen.groupby(hx)[hx].transform('size')
    W = 0.9; pen['x0'] = pen[hx] - W / 2 + pen.slot * W / pen.nslot; pen['w'] = W / pen.nslot
    return E.merge(pen[['session', 'probe', 'x0', 'w']], on=['session', 'probe'])
def draw(a, view, xr, kr, title, scale=True, labels=True):
    hx, fx, xl, xh = VIEWS[view]; d = layout(hx); mid = int(round(E[fx].median()))
    a.imshow(np.take(T1, mid, axis={'i': 0, 'j': 1}[fx]).T, cmap='gray', origin='lower', vmin=gl, vmax=gh * 1.4, interpolation='bilinear')
    for role in ('recorded', 'laser'):
        dd = d[d.role == role]; rgb = matplotlib.colors.to_rgb(HUE[role])
        a.add_collection(PatchCollection([Rectangle((x0, k - 0.12), w, 0.24) for x0, w, k in zip(dd.x0, dd.w, dd.k)],
                                         facecolor=[(*rgb, 0.10 + 0.90 * al) for al in dd.alpha], edgecolor='none'))
    a.set_xlim(*xr); a.set_ylim(*kr); a.set_xticks([]); a.set_yticks([]); a.set_title(title, color='w', fontsize=11)
    for sp in a.spines.values(): sp.set_visible(False)
    if labels:
        kw = dict(color='#bbbbbb', fontsize=8, transform=a.transAxes)
        a.text(0.01, 0.5, xl, rotation=90, va='center', **kw); a.text(0.99, 0.5, xh, rotation=90, va='center', ha='right', **kw)
        a.text(0.5, 0.99, 'dorsal', ha='center', va='top', **kw); a.text(0.5, 0.01, 'ventral', ha='center', **kw)
    L = 5 if scale else 1; xw = xr[1] - xr[0]
    a.plot([xr[1] - 0.04 * xw - L / VOX, xr[1] - 0.04 * xw], [kr[0] + 0.04 * (kr[1] - kr[0])] * 2, color='w', lw=2)
    a.text(xr[1] - 0.04 * xw - L / 2 / VOX, kr[0] + 0.06 * (kr[1] - kr[0]), f'{L} mm', color='w', ha='center', fontsize=8)
    return mid
fig = plt.figure(figsize=(18, 13), facecolor='black')
gs = fig.add_gridspec(2, 4, height_ratios=[1.15, 1], hspace=0.12, wspace=0.05)
zooms = {}
for role in ('recorded', 'laser'):
    r = E[E.role == role]
    zooms[role] = {v: ((r[VIEWS[v][0]].min() - 1.5, r[VIEWS[v][0]].max() + 1.5), (r.k.min() - 1.5, r.k.max() + 1.5)) for v in VIEWS}
for n, view in enumerate(VIEWS):
    hx = VIEWS[view][0]; a = fig.add_subplot(gs[0, 2 * n:2 * n + 2])
    cx = (E[hx].min() + E[hx].max()) / 2; ck = (E.k.min() + E.k.max()) / 2; R = 28
    mid = draw(a, view, (cx - R, cx + R), (max(ck - R, 0), ck + R), f'{view} overview (MRI slice {VIEWS[view][1]} = {int(round(E[VIEWS[view][1]].median()))}; all contacts projected)')
    for role in zooms:
        (x0, x1), (k0, k1) = zooms[role][view]
        a.add_patch(Rectangle((x0, k0), x1 - x0, k1 - k0, fill=False, ec='w', lw=0.8, ls='--'))
for n, (view, role) in enumerate([(v, r) for v in VIEWS for r in ('recorded', 'laser')]):
    a = fig.add_subplot(gs[1, n]); xr, kr = zooms[role][view]
    pad = max(0, ((kr[1] - kr[0]) - (xr[1] - xr[0])) / 2); xr = (xr[0] - pad, xr[1] + pad)   # square-ish window
    draw(a, view, xr, kr, f'{view} zoom: {"frontal (recorded) probe" if role == "recorded" else "AC (laser) probe"}', scale=False, labels=False)
for n, role in enumerate(('laser', 'recorded')):
    ax = fig.add_axes([0.28 + 0.27 * n, 0.065, 0.17, 0.014])
    g = np.linspace(0, 1, 200); rgb = matplotlib.colors.to_rgb(HUE[role])
    ax.imshow([[(*rgb, 0.10 + 0.90 * np.sqrt(v)) for v in g]], aspect='auto', extent=[0, ZMAX[role], 0, 1]); ax.set_facecolor('#555555')
    ax.set_yticks([]); ax.tick_params(colors='w', labelsize=8)
    ax.set_xlabel('laser (AC) probe: MUA z, train 0–1000 ms' if role == 'laser' else 'recorded (frontal) probe: MUA z, 50–200 ms', color='w', fontsize=9)
fig.suptitle(f'Light-evoked MUA at every contact: {E.session.nunique()} AC-stimulation sessions, {E.groupby(["session","probe"]).ngroups} penetrations, {len(E)} contacts\n'
             'each bar = one contact (150 µm); opacity = effect strength (√-scaled, ≤ 0 faint); penetrations in the same hole are spread side by side', color='w', fontsize=12, y=0.95)
fig.savefig(RES + '/figures/mua_contacts_on_mri.png', dpi=200, facecolor='black', bbox_inches='tight')
