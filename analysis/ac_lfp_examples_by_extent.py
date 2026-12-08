"""AC (stimulated probe) LFP examples by number of contacts with a stimulation-frequency power increase:
blue 5 / 40 Hz with 15/15 contacts (same day and fibre), blue 5 / 40 Hz with 4/15 (same day and fibre), and the only two red
sessions with significant contacts. Each column: mean bipolar LFP for all 15 derivations (site 1 = superficial at top);
contacts with a significant increase (results/lfp_bluered_channel_stats.csv) in colour, others grey; channel dB at right."""
import numpy as np, pandas as pd, h5py, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from matio import load_from_mat
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'; DATA = H + '/2025_macaque_opto'
EXAMPLES = [('troy-opto-2021-10-25a', 'blue 5 Hz, 15/15 contacts'), ('troy-opto-2021-10-25b', 'blue 40 Hz, 15/15 contacts'),
            ('troy-opto-2021-09-24b', 'blue 5 Hz, 4/15 contacts'), ('troy-opto-2021-09-24a', 'blue 40 Hz, 4/15 contacts'),
            ('troy-opto-2021-09-09e', 'red 5 Hz, 4/15 contacts'), ('troy-opto-2021-07-12c', 'red 40 Hz, 3/15 contacts')]
COL = {'blue': '#1f3f8f', 'red': '#c0392b'}
WIN = (-500, 1500)
sns.set_theme(style='ticks', context='paper', font_scale=1.1)
log = pd.read_csv(RES + '/opto_log_curated.csv').set_index('session')
C = pd.read_csv(RES + '/lfp_bluered_channel_stats.csv')
C = C[(C.measure == 'total') & (C.feature == 'stim freq') & (C.role == 'laser')]
fig, axes = plt.subplots(1, 6, figsize=(22, 9.5), sharex=True, gridspec_kw=dict(wspace=0.32))
for a, (s, lab) in zip(axes, EXAMPLES):
    L = log.loc[s]; lp = int(L.val_laser_probe); color = L.laser_color; hz = int(str(L.laser_freq).split()[0])
    f = f'{DATA}/{s}.mat'
    with h5py.File(f, 'r') as h: lfp = h['lfp'][()].T.astype(float)
    on = load_from_mat(f, variable_names=['opto_event'])['opto_event']['laserOnset_ms'].to_numpy(float); on = on[np.isfinite(on)]
    on = on[(on + WIN[0] >= 0) & (on + WIN[1] <= lfp.shape[1])]
    ch = np.arange(16) + 16 * (lp - 1); bip = np.diff(lfp[ch], axis=0)
    t = np.arange(*WIN); X = np.stack([bip[:, int(round(o)) + WIN[0]:int(round(o)) + WIN[1]] for o in on]).mean(0)
    X -= X[:, t < 0].mean(1, keepdims=True)
    cs = C[C.session == s].set_index('deriv')
    sp = np.percentile(np.abs(X), 99) * 1.1 or 1
    for d in range(15):
        sig = d + 1 in cs.index and cs.loc[d + 1, 'sig'] > 0
        a.plot(t, X[d] / sp - d, color=COL[color] if sig else '0.6', lw=1.1 if sig else 0.7)
        if d + 1 in cs.index: a.text(WIN[1] + 30, -d, f"{cs.loc[d + 1, 'db']:+.1f}", fontsize=8, va='center', color=COL[color] if sig else '0.5')
    a.axvspan(0, 1000, color='0.94', zorder=-1)
    for p in np.arange(0, 1000, 1000 / hz): a.plot([p, p], [0.9, 1.15], color=COL[color], lw=0.6 if hz == 40 else 1.6, clip_on=False)
    if str(L.val_laser_confidence).startswith('high') and np.isfinite(L.val_light_site):
        a.annotate('', xy=(WIN[0], -(L.val_light_site - 1)), xytext=(WIN[0] - 160, -(L.val_light_site - 1)),
                   arrowprops=dict(arrowstyle='->', color=COL[color], lw=1.6), annotation_clip=False)
    bar = max(v for v in (1, 2, 5, 10, 20, 50, 100, 200, 500) if v <= sp * 1.2)          # scale bar about one trace spacing
    a.plot([1300, 1300], [-14.6, -14.6 + bar / sp], color='k', lw=2); a.text(1330, -14.6 + bar / sp / 2, f'{bar} µV', fontsize=8, va='center')
    a.set_yticks(-np.arange(15)); a.set_yticklabels([f'{d + 1}–{d + 2}' for d in range(15)], fontsize=8)
    a.set_ylim(-15.2, 1.4); a.set_xlim(*WIN); a.set_xlabel('ms from train onset'); sns.despine(ax=a, left=True)
    a.set_title(f"{lab}\n{s[10:]} · {L.laser_depth} fibre · {len(on)} trains\nmedian {cs.db.median():+.1f} dB; spacing = {sp:.0f} µV", fontsize=10.5,
                color=COL[color], loc='left', fontweight='bold')
axes[0].set_ylabel('bipolar derivation (sites; 1 = superficial)')
fig.suptitle('AC (stimulated probe) mean LFP by number of contacts with a stimulation-frequency power increase. Coloured = significant contact '
             '(FDR q < .05); number at right = dB change; arrow = light site; ticks = light pulses', fontsize=12.5, x=0.02, ha='left', y=1.0)
fig.savefig(RES + '/figures/ac_lfp_examples_by_extent.png', dpi=200, bbox_inches='tight')
