"""Waffle chart: one square per session (penetration), filled if >= 1 contact showed a significant increase in power at the
stimulation frequency (stim 200-700 ms vs baseline, Wilcoxon across trains, BH-FDR over the probe's channels, q < .05);
shade = number of contacts with the effect (of 15). Grey = no effect. Source: results/lfp_bluered_penetration.csv
(lfp_power_blue_vs_red.py)."""
import numpy as np, pandas as pd, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from matplotlib.patches import FancyBboxPatch
H = os.environ['HOME'] + '/mnt'; RES = H + '/2024-opto-laminar/results'
GROUPS = ['blue 5 Hz', 'blue 40 Hz', 'red 5 Hz', 'red 40 Hz']
CMAP = {'blue': plt.get_cmap('Blues'), 'red': plt.get_cmap('Reds')}
ROLE_LAB = {'laser': 'AC (stimulated probe)', 'recorded': 'Frontal (recorded probe)'}
NCOL, NMAX = 7, 15
sns.set_theme(style='white', context='paper', font_scale=1.15)
P = pd.read_csv(RES + '/lfp_bluered_penetration.csv')
P = P[(P.measure == 'total') & (P.feature == 'stim freq')]
shade = lambda col, n: CMAP[col](0.3 + 0.7 * (n - 1) / (NMAX - 1))
fig, axes = plt.subplots(2, 4, figsize=(15, 8.6), gridspec_kw=dict(wspace=0.08, hspace=0.25))
for ri, role in enumerate(('laser', 'recorded')):
    for ci, grp in enumerate(GROUPS):
        a = axes[ri, ci]; col = grp.split()[0]
        d = P[(P.role == role) & (P.condition == grp)].sort_values('n_up', ascending=False)
        n = d.n_up.to_numpy()
        for i, v in enumerate(n):
            x, y = i % NCOL, -(i // NCOL)
            fc = shade(col, min(v, NMAX)) if v > 0 else '#e6e6e6'
            a.add_patch(FancyBboxPatch((x + 0.08, y + 0.08), 0.84, 0.84, boxstyle='round,pad=0,rounding_size=0.12', fc=fc, ec='none'))
            if v > 0: a.text(x + 0.5, y + 0.5, str(int(v)), ha='center', va='center', fontsize=8.5, color='white' if v >= 7 else '0.15')
        rows = int(np.ceil(42 / NCOL))
        a.set_xlim(-0.1, NCOL + 0.1); a.set_ylim(-rows + 0.9, 1.05); a.set_aspect('equal'); a.axis('off')
        k = int((n > 0).sum()); med = np.median(n[n > 0]) if k else np.nan
        a.set_title(f'{grp}\n{k}/{len(n)} sessions with an effect' + (f'\nmedian {med:g} of 15 contacts' if k else '\n'),
                    fontsize=10.5, color=CMAP[col](0.85), loc='left')
    axes[ri, 0].text(-0.6, 0.5, ROLE_LAB[role], transform=axes[ri, 0].transAxes, rotation=90, va='center', ha='center', fontsize=13, fontweight='bold')
# key
ka = fig.add_axes([0.25, -0.06, 0.5, 0.1]); ka.axis('off')
for j, v in enumerate([0, 1, 4, 8, 12, 15]):
    for r, col in enumerate(('blue', 'red')):
        fc = shade(col, v) if v else '#e6e6e6'
        ka.add_patch(FancyBboxPatch((j * 1.25, -r * 1.1), 0.84, 0.84, boxstyle='round,pad=0,rounding_size=0.12', fc=fc, ec='none'))
    ka.text(j * 1.25 + 0.42, -1.4, 'none' if v == 0 else str(v), ha='center', va='top', fontsize=10)
ka.text(-0.3, 0.42, 'blue', ha='right', va='center', fontsize=9); ka.text(-0.3, -0.68, 'red', ha='right', va='center', fontsize=9)
ka.text(7.6, -0.1, 'contacts with an effect per session\n(of 15; number shown in each square)', ha='left', va='center', fontsize=10)
ka.set_xlim(-1.5, 15); ka.set_ylim(-2.2, 1); ka.set_aspect('equal')
fig.suptitle('Sessions with a stimulation-frequency power increase, and contacts per session (one square = one session)', fontsize=13, x=0.06, ha='left')
fig.savefig(RES + '/figures/lfp_effect_waffle.png', dpi=200, bbox_inches='tight')
