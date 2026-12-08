"""Onset latency to 5 Hz vs 40 Hz blue AC stimulation, AC (laser probe) and frontal MUA (best site per session).
Latencies from results/latency_ac_vs_frontal.csv (latency_ac_vs_frontal.py; first pulse, 1 ms bins, 3 ms smoothing):
threshold (3 consecutive ms > baseline + 3 SD), half-peak and peak. AC uses AC-driven sessions, frontal uses responder sessions.
Tests: Mann-Whitney on all responsive sessions; Wilcoxon on day x fibre pairs responsive at both frequencies;
population jackknife on the half-peak of the mean normalised PSTH."""
import numpy as np, pandas as pd, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, seaborn as sns
from scipy.stats import mannwhitneyu, wilcoxon
H = os.environ['HOME'] + '/mnt'; RES = H + '/2024-opto-laminar/results'
C = {5: '#1f3f8f', 40: '#5b9bd5'}; sns.set_theme(style='ticks', context='paper', font_scale=1.12)
L = pd.read_csv(RES + '/latency_ac_vs_frontal.csv'); M = pd.read_csv(RES + '/mua_ac_stim_session_measures.csv').set_index('session')
L['fibre'] = L.session.map(M.fibre)
rows = []
for reg, sel in (('AC', 'ac_driven'), ('frontal', 'fr_resp')):
    d = L[L[sel]]
    for m in ('thr', 'half', 'peak'):
        c = f'{reg}_lat_{m}'; a, b = d[d.hz == 5][c].dropna(), d[d.hz == 40][c].dropna()
        pw = d.groupby(['date', 'fibre', 'hz'])[c].mean().unstack().dropna()
        rows.append(dict(region=reg, measure=m, n5=len(a), n40=len(b), median_5=a.median(), median_40=b.median(), p_unpaired=mannwhitneyu(a, b).pvalue,
                         n_pairs=len(pw), paired_diff_40_minus_5=(pw[40] - pw[5]).median() if len(pw) else np.nan,
                         p_paired=wilcoxon(pw[40], pw[5]).pvalue if len(pw) >= 5 else np.nan))
T = pd.DataFrame(rows); T.to_csv(RES + '/latency_5_vs_40hz_tests.csv', index=False)
pd.set_option('display.width', 200); print(T.round(3).to_string(index=False))
both = L[L.ac_driven & L.fr_resp].copy(); both['lag'] = both.frontal_lat_thr - both.AC_lat_thr
print('AC->frontal lag (threshold) by frequency:', both.groupby('hz').lag.agg(['median', 'size']).to_dict(), 'p =', round(mannwhitneyu(both[both.hz == 5].lag.dropna(), both[both.hz == 40].lag.dropna()).pvalue, 3))
fig, ax = plt.subplots(1, 4, figsize=(19, 4.6), gridspec_kw=dict(wspace=0.33))
for j, (reg, sel, xmax) in enumerate((('AC', 'ac_driven', 40), ('frontal', 'fr_resp', 200))):
    a = ax[j]; d = L[L[sel]]
    for hz in (5, 40):
        x = np.sort(d[d.hz == hz][f'{reg}_lat_thr'].dropna()); a.step(np.r_[0, x], np.r_[0, np.arange(1, len(x) + 1) / len(x)], where='post', color=C[hz], lw=2,
                                                                      label=f'{hz} Hz: median {np.median(x):.1f} ms (n = {len(x)})')
    p = T[(T.region == reg) & (T.measure == 'thr')].p_unpaired.iat[0]
    a.set(xlim=(0, xmax), ylim=(0, 1.02), xlabel='onset latency (ms, threshold)', ylabel='cumulative fraction'); a.legend(fontsize=8.5, frameon=False, loc='lower right'); sns.despine(ax=a)
    a.set_title(f"{'AB'[j]}  {reg}: onset latency, 5 vs 40 Hz\n    Mann–Whitney p = {p:.2f}", loc='left', fontweight='bold', fontsize=10.5)
a = ax[2]; d = T.copy(); d['label'] = d.region + '\n' + d.measure.map({'thr': 'onset', 'half': 'half-peak', 'peak': 'peak'})
x = np.arange(len(d)); a.bar(x - 0.2, d.median_5, 0.38, color=C[5], label='5 Hz'); a.bar(x + 0.2, d.median_40, 0.38, color=C[40], label='40 Hz')
for xi, r in zip(x, d.itertuples()): a.text(xi, max(r.median_5, r.median_40) + 3, f'p={r.p_unpaired:.2f}', ha='center', fontsize=7.5)
a.set(xticks=x, xticklabels=d.label, ylabel='median latency (ms)'); a.tick_params(axis='x', labelsize=8.5); a.legend(fontsize=8.5, frameon=False); sns.despine(ax=a)
a.set_title('C  All latency measures (medians)', loc='left', fontweight='bold', fontsize=10.5)
a = ax[3]; d = L[L.fr_resp]; pw = d.groupby(['date', 'fibre', 'hz']).frontal_lat_thr.mean().unstack().dropna()
for v5, v40 in zip(pw[5], pw[40]): a.plot([0, 1], [v5, v40], color='0.7', lw=0.9)
a.scatter(np.zeros(len(pw)), pw[5], color=C[5], s=30, zorder=3); a.scatter(np.ones(len(pw)), pw[40], color=C[40], s=30, zorder=3)
pp = T[(T.region == 'frontal') & (T.measure == 'thr')].p_paired.iat[0]
a.set(xticks=[0, 1], xticklabels=['5 Hz', '40 Hz'], xlim=(-0.4, 1.4), ylabel='frontal onset latency (ms)'); sns.despine(ax=a)
a.set_title(f'D  Frontal, same day and fibre (n = {len(pw)} pairs)\n    Wilcoxon p = {pp:.2f}', loc='left', fontweight='bold', fontsize=10.5)
fig.suptitle('MUA onset latency: 5 Hz vs 40 Hz blue AC stimulation', fontsize=13, x=0.02, ha='left', y=1.06)
fig.savefig(RES + '/figures/latency_5_vs_40hz.png', dpi=180, bbox_inches='tight')
