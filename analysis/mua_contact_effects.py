"""Per-contact light-evoked MUA effect for the 86 AC-stim sessions (both probes).
Laser probe: train (0-1000 ms) vs baseline (-500-0). Other probe: onset (50-200 ms) vs baseline.
effect_z = mean PSTH z (5 ms bins, baseline-normalised) in the window; also log2 ratio and BH q per probe."""
import numpy as np, pandas as pd, os
from matio import load_from_mat
from scipy.stats import wilcoxon
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'; DATA = H + '/2025_macaque_opto'
BASE, TRAIN, ONSET = (-500, 0), (0, 1000), (50, 200); WIN, BIN = (-500, 1500), 5
EDGES = np.arange(WIN[0], WIN[1] + BIN, BIN); TC = EDGES[:-1] + BIN / 2
M = pd.read_csv(RES + '/mua_ac_stim_session_measures.csv')
inc = pd.read_csv(RES + '/session_inclusion.csv').set_index('session')
def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n); prev = 1.0
    for rank, i in reversed(list(enumerate(o, 1))): prev = min(prev, p[i] * n / rank); q[i] = prev
    return q
counts = lambda x, on, w: np.array([np.sum((x >= o + w[0]) & (x < o + w[1])) for o in on], float) / (np.diff(w)[0] / 1000)
out = RES + '/mua_contact_effects.csv'
done = set(pd.read_csv(out).session) if os.path.exists(out) else set()
rows = []
for s in M.session:
    if s in done: continue
    X = np.load(f'{RES}/mua_chunked/{s}.npz', allow_pickle=True); n_ms = X['n_ms']; X = X['xings']
    on = load_from_mat(f'{DATA}/{s}.mat', variable_names=['opto_event'])['opto_event']['laserOnset_ms'].to_numpy(float)
    on = on[np.isfinite(on)]; on = on[(on + WIN[0] >= 0) & (on + WIN[1] <= n_ms)]
    lp = int(inc.loc[s, 'laser_probe'])
    for k in (1, 2):
        w = TRAIN if k == lp else ONSET; ps, rr = [], []
        for site in range(16):
            c = (k - 1) * 16 + site; x = X[c]
            h = np.histogram(np.concatenate([x[(x >= o + WIN[0]) & (x < o + WIN[1])] - o for o in on]), EDGES)[0] / len(on) / (BIN / 1000)
            z = (h - h[TC < 0].mean()) / (h[TC < 0].std() + 1e-9)
            b, t = counts(x, on, BASE), counts(x, on, w)
            ps.append(wilcoxon(t, b).pvalue if np.any(t != b) else 1.0)
            rr.append(dict(session=s, probe=k, site=site + 1, role='laser' if k == lp else 'recorded', window=f'{w[0]}-{w[1]} ms',
                           effect_z=z[(TC >= w[0]) & (TC < w[1])].mean(), log2_ratio=np.log2((t.mean() + 0.5) / (b.mean() + 0.5)),
                           rate_base=b.mean(), n_trains=len(on)))
        for r, q in zip(rr, bh(ps)): r['q'] = q
        rows += rr
D = pd.DataFrame(rows)
if done: D = pd.concat([pd.read_csv(out), D])
D.to_csv(out, index=False); print(D.session.nunique(), 'sessions'); print(D.groupby('role')[['effect_z', 'log2_ratio']].describe(percentiles=[.5, .9, .99]).T.round(2))
