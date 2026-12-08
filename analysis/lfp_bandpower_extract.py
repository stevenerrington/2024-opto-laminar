"""Per-trial LFP band power, every bipolar derivation, AC-stim -> frontal-record sessions (validated log).
Baseline -600..-100 ms vs stim 200..700 ms (500 ms windows, multitaper NW=2, K=3, 2 Hz bins). Trains repeat every ~1.9-2.3 s
(1 s on), so the baseline starts >= 300 ms after the previous train's offset; trials with a previous onset < 1.8 s earlier are dropped.
total   = raw trials;  induced = trial minus the session's trial-averaged ERP (removes time-locked evoked/artefact).
Stimulation harmonics (k*f_stim +/- 1.5 Hz) are excluded from band averages for both measures; 'total_all' keeps every bin.
Also saved per trial: power at the stimulation frequency itself (f_stim bin) for total and induced ('fstim').
Resumable: re-run until it reports all sessions cached. Output: results/lfp_bandpower/<session>.npz"""
import numpy as np, pandas as pd, h5py, os, time
from matio import load_from_mat
from scipy.signal.windows import dpss
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'; DATA = H + '/2025_macaque_opto'
OUT = RES + '/lfp_bandpower'; os.makedirs(OUT, exist_ok=True)
FS, WINLEN = 1000, 500
BASE0, STIM0 = -600, 200
MIN_GAP = 1800
FORCE = os.environ.get('FORCE') == '1'          # recompute and overwrite cached sessions
BANDS = {'theta': (4, 9), 'alpha': (8, 13), 'beta': (13, 30), 'low gamma': (30, 60), 'high gamma': (60, 150)}
PROBES = {1: np.arange(16), 2: np.arange(16, 32)}
EXCLUDE = ['troy-opto-2021-08-13d']
NFFT = 1000                                   # zero-padded to a 1 Hz grid (spectral smoothing is still +/- 4 Hz from NW = 2)
TAPERS = dpss(WINLEN, 2, 3); F = np.fft.rfftfreq(NFFT, 1 / FS); KEEPF = F <= 160
def interpolate_bad(lfp):
    sd = lfp.std(axis=1); lfp = lfp.copy(); bad_all = []
    for ch in PROBES.values():
        r = sd[ch] / np.median(sd[ch]); bad = ch[(r < 0.1) | (r > 5.0)]; good = [c for c in ch if c not in bad]
        for b in bad:
            nb = [max([c for c in good if c < b], default=None), min([c for c in good if c > b], default=None)]
            lfp[b] = lfp[[c for c in nb if c is not None]].mean(axis=0)
        bad_all += list(bad)
    return lfp, set(bad_all)
def psd(x):                                    # x: (..., WINLEN) -> (..., nF) power
    x = x - x.mean(-1, keepdims=True)
    return (np.abs(np.fft.rfft(x[..., None, :] * TAPERS, n=NFFT, axis=-1)) ** 2).mean(-2)[..., KEEPF]
o = pd.read_csv(RES + '/opto_log_curated.csv')
sel = o[(o.val_analysis_set == 'AC stim -> VLPFC record') & ~o.session.isin(EXCLUDE)]
t0 = time.time(); n_done = 0
T_START = float(os.environ.get('T_START', t0))
for r in sel.itertuples():
    out = f'{OUT}/{r.session}.npz'
    if os.path.exists(out) and not (FORCE and os.path.getmtime(out) < T_START): n_done += 1; continue
    if time.time() - t0 > 140: break
    f = f'{DATA}/{r.session}.mat'
    with h5py.File(f, 'r') as h: lfp = h['lfp'][()].T.astype(np.float32)
    on = load_from_mat(f, variable_names=['opto_event'])['opto_event']['laserOnset_ms'].to_numpy(float)
    on = np.sort(on[np.isfinite(on)])
    prev_gap = np.r_[np.inf, np.diff(on)]
    on = on[(prev_gap > MIN_GAP) & (on + BASE0 >= 0) & (on + STIM0 + WINLEN <= lfp.shape[1])]   # clean baseline, inside recording
    lfp, bad = interpolate_bad(lfp)
    fstim = int(str(r.laser_freq).split()[0])
    harm = np.zeros(KEEPF.sum(), bool)
    for k in range(1, int(160 / fstim) + 1): harm |= np.abs(F[KEEPF] - k * fstim) <= 1.5
    fk = F[KEEPF]; res = dict(freqs=fk, harm_mask=harm, onsets=on, f_stim=fstim, bands=np.array(list(BANDS)))
    for k, ch in PROBES.items():
        bip = np.diff(lfp[ch], axis=0)                                   # (15, N): derivation d = site d+1 minus site d
        ok = np.array([not ({ch[i], ch[i + 1]} & bad) for i in range(15)])
        idx = lambda t0_: (np.round(on).astype(int)[:, None] + t0_ + np.arange(WINLEN)[None])
        B = bip[:, idx(BASE0)].transpose(1, 0, 2); S = bip[:, idx(STIM0)].transpose(1, 0, 2)   # (trials, 15, WINLEN)
        Bi, Si = B - B.mean(0, keepdims=True), S - S.mean(0, keepdims=True)
        for name, (b, s) in {'total': (B, S), 'induced': (Bi, Si)}.items():
            pb, ps = psd(b), psd(s)                                       # (trials, 15, nF)
            res[f'p{k}_{name}_psd_base'] = pb.mean(0); res[f'p{k}_{name}_psd_stim'] = ps.mean(0)
            for tag, use in [('', ~harm), ('_all', np.ones_like(harm))]:
                if name == 'induced' and tag: continue
                bp = lambda p: np.stack([p[..., (fk >= lo) & (fk < hi) & use].mean(-1) for lo, hi in BANDS.values()], -1)
                res[f'p{k}_{name}{tag}_band_base'] = bp(pb).astype(np.float32); res[f'p{k}_{name}{tag}_band_stim'] = bp(ps).astype(np.float32)
            fi = int(np.argmin(np.abs(fk - fstim)))
            res[f'p{k}_{name}_fstim_base'] = pb[..., fi].astype(np.float32); res[f'p{k}_{name}_fstim_stim'] = ps[..., fi].astype(np.float32)
        res[f'p{k}_ok'] = ok
    np.savez_compressed(out, **res); n_done += 1
print(f'{n_done} of {len(sel)} sessions cached ({time.time() - t0:.0f} s)')
