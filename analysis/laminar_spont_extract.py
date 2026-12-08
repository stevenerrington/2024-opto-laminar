"""Spontaneous-LFP laminar signatures per session and probe (gaps between laser trains, as in laminar_flip.ipynb:
exclude 0-1300 ms after each onset and the 100 ms before it). Three references:
  mono = as recorded; car = probe common-average reference (removes the shared reference signal);
  csd  = second spatial difference, -(V[z-1] - 2V[z] + V[z+1]) (14 inner contacts, sites 2-15; units uV per 150 um^2).
Saves Welch PSDs (512-sample windows) and the contact x contact correlation of the CAR signal in two bands
(alpha-beta 10-30 Hz, gamma 50-150 Hz), from which a supra/infra block boundary can be estimated.
Resumable: re-run until all sessions are cached. Output: results/laminar_spont/<session>.npz"""
import numpy as np, pandas as pd, h5py, os, time
from matio import load_from_mat
from scipy.signal import welch, butter, sosfiltfilt
H = os.environ['HOME'] + '/mnt'; REPO = H + '/2024-opto-laminar'; RES = REPO + '/results'; DATA = H + '/2025_macaque_opto'
OUT = RES + '/laminar_spont'; os.makedirs(OUT, exist_ok=True)
FS, WIN, AFTER, BEFORE = 1000, 512, 1300, 100
PROBES = {1: np.arange(16), 2: np.arange(16, 32)}
BANDS = {'ab': (10, 30), 'gamma': (50, 150)}
SOS = {k: butter(4, b, btype='bandpass', fs=FS, output='sos') for k, b in BANDS.items()}
def interpolate_bad(lfp):
    sd = lfp.std(axis=1); lfp = lfp.copy(); bad_all = []
    for ch in PROBES.values():
        r = sd[ch] / np.median(sd[ch]); bad = ch[(r < 0.1) | (r > 5.0)]; good = [c for c in ch if c not in bad]
        for b in bad:
            nb = [max([c for c in good if c < b], default=None), min([c for c in good if c > b], default=None)]
            lfp[b] = lfp[[c for c in nb if c is not None]].mean(axis=0)
        bad_all += list(bad)
    return lfp, set(bad_all)
o = pd.read_csv(RES + '/opto_log_curated.csv')
sessions = o[o.val_usable == True].session
t0 = time.time(); done = 0
for s in sessions:
    out = f'{OUT}/{s}.npz'
    if os.path.exists(out): done += 1; continue
    if time.time() - t0 > 150: break
    f = f'{DATA}/{s}.mat'
    with h5py.File(f, 'r') as h: lfp = h['lfp'][()].T.astype(np.float64)
    on = load_from_mat(f, variable_names=['opto_event'])['opto_event']['laserOnset_ms'].to_numpy(float); on = on[np.isfinite(on)]
    ok = np.ones(lfp.shape[1], bool)
    for t in on: a = int(t); ok[max(a - BEFORE, 0):min(a + AFTER, ok.size)] = False
    edges = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
    starts = np.array([a + j * WIN for a, b in zip(edges[::2], edges[1::2]) for j in range((b - a) // WIN)], int)
    lfp, bad = interpolate_bad(lfp)
    res = dict(n_windows=len(starts), bad=np.array(sorted(bad)))
    for k, ch in PROBES.items():
        x = lfp[ch]; car = x - np.median(x, axis=0, keepdims=True); csd = -(x[:-2] - 2 * x[1:-1] + x[2:])
        for name, sig in (('mono', x), ('car', car), ('csd', csd)):
            seg = np.stack([sig[:, a:a + WIN] for a in starts], 1)            # (ch, windows, WIN)
            fr, P = welch(seg, fs=FS, nperseg=WIN, axis=-1)
            res[f'p{k}_{name}'] = P.mean(1)[:, fr <= 160].astype(np.float32)
        for bn, sos in SOS.items():
            y = sosfiltfilt(sos, car, axis=1)[:, ok]
            res[f'p{k}_corr_{bn}'] = np.corrcoef(y).astype(np.float32)
    res['freqs'] = fr[fr <= 160]
    np.savez_compressed(out, **res); done += 1
print(f'{done} of {len(sessions)} sessions cached ({time.time() - t0:.0f} s)')
