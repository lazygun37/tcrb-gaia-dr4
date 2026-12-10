"""Test of the UV continuum envelope used for the 2175 A reddening fit: 10th / 25th percentile (as in uv_reddening.py)
vs median vs 2.5-sigma-clipped median of the unmasked pixels per bin; also per-bin S/N and skewness of the pixel
distribution (residual emission would make it skewed).

    PYTHONPATH=. python tcrb_paper/scripts/uv_envelope_test.py
"""
import sys, itertools, numpy as np, pandas as pd
sys.path.insert(0, 'tcrb_paper/scripts')
import uv_reddening as U
from scipy.stats import skew

def continuum(w, f, e, binw, mode, lo, hi):
    m = (w > lo) & (w < hi)
    for lc, hw in U.LINES.items(): m &= np.abs(w - lc) > hw
    for a, b in U.FEII: m &= ~((w > a) & (w < b))
    edges = np.arange(lo, hi + binw, binw); xs, ys, es, sn, sk = [], [], [], [], []
    for a, b in zip(edges[:-1], edges[1:]):
        s = m & (w >= a) & (w < b)
        if s.sum() < 0.3 * binw / np.median(np.diff(w)): continue
        v = f[s]
        if mode == 'clip':
            k = np.ones(len(v), bool)
            for _ in range(5):
                med = np.median(v[k]); sd = 1.4826 * np.median(np.abs(v[k] - med))
                k = np.abs(v - med) < 2.5 * sd
            c = np.median(v[k]); vv = v[k]
        else:
            c = np.percentile(v, mode); vv = v
        sc = 1.4826 * np.median(np.abs(vv - np.median(vv))) / np.sqrt(len(vv)) * 2.5
        xs.append(np.mean(w[s])); ys.append(c); es.append(np.hypot(sc, 0.03 * c))
        sn.append(np.median(v / e[s])); sk.append(skew((v - np.median(v)) / np.median(e[s])))
    return [np.array(t) for t in (xs, ys, es, sn, sk)]

rows = []; diag = []
for v, model, (lo, hi), binw, mode in itertools.product(U.VISITS, ("powerlaw", "curved"), ((1600, 3100), (1700, 2900)), (20, 30), (10, 25, 50, 'clip')):
    w, f, e = U.load(v)
    lo_eff = max(lo, w.min() + 5)
    x, y, er, sn, sk = continuum(w, f, e, binw, mode, lo_eff, min(hi, w.max() - 5))
    E, sE, chi, p = U.fit(x, y, er, model)
    rows.append(dict(visit=v, model=model, range=f"{int(lo_eff)}-{hi}", bin=binw, env=str(mode), E=round(E, 3), sE=round(sE, 3), chi2nu=round(chi, 2)))
    if model == 'powerlaw' and binw == 20 and mode == 50:
        for xi, s_, k_ in zip(x, sn, sk): diag.append(dict(visit=v, range=f"{int(lo_eff)}-{hi}", lam=xi, sn=s_, skew=k_))
t = pd.DataFrame(rows).drop_duplicates(subset=['visit','model','range','bin','env'])
print(t.pivot_table(index=['visit','model','range','bin'], columns='env', values='E').to_string())
print(t.pivot_table(index=['visit','model','range','bin'], columns='env', values='chi2nu').to_string())
d = pd.DataFrame(diag).drop_duplicates(subset=['visit','lam'])
d['band'] = pd.cut(d.lam, [1600, 1900, 2050, 2300, 2600, 3100])
print(d.groupby(['visit','band'], observed=True).agg(sn=('sn','median'), skew=('skew','median'), n=('sn','size')).round(2).to_string())
