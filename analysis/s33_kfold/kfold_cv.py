"""Supplement S33: repeated K-fold cross-validation with whole PSUs assigned to folds.

Extract Supplementary Materials 4-6 into one directory, then:
    python kfold_cv.py ROOT OUTPUT_DIRECTORY

Settings fixed before results were examined: K = 10 repeated 20 times (main), K = 5 repeated 20 times (check).
Every fold repeats standardisation, fitting and threshold selection inside its training PSUs. The six predictors
and linear age are fixed. Thresholds use inner K-fold predictions and target Bang's referral in the training PSUs.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
root, out = Path(sys.argv[1]) / 'reproducibility', Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
raw = pd.read_csv(root/'main_inputs/full_base.csv').set_index('SEQN')
ids = pd.concat([pd.read_csv(root/f'main_archive/{f}.csv').SEQN for f in ('development_oof', 'evaluation_predictions')])
d = raw.loc[ids]; assert len(d) == 24629
y = (d.hba1c.to_numpy() >= 6.5)*1.; wt = d.wt.to_numpy(); age = d.age.to_numpy(); cyc = d.cycle.to_numpy()
X = np.column_stack([np.ones(len(d)), age/10-5, 10*(d.waist/d.height-.55), d.male, d.famhx, d.htn, d.inactive])
inch = d.waist.to_numpy()/2.54
waist = np.where(d.male == 1, np.digitize(inch, [37, 40, 50]), np.digitize(inch, [31.5, 35, 49]))
bang = np.digitize(age, [40, 50, 60])+np.maximum(waist, np.digitize(d.bmi, [25, 30, 40]))+X[:, 3:7].sum(1)-1
bref = (bang >= 5)*1.
key = d.cycle+'/'+d.strata.astype(str)+'/'+d.psu.astype(str); stratum = (d.cycle+'/'+d.strata.astype(str)).to_numpy()
mult = pd.read_csv(root/'main_inputs/replicate_multipliers.csv').set_index('PSU_key')
row = mult.index.get_indexer(key); assert row.min() >= 0; M = mult.to_numpy()
expit = lambda v: 1/(1+np.exp(-v))

def fit(x, t, v):
    v = v*len(v)/v.sum(); mu = v@x/len(v); pen = v@(x*x)/len(v)-mu*mu; pen[0] = 0
    b = np.zeros(x.shape[1]); b[0] = -4
    for _ in range(50):
        p = expit(x@b); g = (v*(p-t))@x+pen*b
        if abs(g).max() < 1e-7: return b
        s = np.linalg.solve(x.T@(x*(v*p*(1-p))[:, None])+np.diag(pen), g); b -= s/max(1, abs(s).max()/3)
    raise RuntimeError('no convergence')

def folds(psu, strat, K, rng):
    """Shuffle strata, then PSUs within strata, and deal PSUs to folds in turn: PSUs of a stratum fall in different folds."""
    u = pd.DataFrame(dict(p=psu, s=strat)).drop_duplicates()
    order = [p for s in rng.permutation(u.s.unique()) for p in rng.permutation(u.p[u.s == s].to_numpy())]
    return pd.Series(np.arange(len(order)) % K, index=order).loc[psu].to_numpy()

def cut(p, v, target):
    o = np.argsort(-p); e = np.r_[np.flatnonzero(np.diff(p[o])), len(o)-1]
    return p[o[e[np.argmin(abs(np.cumsum(v[o])[e]/v.sum()-target))]]]

def auc(s, t, v):
    o = np.argsort(s); s, t, v = s[o], t[o], v[o]; g = np.r_[0, np.flatnonzero(np.diff(s))+1]
    a, b = np.add.reduceat(v*t, g), np.add.reduceat(v*(1-t), g); return a@(np.cumsum(b)-b/2)/a.sum()/b.sum()

def summary(i, v, p, f):
    t, B, a = y[i], bref[i], age[i]; r = {}
    r['AUC equation'], r['AUC Bang'] = auc(p, t, v), auc(bang[i], t, v); r['AUC difference'] = r['AUC equation']-r['AUC Bang']
    for n, m in (('', a > 0), (' 20-39', a < 40), (' 40-59', (a >= 40) & (a < 60)), (' >=60', a >= 60)):
        q = v*t*m; e, b = 100*(q@f)/q.sum(), 100*(q@B)/q.sum()
        r['Sensitivity R0'+n], r['Sensitivity Bang'+n], r['Sensitivity difference'+n] = e, b, e-b
    r['Referral R0'], r['Referral Bang'] = 100*(v@f)/v.sum(), 100*(v@B)/v.sum(); r['Referral difference'] = r['Referral R0']-r['Referral Bang']
    r['O:E'] = (v@t)/(v@p); return r

rows, runs = [], []
for name, cy in (('Development 2007-2012', 'EFG'), ('All cycles 2007-2018', 'EFGHIJ')):
    I = np.flatnonzero(np.isin(cyc, list(cy))); psu, st = key.to_numpy()[I], stratum[I]
    for K in (10, 5):
        rng = np.random.default_rng(20261226+K); pts, boot = [], np.zeros((1000, 19))
        for rep in range(20):
            fo = folds(psu, st, K, rng); p, f = np.zeros(len(I)), np.zeros(len(I))
            for k in range(K):
                tr, te = I[fo != k], fo == k; assert not set(psu[fo != k]) & set(psu[te])
                inner = folds(psu[fo != k], st[fo != k], K, rng); q = np.zeros(len(tr))
                for j in range(K): a = tr[inner != j]; q[inner == j] = expit(X[tr[inner == j]]@fit(X[a], y[a], wt[a]))
                h = cut(q, wt[tr], wt[tr]@bref[tr]/wt[tr].sum()); p[te] = expit(X[I[te]]@fit(X[tr], y[tr], wt[tr])); f[te] = p[te] >= h
            pts.append(summary(I, wt[I], p, f)); runs.append(dict(sample=name, K=K, repeat=rep+1, **pts[-1]))
            boot += np.array([list(summary(I, wt[I]*M[row[I], b], p, f).values()) for b in range(1000)])/20
        P = pd.DataFrame(pts); se = boot.std(0, ddof=1)
        for c, m in enumerate(P):
            e = P[m].mean(); lo, hi = np.percentile(boot[:, c], [2.5, 97.5])
            rows.append(dict(sample=name, K=K, measure=m, estimate=e, normal_low=e-1.96*se[c], normal_high=e+1.96*se[c], pct_low=lo, pct_high=hi, split_min=P[m].min(), split_max=P[m].max()))
        print(name, K, len(I), int(y[I].sum()), len(set(psu)), flush=True)
pd.DataFrame(rows).to_csv(out/'kfold_summary.csv', index=False); pd.DataFrame(runs).to_csv(out/'kfold_repeats.csv', index=False)
print(pd.DataFrame(rows).round(4).to_string(index=False))
