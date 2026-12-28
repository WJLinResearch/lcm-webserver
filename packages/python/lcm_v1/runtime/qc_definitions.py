import numpy as np
import hashlib
def subs(o, qi, ci):
    out = dict(o)
    ix = list(qi) + [o['nq'] + i for i in ci]
    for name in ['parents', 'mols', 'log_values', 'molecular_log_values', 'class_quantities', 'partial_acyl_quantities', 'measurement_quantities']:
        if name in o:
            out[name] = {k: np.asarray(v)[ix] for k, v in o[name].items()}
    out.update(nq=len(qi), nc=len(ci), qn=[o['qn'][i] for i in qi], cn=[o['cn'][i] for i in ci])
    for key, ix in [('batch_q', qi), ('batch_c', ci)]:
        if key in o:
            out[key] = [o[key][i] for i in ix]
    return out

def halves(o):
    if o.get('summary_only') or not isinstance(o.get('nq'), int) or min(o['nq'], o['nc']) < 2:
        return []
    if o['nq'] == o['nc'] == 3:
        return [(subs(o, [s // 3] if not o.get('paired') else [s % 3], [s % 3]), subs(o, [h for h in range(3) if h != (s // 3 if not o.get('paired') else s % 3)], [h for h in range(3) if h != s % 3])) for s in range(3 if o.get('paired') else 9)]
    bq = o.get('batch_q', [])
    bc = o.get('batch_c', [])
    if len(set(bq)) >= 2 and set(bq) == set(bc):
        first = sorted(set(bq))[0]
        a = subs(o, [h for h, v in enumerate(bq) if v == first], [h for h, v in enumerate(bc) if v == first])
        b = subs(o, [h for h, v in enumerate(bq) if v != first], [h for h, v in enumerate(bc) if v != first])
        for z in [a, b]:
            if len(set(z['batch_q'])) == 1:
                z.pop('batch_q', None)
                z.pop('batch_c', None)
        return [(a, b)]
    parts = []
    for seed in range(3):
        q = sorted(range(o['nq']), key=lambda h: hashlib.sha256(f"{o['source']}|{seed}|{o['qn'][h]}".encode()).hexdigest())
        c = q if o.get('paired') and o['nq'] == o['nc'] else sorted(range(o['nc']), key=lambda h: hashlib.sha256(f"{o['source']}|{seed}|{o['cn'][h]}".encode()).hexdigest())
        qh = max(1, len(q) // 2)
        ch = max(1, len(c) // 2)
        parts.append((subs(o, q[:qh], c[:ch]), subs(o, q[qh:], c[ch:])))
    return parts

def directional(x, y, minn):
    ok = np.isfinite(x) & np.isfinite(y) & (x != 0) & (y != 0)
    x = x[ok] > 0
    y = y[ok] > 0
    if len(x) < minn:
        return (np.nan, np.nan)
    tp = int(np.sum(x & y))
    tn = int(np.sum(~x & ~y))
    fp = int(np.sum(~x & y))
    fn = int(np.sum(x & ~y))
    den = np.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return (float(np.mean(x == y)), (tp * tn - fp * fn) / den if den > 0 else np.nan)

def strength(o, v, seed):
    empty = (np.nan, np.nan, np.nan, 'insufficient sample-level controls')
    if not v or v.get('z') is None or o.get('summary_only') or (not isinstance(o.get('nq'), int)) or (min(o['nq'], o['nc']) < 2):
        return empty
    rms = float(np.sqrt(np.mean(v['e'] ** 2)))
    if o.get('paired'):
        return (rms, np.nan, np.nan, 'paired sham unavailable')
    z = v['z']
    cc = z[o['nq']:]
    rng = np.random.default_rng(20261203 + seed)
    null = []
    for _ in range(256):
        if 'batch_q' in o:
            ds = []
            for batch in sorted(set(o['batch_q'])):
                c = cc[np.array(o['batch_c']) == batch]
                nq = sum((x == batch for x in o['batch_q']))
                ds.append(c[rng.integers(len(c), size=nq)].mean(0) - c[rng.integers(len(c), size=len(c))].mean(0))
            ef = np.mean(ds, axis=0)
        else:
            ef = cc[rng.integers(len(cc), size=o['nq'])].mean(0) - cc[rng.integers(len(cc), size=len(cc))].mean(0)
        null.append(float(np.sqrt(np.mean(ef ** 2))))
    return (rms, float(np.quantile(null, 0.9)), float(np.quantile(null, 0.95)), '256 whole-control-vector bootstrap; dependent diagnostic')
