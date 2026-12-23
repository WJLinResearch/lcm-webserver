"""Historical fingerprint definitions with feature-level score explanations."""
from collections import Counter

import numpy as np


def finite_view(view):
    if view is None:
        return None
    keep = np.isfinite(view["e"])
    if keep.all():
        return view
    return {"keys": tuple(k for k, ok in zip(view["keys"], keep) if ok),
            "e": np.asarray(view["e"])[keep]}


def pair_views(adapter, i, j):
    qp, rp, qm, rm, aq, ar, _ = adapter.inputs(i, j)
    return {"parent": (qp, rp), "molecular": (qm, rm), "carrier": (aq, ar)}


def explain_score(fid, i, j, adapter, panels, native, lcm, landscape_pair):
    left, right = native[i], native[j]
    if fid == "T2":
        a, b = landscape_pair(left.get("S1"), right.get("S1"),
                              adapter.objects[i], adapter.objects[j])
    else:
        if fid.startswith(("P_", "C")) or fid in {"S6", "T1"}:
            left, right = panels["parent"]
        elif fid.startswith("A"):
            left, right = panels["carrier"]
        elif fid.startswith(("F", "D")) or fid == "S2":
            left, right = panels["molecular"]
        a, b = left.get(fid), right.get(fid)
    a, b = finite_view(a), finite_view(b)
    if not a or not b or not a["keys"] or not b["keys"]:
        return np.nan, 0, 0., 0., "missing_measurement", ()
    if fid in {"T3", "T4"}:
        keys_a, keys_b = tuple(a["keys"]), tuple(b["keys"])
        gram = lcm.gram(keys_a, keys_b, fid)
        cutoff = 0.5 * np.exp(-4)
        ia = np.flatnonzero(gram.max(axis=1) >= cutoff)
        ib = np.flatnonzero(gram.max(axis=0) >= cutoff)
        n = min(len(ia), len(ib))
        qa, rb = len(ia) / len(keys_a), len(ib) / len(keys_b)
        if n < lcm.MIN[fid]:
            return np.nan, n, qa, rb, "insufficient_structural_support", ()
        x, y = a["e"][ia], b["e"][ib]
        paired = gram[np.ix_(ia, ib)] @ y
        ax = lcm.self_gram(keys_a, fid)[np.ix_(ia, ia)]
        bx = lcm.self_gram(keys_b, fid)[np.ix_(ib, ib)]
        den = np.sqrt(max(0, x @ ax @ x) * max(0, y @ bx @ y))
        if den <= 1e-14:
            return np.nan, n, qa, rb, "zero_response_norm", ()
        con = x * paired / den
        features = zip((keys_a[h] for h in ia), x, paired, con)
        return float(x @ paired / den), n, qa, rb, "eligible", features
    query = dict(zip(a["keys"], a["e"]))
    ref = dict(zip(b["keys"], b["e"]))
    common = sorted(query.keys() & ref.keys())
    n = len(common)
    qa, rb = n / len(query), n / len(ref)
    if n < lcm.MIN[fid]:
        return np.nan, n, qa, rb, "insufficient_features", ()
    x = np.array([query[key] for key in common])
    y = np.array([ref[key] for key in common])
    w = np.ones(n)
    if fid[0] in "AD":
        classes = [key.split("|")[0] for key in common]
        counts = Counter(classes)
        w = np.array([1 / counts[c] for c in classes])
    den = np.sqrt(np.sum(w * x * x) * np.sum(w * y * y))
    if den <= 1e-14:
        return np.nan, n, qa, rb, "zero_response_norm", ()
    con = w * x * y / den
    return float(np.dot(w * x, y) / den), n, qa, rb, "eligible", zip(common, x, y, con)
