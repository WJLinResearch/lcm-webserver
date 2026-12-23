"""Advanced evidence exports using the frozen fingerprint definitions."""
from pathlib import Path

import numpy as np
import pandas as pd

from deployment.fingerprint_pair import explain_score, pair_views


def attach_fingerprints(result, query, model, options):
    from cb_common import FullAdapter, FIDS, lcm, landscape_pair

    choice = options["fingerprint"]
    if choice not in {*FIDS, "all"}:
        raise ValueError("Unknown advanced fingerprint")
    selected = "S1" if choice == "all" else choice
    by_id = {r["id"]: r for r in model.records}
    refs = [by_id[k] for k in result["tables"]["profiles"].reference_id]
    targets = sorted({r["target"] for r in refs})
    subset = options.get("subset", "Extended")
    policy = {"Replication-supported":"Core", "Peer-reviewed":"Extended"}.get(subset, subset)
    adapter = FullAdapter([query] + [r["profile"] for r in refs])
    rows, features = [], []
    for j, ref in enumerate(refs, 1):
        allowed = set(ref["fingerprints"].get(policy, [])) if ref["layer"] != "disease" else set(FIDS)
        panels = pair_views(adapter, 0, j)
        for fid in FIDS:
            if fid in allowed:
                score, n, cq, cr, status, evidence = explain_score(
                    fid, 0, j, adapter, panels, adapter.natives, lcm, landscape_pair)
            else:
                score, n, cq, cr, status, evidence = np.nan, None, None, None, "reference_QC", ()
            rows.append((ref["id"], ref["target"], ref["source"], fid, score, n, cq, cr, status))
            if fid == selected:
                features.extend((ref["id"], fid, *v) for v in evidence)
    profiles = pd.DataFrame(rows, columns=["reference_id","target","source","fingerprint","score",
                                          "shared_features","query_coverage","reference_coverage","status"])
    source = profiles.dropna(subset=["score"]).groupby(["fingerprint","target","source"]).agg(
        score=("score","mean"), shared_features=("shared_features","mean"), eligible_references=("score","size"))
    ranks = source.groupby(level=[0,1]).agg(score=("score","mean"), shared_features=("shared_features","mean"),
        eligible_references=("eligible_references","sum"), eligible_sources=("score","size"))
    index = pd.MultiIndex.from_product([FIDS,targets],names=["fingerprint","target"])
    ranks = ranks.reindex(index).reset_index()
    for column in ["eligible_references","eligible_sources"]:
        ranks[column] = ranks[column].fillna(0).astype(int)
    ranks["rank_positive"] = ranks.groupby("fingerprint").score.rank(method="average",ascending=False)
    ranks["rank_inverse"] = ranks.score.where(ranks.score<0).groupby(ranks.fingerprint).rank(method="average")
    ranks["positive_connectivity"] = ranks.score.gt(0)
    ranks["inverse_connectivity"] = ranks.score.lt(0)
    expected = result["tables"]["all_frozen_method_rankings"].query("method=='Species'").set_index("target").score
    actual = ranks.query("fingerprint=='S1'").set_index("target").score
    if not np.allclose(expected.reindex(actual.index).to_numpy(float),actual.to_numpy(float),
                       equal_nan=True,atol=1e-12,rtol=0):
        raise ValueError("The advanced S1 view differs from frozen Species inference")
    validation = pd.read_csv(Path(__file__).with_name("fingerprint_validation_summary.csv"))
    registry = pd.read_csv(Path(__file__).with_name("fingerprint_registry42.csv"))
    top = actual.dropna().sort_values(ascending=False,kind="stable").head(15).index.tolist()
    chosen = ranks[ranks.fingerprint.eq(selected)].sort_values(["rank_positive","target"],na_position="last")
    if not top:
        top = chosen.dropna(subset=["score"]).head(15).target.tolist()
    heat = ranks[ranks.target.isin(top)].pivot(index="fingerprint",columns="target",values="score")
    heat = heat.reindex(index=FIDS,columns=top).reset_index()
    result["tables"].update(
        all_fingerprint_rankings=ranks, all_fingerprint_profile_scores=profiles,
        fingerprint_eligibility=profiles[["reference_id","target","source","fingerprint","shared_features","status"]].merge(
            registry[["fingerprint","minimum_shared","score_geometry"]],on="fingerprint",how="left",validate="many_to_one"),
        fingerprint_validation_summary=validation, selected_fingerprint_ranking=chosen,
        selected_fingerprint_validation=validation[validation.fingerprint.eq(selected)],
        fingerprint_heatmap=heat,
        selected_fingerprint_feature_contributions=pd.DataFrame(features,columns=["reference_id","fingerprint","feature",
             "query_response","reference_response_or_kernel_projection","contribution"]),
    )
    result["audit"].update(selected_fingerprint=selected,all_fingerprint_scores=True,
        fingerprint_validation_scope="frozen 216 development atlas",
        heatmap_targets="up to 15 highest finite S1 targets, or selected-view targets if S1 unscorable")
    return result
