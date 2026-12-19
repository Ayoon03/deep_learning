import csv, json, math, hashlib, sys

src = "common_evaluation_scored.csv"
rows = list(csv.DictReader(open(src, encoding="utf-8-sig")))
scored = [(float(r["chemprop_prediction"]), int(r["label"])) for r in rows]
N = len(scored); A = sum(l for _, l in scored)

def ef_at(k):
    """저장소 공통 규약: selected_n = ceil(비율*N), 컷오프 동률은 기대 양성 수로 배분."""
    s = sorted(scored, key=lambda x: -x[0])
    cutoff = s[k-1][0]
    above = [l for v, l in s if v > cutoff]
    tied  = [l for v, l in s if v == cutoff]
    slots = k - len(above)
    hits = sum(above) + (sum(tied) * slots / len(tied) if tied else 0)
    return {
        "value": (hits/k)/(A/N),
        "selected_n": k,
        "expected_positive_hits": round(hits, 6),
        "recall": hits/A,
        "cutoff_score": cutoff,
        "tied_at_cutoff": len(tied),
        "tie_policy": "uniform expected hits",
        "theoretical_ceiling": (min(A, k)/k)/(A/N),
        "ceiling_fraction": ((hits/k)/(A/N)) / ((min(A, k)/k)/(A/N)),
    }

out = {
    "purpose": "Chemprop D-MPNN enrichment recomputed with the repository-wide top-k convention",
    "convention": "selected_n = ceil(fraction * N); matches activity_model/enhancement/descriptor_only_baseline.json and model_review/README.md",
    "reason": "metrics.json used floor (45 / 226); every other model in this repository uses ceil (46 / 227). Values computed under different k are not comparable in one table.",
    "source_file": src,
    "source_sha256": hashlib.sha256(open(src,'rb').read()).hexdigest(),
    "common_evaluation": {"n": N, "positives": A, "assumed_negatives": N-A,
                          "EF_1pct": ef_at(math.ceil(0.01*N)),
                          "EF_5pct": ef_at(math.ceil(0.05*N))},
}
json.dump(out, open("metrics_matched_k.json","w",encoding="utf-8"), ensure_ascii=False, indent=2)
e1, e5 = out["common_evaluation"]["EF_1pct"], out["common_evaluation"]["EF_5pct"]
print(f"N={N} A={A}")
print(f"EF 1%  k={e1['selected_n']:>3}  hits={e1['expected_positive_hits']:>5}  EF={e1['value']:.3f}  천장={e1['theoretical_ceiling']:.3f}  ({e1['ceiling_fraction']*100:.1f}%)")
print(f"EF 5%  k={e5['selected_n']:>3}  hits={e5['expected_positive_hits']:>5}  EF={e5['value']:.3f}  천장={e5['theoretical_ceiling']:.3f}  ({e5['ceiling_fraction']*100:.1f}%)")
