"""Generate source-traceable, 160 mm report figures with Matplotlib only."""
from __future__ import annotations

import csv
import json
import math
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import (auc, mean_absolute_error, r2_score, roc_curve)


ROOT = Path(__file__).resolve().parents[2]
EXP = ROOT / "experiment"
OUT = EXP / "report_figures"
OUT.mkdir(parents=True, exist_ok=True)
WIDTH = 160 / 25.4
DPI = 300
FONT = "Malgun Gothic"
plt.rcParams.update({
    "font.family": FONT,
    "font.size": 9,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "axes.unicode_minus": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

sources: list[dict[str, str | int]] = []
made: list[str] = []
missing: list[str] = []


def rel(path: Path) -> str:
    return path.relative_to(ROOT).as_posix()


def add_sources(figure: str, entries: list[tuple[Path, list[str], int | str]]) -> None:
    for path, columns, rows in entries:
        sources.append({
            "figure_file": figure,
            "source_path": rel(path),
            "used_columns": "; ".join(columns),
            "row_count": rows,
        })


def caption(fig, text: str, source_text: str, bottom: float = 0.10) -> None:
    paths = source_text.split("; ")
    source = "자료: " + "\n".join(("      " if i else "") + p for i, p in enumerate(paths))
    source_size = 6.4
    source_height = (source_size / 72 * 1.15 / fig.get_figheight()) * len(paths)
    source_y = 0.018
    caption_y = source_y + source_height + 0.012
    fig.text(0.5, caption_y, text, ha="center", va="bottom", fontsize=9)
    fig.text(0.5, source_y, source, ha="center", va="bottom", fontsize=source_size, linespacing=1.15)
    fig.subplots_adjust(bottom=bottom)


def save(fig, filename: str) -> None:
    fig.savefig(OUT / filename, dpi=DPI, facecolor="white")
    plt.close(fig)
    made.append(filename)


def make_funnel() -> None:
    path = EXP / "final_selection" / "final_funnel.csv"
    if not path.is_file():
        missing.append("funnel.png: experiment/final_selection/final_funnel.csv 없음")
        return
    df = pd.read_csv(path, encoding="utf-8-sig")
    if "stage_id" not in df or "n" not in df or "threshold" not in df:
        missing.append("funnel.png: 단계 수/임계값 열 없음")
        return
    # Keep the main 21-step flow through final; strict sensitivity is a separate branch.
    final_i = df.index[df.stage_id.eq("final")]
    if len(final_i):
        df = df.loc[: int(final_i[0])].copy()
    selected_ids = ["input", "ro5", "activity", "organic", "docked", "pose_quality", "review20", "pains", "final"]
    full = df.copy()
    full["included_in_funnel_figure"] = full.stage_id.isin(selected_ids)
    full.to_csv(OUT / "funnel_full_stages.csv", index=False, encoding="utf-8-sig")
    by_id = df.set_index("stage_id")
    absent = [stage_id for stage_id in selected_ids if stage_id not in by_id.index]
    if absent:
        missing.append(f"funnel.png: 주요 단계 자료 없음 ({', '.join(absent)})")
        return
    display = [
        ("ChEMBL 37", "전체 배포 chemreps"),
        ("Ro5 통과", "MW >500, cLogP >5; HBD >5, HBA >10 중 위반 ≤1"),
        ("활성 기준 통과", "jh2_mixed_classifier_score ≥0.10"),
        ("금속·무기 제외", "금속 없음; 유기 구조 기준 통과"),
        ("대조군 합쳐 도킹", "주 후보 + 유사도 대조군; 준비·도킹 성공"),
        ("포즈 신뢰도 통과", "CNNscore ≥0.80인 포즈 1개 이상"),
        ("검토 목록", "A/B 각 상위 10개"),
        ("용해도·ADMET·PAINS", "배포 용해도 모델 예측 logS ≥-5.407; 백분위 ≤98.3/≥1.745; PAINS 0"),
        ("최종 후보", "도킹 LE ≥0.300"),
    ]
    counts = [int(by_id.loc[sid, "n"]) for sid in selected_ids]
    labels = [name + "\n" + textwrap.fill(threshold, width=48) for name, threshold in display]
    fig, ax = plt.subplots(figsize=(WIDTH, 130 / 25.4))
    y = np.arange(len(selected_ids))
    vals = np.asarray(counts, dtype=float)
    ax.barh(y, vals, color="#3B6F8F", height=0.68)
    ax.set_xscale("log")
    ax.set_xlim(1, vals.max() * 1.65)
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    ax.set_xlabel("남은 수 (로그 축)")
    ax.grid(axis="x", color="#B8B8B8", linewidth=0.45, alpha=0.7)
    for yi, v in zip(y, vals):
        ax.text(v * 1.04, yi, f"{int(v):,}", va="center", ha="left", fontsize=7.7)
    ax.tick_params(axis="y", pad=5, labelsize=7.3)
    caption(fig, "전체 후보 축소 주 흐름", "experiment/final_selection/final_funnel.csv", 0.20)
    fig.subplots_adjust(left=0.52, right=0.92, top=0.97, bottom=0.21)
    save(fig, "funnel.png")
    add_sources("funnel.png", [
        (path, ["stage_id", "parent_stage", "stage", "n", "threshold"], len(df)),
        (OUT / "funnel_full_stages.csv", ["all stage fields", "included_in_funnel_figure"], len(full)),
    ])


def make_ro5() -> None:
    path = EXP / "screen_full" / "audit_full.csv"
    if not path.is_file():
        missing.append("ro5_distributions.png: experiment/screen_full/audit_full.csv 없음")
        return
    specs = [
        ("MW", "분자량 (Da)", 500, (0, 2000), 100),
        ("cLogP", "cLogP", 5, (-10, 15), 100),
        ("HBD", "수소 결합 공여체 수", 5, (0, 20), 41),
        ("HBA", "수소 결합 수용체 수", 10, (0, 30), 61),
    ]
    edges = {col: np.linspace(lo, hi, bins + 1) for col, _, _, (lo, hi), bins in specs}
    hist = {col: np.zeros(len(e) - 1, dtype=np.int64) for col, e in edges.items()}
    outside = {col: 0 for col, *_ in specs}
    row_count = 0
    try:
        for chunk in pd.read_csv(path, usecols=[s[0] for s in specs], chunksize=100_000):
            row_count += len(chunk)
            for col, *_ in specs:
                x = pd.to_numeric(chunk[col], errors="coerce").dropna().to_numpy()
                hist[col] += np.histogram(x, bins=edges[col])[0]
                outside[col] += int(((x < edges[col][0]) | (x > edges[col][-1])).sum())
    except (ValueError, KeyError) as exc:
        missing.append(f"ro5_distributions.png: 열 읽기 실패 ({exc})")
        return
    if row_count == 0:
        missing.append("ro5_distributions.png: 원자료 행 없음")
        return
    fig, axes = plt.subplots(2, 2, figsize=(WIDTH, 4.45), constrained_layout=False)
    for ax, (col, label, threshold, _, _) in zip(axes.flat, specs):
        counts = hist[col]
        total = counts.sum()
        centers = (edges[col][:-1] + edges[col][1:]) / 2
        widths = np.diff(edges[col])
        ax.bar(centers, counts / max(total, 1), width=widths, color="#3B6F8F", edgecolor="none", align="center")
        ax.axvline(threshold, color="#A33D35", linewidth=1.2, label=f"제외 경계 {threshold}")
        ax.set_xlabel(label)
        ax.set_ylabel("비율")
        ax.grid(axis="y", color="#B8B8B8", linewidth=0.4, alpha=0.6)
        ax.legend(frameon=False, loc="best")
        if outside[col]:
            ax.text(0.98, 0.93, f"표시 범위 밖 {outside[col]:,}행", transform=ax.transAxes,
                    ha="right", va="top", fontsize=7)
    caption(fig, "Ro5 물성 분포와 위반 경계", "experiment/screen_full/audit_full.csv", 0.16)
    fig.subplots_adjust(left=0.12, right=0.98, top=0.96, bottom=0.20, wspace=0.35, hspace=0.38)
    save(fig, "ro5_distributions.png")
    add_sources("ro5_distributions.png", [(path, ["MW", "cLogP", "HBD", "HBA"], row_count)])


def make_activity_performance() -> None:
    path = EXP / "activity_model" / "predicted_vs_observed.csv"
    if not path.is_file():
        missing.append("activity_model_performance.png: predicted_vs_observed.csv 없음")
        return
    df = pd.read_csv(path)
    required = {"split", "model", "observed_pAffinity", "predicted_pAffinity"}
    if not required.issubset(df.columns):
        missing.append("activity_model_performance.png: 예측/실측 열 없음")
        return
    model = "MLP_GPU" if "MLP_GPU" in set(df.model) else str(df.model.iloc[0])
    d = df.loc[(df.split == "test") & (df.model == model)].dropna(
        subset=["observed_pAffinity", "predicted_pAffinity"])
    if len(d) == 0:
        missing.append("activity_model_performance.png: scaffold test 예측 행 없음")
        return
    obs = d.observed_pAffinity.to_numpy(float)
    pred = d.predicted_pAffinity.to_numpy(float)
    mae = mean_absolute_error(obs, pred)
    r2 = r2_score(obs, pred)
    rho = spearmanr(obs, pred).statistic
    lims = [min(obs.min(), pred.min()) - 0.2, max(obs.max(), pred.max()) + 0.2]
    fig, ax = plt.subplots(figsize=(WIDTH, 4.25))
    ax.scatter(obs, pred, s=20, alpha=0.72, color="#286A8E", edgecolors="none", label=model)
    ax.plot(lims, lims, color="#555555", linewidth=0.9, label="일치선")
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.set_xlabel("실측 pAffinity")
    ax.set_ylabel("예측 pAffinity")
    ax.legend(frameon=False, loc="upper left")
    ax.grid(color="#B8B8B8", linewidth=0.4, alpha=0.55)
    ax.text(0.98, 0.04, f"MAE = {mae:.3f}\nR² = {r2:.3f}\nSpearman ρ = {rho:.3f}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=9)
    caption(fig, "스캐폴드 분할 test 집합의 활성 예측 성능", "experiment/activity_model/predicted_vs_observed.csv", 0.18)
    fig.subplots_adjust(left=0.16, right=0.97, top=0.96, bottom=0.22)
    save(fig, "activity_model_performance.png")
    add_sources("activity_model_performance.png", [(path, ["split", "model", "observed_pAffinity", "predicted_pAffinity"], len(d))])


def ef_curve(y: np.ndarray, score: np.ndarray, fractions: np.ndarray) -> np.ndarray:
    order = np.argsort(-score, kind="mergesort")
    ys = y[order]
    cumulative = np.cumsum(ys)
    npos = max(int(ys.sum()), 1)
    values = []
    for frac in fractions:
        k = max(1, int(math.ceil(frac * len(ys))))
        values.append((cumulative[k - 1] / k) / (npos / len(ys)))
    return np.asarray(values)


def make_independent_eval() -> None:
    ext_path = EXP / "activity_model" / "enhancement" / "strict_classifier_external_scores.csv"
    all_path = EXP / "activity_model" / "enhancement" / "screening_scores_all_cohorts.csv"
    feat_path = EXP / "activity_model" / "enhancement" / "screening_evaluation_features.npy"
    model_path = EXP / "activity_model" / "enhancement" / "descriptor_only_baseline.joblib"
    if not all(p.is_file() for p in [ext_path, all_path, feat_path, model_path]):
        missing.append("roc_enrichment.png: descriptor-only independent scores 또는 입력 자료 없음")
        return
    try:
        import joblib
        ext = pd.read_csv(ext_path)
        all_scores = pd.read_csv(all_path, usecols=["record_key"])
        features = np.load(feat_path, mmap_mode="r")
        if len(all_scores) != features.shape[0]:
            raise ValueError("record_key와 feature 행 수 불일치")
        descriptor_model = joblib.load(model_path)
        descriptor_scores = descriptor_model.predict_proba(features[:, 2048:])[:, 1]
        lookup = dict(zip(all_scores.record_key, descriptor_scores))
        ext = ext.copy()
        ext["descriptor_only_score"] = ext.record_key.map(lookup)
    except Exception as exc:
        missing.append(f"roc_enrichment.png: 독립평가 점수 복원 실패 ({type(exc).__name__}: {exc})")
        return
    models = [
        ("혼합 MLP", "jh2_mixed_classifier_MLP", "#176B87"),
        ("WT MLP", "jh2_wt_classifier_MLP", "#D17A22"),
        ("물성 대조", "descriptor_only_score", "#5B8E4B"),
    ]
    if "label" not in ext or any(col not in ext for _, col, _ in models):
        missing.append("roc_enrichment.png: 독립 평가 label/점수 열 누락")
        return
    y = ext.label.to_numpy(dtype=int)
    if y.sum() == 0:
        missing.append("roc_enrichment.png: 독립 평가 양성 행 없음")
        return
    ef_ceiling = len(y) / int(y.sum())
    frac = np.r_[np.linspace(0.001, 0.02, 80), np.linspace(0.021, 0.10, 40)]
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 4.55))
    metrics = {}
    for name, col, color in models:
        score = ext[col].to_numpy(dtype=float)
        fpr, tpr, _ = roc_curve(y, score)
        roc_auc = auc(fpr, tpr)
        ef = ef_curve(y, score, frac)
        k = max(1, int(math.ceil(0.01 * len(y))))
        ef1 = ef_curve(y, score, np.array([0.01]))[0]
        metrics[name] = (roc_auc, ef1, k)
        axes[0].plot(fpr, tpr, linewidth=1.4, color=color, label=f"{name} (AUC {roc_auc:.3f})")
        axes[1].plot(frac * 100, ef, linewidth=1.4, color=color,
                     label=f"{name} (EF₁% {ef1:.1f})")
    axes[0].plot([0, 1], [0, 1], color="#666666", linestyle="--", linewidth=0.8)
    axes[0].set_xlabel("위양성률")
    axes[0].set_ylabel("진양성률")
    axes[0].legend(frameon=False, loc="lower right", fontsize=7)
    axes[0].grid(color="#B8B8B8", linewidth=0.4, alpha=0.55)
    axes[1].axvline(1, color="#666666", linestyle="--", linewidth=0.8)
    axes[1].axhline(ef_ceiling, color="#333333", linestyle="--", linewidth=1.0)
    axes[1].set_ylim(0, ef_ceiling * 1.35)
    axes[1].text(0.11, ef_ceiling + ef_ceiling * 0.025,
                 f"이론 최대 {ef_ceiling:.1f}", ha="left", va="bottom", fontsize=8, color="#222222")
    mixed_ef1 = metrics["혼합 MLP"][1]
    axes[1].scatter([1], [mixed_ef1], s=28, color=models[0][2], edgecolors="white",
                    linewidths=0.5, zorder=5)
    axes[1].set_xscale("log")
    axes[1].set_xticks([0.1, 1, 10], labels=["0.1", "1", "10"])
    axes[1].set_xlabel("상위 선별 비율 (%)")
    axes[1].set_ylabel("Enrichment factor")
    axes[1].legend(frameon=True, framealpha=1.0, facecolor="white", edgecolor="white",
                   loc="upper right", fontsize=7)
    axes[1].grid(color="#B8B8B8", linewidth=0.4, alpha=0.55)
    caption(fig, f"독립 평가 ({int(y.sum())} 양성, {len(y) - int(y.sum()):,}개 미실험 배경은 음성 가정): ROC 및 상위 선별 비율별 enrichment",
            "experiment/activity_model/enhancement/strict_classifier_external_scores.csv; "
            "experiment/activity_model/enhancement/screening_scores_all_cohorts.csv; "
            "experiment/activity_model/enhancement/screening_evaluation_features.npy; "
            "experiment/activity_model/enhancement/descriptor_only_baseline.joblib", 0.41)
    fig.subplots_adjust(left=0.11, right=0.99, top=0.97, bottom=0.42, wspace=0.38)
    save(fig, "roc_enrichment.png")
    add_sources("roc_enrichment.png", [
        (ext_path, ["record_key", "label", "jh2_mixed_classifier_MLP", "jh2_wt_classifier_MLP", "descriptor_only_score (inferred from model + feature matrix)"], len(ext)),
        (all_path, ["record_key"], len(all_scores)),
        (feat_path, ["screening_evaluation_features[:,2048:]"], int(features.shape[0])),
        (model_path, ["fitted descriptor-only model"], "N/A"),
    ])
    print("Independent evaluation metrics:", json.dumps(metrics, ensure_ascii=False))


def make_order_comparison() -> None:
    path = EXP / "admet_ai_full" / "funnel_comparison.json"
    if not path.is_file():
        missing.append("funnel_order_comparison.png: experiment/admet_ai_full/funnel_comparison.json 없음")
        return
    try:
        data = json.loads(path.read_text(encoding="utf-8-sig"))
        rows = pd.DataFrame(data["results"])
        row = rows.loc[rows.level.eq("normal")].iloc[0]
        activity_h = float(row.activity_first_total_estimated_seconds) / 3600
        admet_h = float(row.ADMET_first_total_estimated_seconds) / 3600
        ratio = admet_h / activity_h
        final_n = int(row.final_organic_candidates)
        overlap = int(row.final_overlap)
        jaccard = float(row.Jaccard)
    except Exception as exc:
        missing.append(f"funnel_order_comparison.png: 비교 자료 해석 실패 ({exc})")
        return
    if not math.isclose(final_n, overlap) or not math.isclose(jaccard, 1.0, abs_tol=1e-12):
        missing.append("funnel_order_comparison.png: 같은 최종 후보 집합이라는 근거 불일치")
        return
    fig, ax = plt.subplots(figsize=(WIDTH, 3.6))
    vals = [activity_h, admet_h]
    labels = ["활성 먼저", "ADMET 먼저"]
    colors = ["#3B6F8F", "#C27A32"]
    y = np.arange(2)
    bars = ax.barh(y, vals, color=colors, height=0.5)
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    ax.set_xlabel("예상 실행 시간 (시간)")
    ax.grid(axis="x", color="#B8B8B8", linewidth=0.45, alpha=0.65)
    ax.set_xlim(0, admet_h * 1.28)
    ax.text(activity_h + 0.12, 0, f"{activity_h * 60:.1f}분", va="center", fontsize=9)
    ax.text(admet_h + 0.12, 1, f"{admet_h:.2f}시간", va="center", fontsize=9)
    ax.text(0.98, 0.95, f"약 {ratio:.1f}배\n최종 후보 {final_n:,}개, 동일 집합 (Jaccard {jaccard:.2f})",
            transform=ax.transAxes, ha="right", va="top", fontsize=9)
    caption(fig, "정상 ADMET 기준의 선별 순서별 예상 계산 시간",
            "experiment/admet_ai_full/funnel_comparison.json", 0.18)
    fig.subplots_adjust(left=0.20, right=0.97, top=0.94, bottom=0.21)
    save(fig, "funnel_order_comparison.png")
    add_sources("funnel_order_comparison.png", [(path,
                ["level", "activity_first_total_estimated_seconds", "ADMET_first_total_estimated_seconds", "final_organic_candidates", "final_overlap", "Jaccard"],
                len(rows))])


def make_generated_space() -> None:
    summary_path = EXP / "reinvent4_expansion" / "analysis" / "scaffold_summary.csv"
    passed_path = EXP / "reinvent4_expansion" / "final_filter" / "passed_candidates_report.csv"
    reference_path = EXP / "reinvent4_expansion" / "final_filter" / "original_final_5_scaffold_context.csv"
    if not all(p.is_file() for p in [summary_path, passed_path, reference_path]):
        missing.append("generated_chemical_space.png: 스캐폴드 요약/최종 후보 자료 없음")
        return
    summary = pd.read_csv(summary_path, encoding="utf-8-sig")
    stages = ["all_valid_unique_generated", "all_filtered_novel_generated", "docking_input", "CNNscore_ge_0p80"]
    selected = summary.set_index("population").loc[stages]
    passed = pd.read_csv(passed_path)
    ref = pd.read_csv(reference_path)
    if "bm_scaffold_recomputed" not in passed or "bemis_murcko_scaffold" not in ref:
        missing.append("generated_chemical_space.png: Bemis–Murcko scaffold 열 누락")
        return
    counts = selected.distinct_scaffolds_including_acyclic_bucket.astype(int).tolist()
    counts.append(int(passed.bm_scaffold_recomputed.nunique(dropna=True)))
    labels = ["유효 고유 생성물", "신규 구조 필터", "도킹 입력", "CNNscore ≥ 0.80", "최종 필터 통과"]
    # Existing final candidates are shown as a separate reference group.
    existing = int(ref.bemis_murcko_scaffold.nunique(dropna=True))
    labels.append("기존 최종 후보")
    values = counts + [existing]
    colors = ["#3B6F8F"] * 5 + ["#777777"]
    fig, ax = plt.subplots(figsize=(WIDTH, 4.35))
    x = np.arange(len(values))
    bars = ax.bar(x, values, color=colors, width=0.68)
    ax.set_yscale("log")
    ax.set_xticks(x, labels, rotation=24, ha="right")
    ax.set_ylabel("고유 Bemis–Murcko 골격 수 (로그 축)")
    ax.grid(axis="y", color="#B8B8B8", linewidth=0.4, alpha=0.6)
    ax.bar_label(bars, labels=[f"{v:,}" for v in values], padding=3, fontsize=8)
    caption(fig, "REINVENT 생성물의 화학 공간 축소와 기존 후보 비교",
            "experiment/reinvent4_expansion/analysis/scaffold_summary.csv; "
            "experiment/reinvent4_expansion/final_filter/passed_candidates_report.csv; "
            "experiment/reinvent4_expansion/final_filter/original_final_5_scaffold_context.csv", 0.25)
    fig.subplots_adjust(left=0.13, right=0.98, top=0.97, bottom=0.30)
    save(fig, "generated_chemical_space.png")
    add_sources("generated_chemical_space.png", [
        (summary_path, ["population", "distinct_scaffolds_including_acyclic_bucket"], len(summary)),
        (passed_path, ["bm_scaffold_recomputed (unique count)"], len(passed)),
        (reference_path, ["bemis_murcko_scaffold (unique count)"], len(ref)),
    ])


make_funnel()
make_ro5()
make_activity_performance()
make_independent_eval()
make_order_comparison()
make_generated_space()

with (OUT / "sources.csv").open("w", newline="", encoding="utf-8-sig") as f:
    writer = csv.DictWriter(f, fieldnames=["figure_file", "source_path", "used_columns", "row_count"])
    writer.writeheader()
    writer.writerows(sources)

print("Created:", ", ".join(made))
print("Missing:", json.dumps(missing, ensure_ascii=False))
