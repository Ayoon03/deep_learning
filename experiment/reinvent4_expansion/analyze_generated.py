"""Compare completed REINVENT analogue docking with the five frozen references.

No training, docking, additional candidate selection, or confirmation occurs here.
The main comparison uses the existing CNNscore >= 0.80, then lowest-affinity pose
rule. An unrestricted best-affinity comparison is explicitly a sensitivity run.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem.Scaffolds import MurckoScaffold


CUTOFF = 0.80
METRICS = ("affinity", "CNNaffinity", "ligand_efficiency_docking")
METRIC_LABELS = {
    "affinity": "Affinity (kcal/mol; lower preferred)",
    "CNNaffinity": "CNNaffinity (predicted pK; higher preferred)",
    "ligand_efficiency_docking": "Docking LE (kcal/mol/heavy atom; higher preferred)",
}


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def clean_json(value):
    if isinstance(value, dict):
        return {str(k): clean_json(v) for k, v in value.items()}
    if isinstance(value, (tuple, list, np.ndarray)):
        return [clean_json(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating, float)):
        return float(value) if math.isfinite(value) else None
    if isinstance(value, (np.bool_,)):
        return bool(value)
    return value


def write_json(path: Path, value) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(clean_json(value), indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def table(path: Path, frame: pd.DataFrame) -> None:
    for suffix in (".parquet", ".csv"):
        output = path.with_suffix(suffix)
        tmp = output.with_suffix(output.suffix + ".tmp")
        if suffix == ".parquet":
            frame.to_parquet(tmp, index=False)
        else:
            frame.to_csv(tmp, index=False, encoding="utf-8-sig")
        os.replace(tmp, output)


def chem_properties(smiles: str) -> dict:
    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None or mol.GetNumHeavyAtoms() == 0:
        raise ValueError(f"Invalid structure in completed molecular table: {smiles!r}")
    scaffold = MurckoScaffold.GetScaffoldForMol(mol)
    # Atom/bond-aware Murcko framework, not a generic carbon framework.
    # Stereochemistry is ignored for scaffold counting only, never molecular ID.
    scaffold_smiles = Chem.MolToSmiles(scaffold, canonical=True, isomericSmiles=False)
    return {
        "heavy_atoms_recomputed": mol.GetNumHeavyAtoms(),
        "bemis_murcko_scaffold": scaffold_smiles,
        "scaffold_key": scaffold_smiles or "<acyclic>",
        "is_acyclic": not bool(scaffold_smiles),
    }


def enrich(frame: pd.DataFrame, smiles_col: str) -> pd.DataFrame:
    out = frame.reset_index(drop=True).copy()
    props = pd.DataFrame([chem_properties(s) for s in out[smiles_col]])
    for col in props:
        out[col] = props[col]
    if "affinity" in out:
        out["ligand_efficiency_docking"] = -out["affinity"] / out["heavy_atoms_recomputed"]
    return out


def selected_poses(poses: pd.DataFrame, cutoff: float | None) -> pd.DataFrame:
    eligible = poses.copy()
    if cutoff is not None:
        eligible = eligible.loc[eligible.CNNscore >= cutoff].copy()
    # Tied affinities retain the earliest GNINA pose rank; no extra scoring term.
    eligible = eligible.sort_values(["generated_id", "affinity", "pose_rank"], kind="stable")
    selected = eligible.drop_duplicates("generated_id", keep="first").copy()
    selected["pose_selection"] = "CNNscore_ge_0p80_best_affinity" if cutoff is not None else "all_poses_best_affinity_sensitivity"
    return selected


def parent_labels(row: pd.Series, label_by_chembl: dict) -> list[str]:
    found = set()
    for col in ("parent_candidate_label", "parent_candidate_labels", "parent_label", "parent_labels", "seed_label", "seed_labels", "candidate_label", "source_candidate", "parent_chembl_id", "parent_chembl_ids", "seed_chembl_id"):
        if col not in row:
            continue
        value = row[col]
        if isinstance(value, np.ndarray):
            values = value.tolist()
        elif isinstance(value, (tuple, list)):
            values = list(value)
        elif value is None or (isinstance(value, float) and np.isnan(value)):
            continue
        else:
            raw = str(value)
            if raw.startswith("["):
                try:
                    values = json.loads(raw)
                except json.JSONDecodeError:
                    values = [raw]
            else:
                values = raw.replace(";", ",").replace("|", ",").split(",")
        for token in values:
            token = str(token).strip()
            if token in label_by_chembl.values():
                found.add(token)
            if token in label_by_chembl:
                found.add(label_by_chembl[token])
    return sorted(found)


def compare_pairs(generated: pd.DataFrame, reference: pd.DataFrame) -> pd.DataFrame:
    cols = ["generated_id", "reference_label", "reference_chembl_id", "reference_is_generation_parent", "affinity_difference", "CNNaffinity_difference", "LE_difference", "better_affinity", "better_CNNaffinity", "better_LE", "better_all_three"]
    records = []
    mapping = dict(zip(reference.chembl_id, reference.candidate_label))
    for _, generated_row in generated.iterrows():
        parents = parent_labels(generated_row, mapping)
        for _, ref in reference.iterrows():
            d_aff = float(generated_row.affinity - ref.affinity)
            d_cnn = float(generated_row.CNNaffinity - ref.CNNaffinity)
            d_le = float(generated_row.ligand_efficiency_docking - ref.ligand_efficiency_docking)
            records.append({
                "generated_id": generated_row.generated_id,
                "reference_label": ref.candidate_label,
                "reference_chembl_id": ref.chembl_id,
                "reference_is_generation_parent": ref.candidate_label in parents if parents else None,
                "affinity_difference": d_aff,
                "CNNaffinity_difference": d_cnn,
                "LE_difference": d_le,
                "better_affinity": d_aff < 0,
                "better_CNNaffinity": d_cnn > 0,
                "better_LE": d_le > 0,
                "better_all_three": d_aff < 0 and d_cnn > 0 and d_le > 0,
            })
    return pd.DataFrame(records, columns=cols)


def improvement_summary(generated: pd.DataFrame, reference: pd.DataFrame, pairs: pd.DataFrame) -> dict:
    thresholds = {
        "affinity_below": float(reference.affinity.min()),
        "CNNaffinity_above": float(reference.CNNaffinity.max()),
        "LE_above": float(reference.ligand_efficiency_docking.max()),
    }
    aff = generated.affinity < thresholds["affinity_below"]
    cnn = generated.CNNaffinity > thresholds["CNNaffinity_above"]
    le = generated.ligand_efficiency_docking > thresholds["LE_above"]
    parent_pairs = pairs.loc[pairs.reference_is_generation_parent.eq(True)]
    return {
        "generated_n": len(generated),
        "reference_n": len(reference),
        "best_reference_thresholds": thresholds,
        "beats_best_reference_affinity_n": int(aff.sum()),
        "beats_best_reference_CNNaffinity_n": int(cnn.sum()),
        "beats_best_reference_LE_n": int(le.sum()),
        "beats_all_three_best_reference_thresholds_n": int((aff & cnn & le).sum()),
        "beats_all_three_best_reference_thresholds_ids": generated.loc[aff & cnn & le, "generated_id"].tolist(),
        "beats_at_least_one_reference_on_all_three_n": pairs.loc[pairs.better_all_three, "generated_id"].nunique(),
        "parent_mapping_available_n": parent_pairs.generated_id.nunique(),
        "beats_at_least_one_own_parent_on_all_three_n": parent_pairs.loc[parent_pairs.better_all_three, "generated_id"].nunique(),
        "comparison": "strict numerical inequality; descriptive docking predictions, not demonstrated potency improvements",
    }


def distributions(generated: pd.DataFrame, reference: pd.DataFrame, mode: str) -> pd.DataFrame:
    rows = []
    for group, frame in (("generated", generated), ("frozen_final_5", reference)):
        for metric in METRICS:
            a = frame[metric].to_numpy(dtype=float)
            rows.append({"mode": mode, "group": group, "metric": metric, "n": len(a), "min": float(np.min(a)) if len(a) else None, "q25": float(np.quantile(a, .25)) if len(a) else None, "median": float(np.median(a)) if len(a) else None, "q75": float(np.quantile(a, .75)) if len(a) else None, "max": float(np.max(a)) if len(a) else None, "mean": float(np.mean(a)) if len(a) else None})
    return pd.DataFrame(rows)


def scaffold_analysis(populations: dict[str, pd.DataFrame], reference: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    reference_scaffolds = set(reference.scaffold_key)
    counts, summaries = [], []
    for name, frame in populations.items():
        count = frame.groupby("scaffold_key", dropna=False).size().sort_values(ascending=False)
        for key, n in count.items():
            counts.append({"population": name, "scaffold_key": key, "molecule_n": n, "is_acyclic_bucket": key == "<acyclic>", "present_in_final_5": key in reference_scaffolds})
        keys = set(frame.scaffold_key)
        summaries.append({"population": name, "molecule_n": len(frame), "distinct_scaffolds_including_acyclic_bucket": len(keys), "distinct_nonempty_ring_scaffolds": len(keys - {"<acyclic>"}), "acyclic_molecule_n": int(frame.is_acyclic.sum()), "scaffolds_not_in_final_5_including_acyclic_bucket": len(keys - reference_scaffolds), "scaffolds_shared_with_final_5": len(keys & reference_scaffolds), "union_with_final_5_scaffold_n": len(keys | reference_scaffolds)})
    return pd.DataFrame(summaries), pd.DataFrame(counts)


def save_figure(fig, stem: Path, manifest: list, description: str) -> None:
    for extension in ("png", "pdf"):
        path = stem.with_suffix("." + extension)
        fig.savefig(path, dpi=600, facecolor="white", transparent=False, metadata={"Creator": "REINVENT expansion comparison; Matplotlib"} if extension == "pdf" else None)
        manifest.append({"file": str(path.name), "sha256": digest(path), "width_mm": float(fig.get_figwidth() * 25.4), "height_mm": float(fig.get_figheight() * 25.4), "dpi": 600 if extension == "png" else None, "description": description})
    plt.close(fig)


def plot_ecdfs(generated: pd.DataFrame, reference: pd.DataFrame, output: Path, manifest: list, mode: str) -> None:
    fig, axes = plt.subplots(3, 1, figsize=(160 / 25.4, 190 / 25.4), layout="constrained")
    for ax, metric in zip(axes, METRICS):
        for frame, label, color, linestyle, marker in ((generated, f"Generated (n={len(generated):,})", "#0072B2", "-", None), (reference, f"Original final 5 (n={len(reference)})", "#B35C00", "--", "o")):
            values = np.sort(frame[metric].to_numpy(dtype=float))
            if len(values):
                ys = np.arange(1, len(values) + 1) / len(values)
                ax.step(values, ys, where="post", label=label, color=color, linestyle=linestyle, marker=marker, markersize=3, linewidth=1.3)
        ax.set(xlabel=METRIC_LABELS[metric], ylabel="Cumulative fraction", ylim=(0, 1.03))
        ax.grid(alpha=.18)
    axes[0].legend(loc="best", fontsize=8, frameon=False)
    fig.suptitle("CNNscore >= 0.80: best eligible affinity pose" if mode == "main" else "Sensitivity: best affinity across all poses", fontsize=11)
    save_figure(fig, output / f"docking_distributions_{mode}_160mm", manifest, "Three ECDF panels; all selected molecule values retained; no smoothing, bins, or statistical significance claim. Original five shown with dashed lines and circular markers.")


def plot_size_context(generated: pd.DataFrame, reference: pd.DataFrame, output: Path, manifest: list) -> None:
    fig, axes = plt.subplots(2, 1, figsize=(160 / 25.4, 150 / 25.4), layout="constrained")
    for ax, metric in zip(axes, ("affinity", "ligand_efficiency_docking")):
        ax.scatter(generated.heavy_atoms_recomputed, generated[metric], s=8, color="#0072B2", alpha=.45, label=f"Generated (n={len(generated)})")
        ax.scatter(reference.heavy_atoms_recomputed, reference[metric], s=45, marker="*", color="#111111", label="Original final 5", zorder=3)
        for index, (_, row) in enumerate(reference.iterrows()):
            ax.annotate(row.candidate_label, (row.heavy_atoms_recomputed, row[metric]), xytext=(5, 6 if index % 2 == 0 else -12), textcoords="offset points", fontsize=8)
        ax.set(xlabel="Heavy-atom count", ylabel="Affinity (kcal/mol)" if metric == "affinity" else "Docking LE")
        ax.grid(alpha=.18)
    axes[0].legend(loc="best", fontsize=8, frameon=False)
    fig.suptitle("Molecular-size context for docking comparisons", fontsize=11)
    save_figure(fig, output / "docking_size_context_160mm", manifest, "All qualifying generated molecules and five original references; LE is minus docking affinity divided by heavy-atom count. No fitted potency relationship.")


def run(args) -> dict:
    project = Path(args.project_root).resolve()
    work = Path(args.work_dir).resolve() if args.work_dir else project / "experiment/reinvent4_expansion"
    output = work / "analysis"
    output.mkdir(parents=True, exist_ok=True)
    paths = {
        "scored": work / "generated_scored.parquet",
        "filtered": work / "generated_filtered.parquet",
        "input": work / "docking_input.parquet",
        "poses": work / "docking/all_pose_metrics.parquet",
        "units": work / "docking/unit_results.parquet",
        "dock_audit": work / "docking/completion_audit.json",
        "reference": project / "experiment/final_selection/final_candidates_5.parquet",
        "reference_poses": project / "experiment/final_selection/pose_manifest.parquet",
    }
    missing = [str(p) for p in paths.values() if not p.exists()]
    if missing:
        raise FileNotFoundError("Analysis requires real completed inputs; missing: " + ", ".join(missing))
    audit = json.loads(paths["dock_audit"].read_text(encoding="utf-8-sig"))
    completed = audit.get("complete") is True
    if not completed and not args.allow_partial:
        raise RuntimeError("Docking completion audit is not complete. Use --allow-partial only for a labelled interim report.")
    for name, expected_sha in audit.get("outputs_sha256", {}).items():
        source = (work / "docking" / name).resolve()
        if not source.is_relative_to((work / "docking").resolve()):
            raise ValueError("Docking audit output path escapes the docking directory")
        if not source.is_file() or digest(source) != expected_sha:
            raise ValueError(f"Completed docking output hash changed: {name}")
    scored, filtered, inputs, poses, units, reference, ref_poses = (pd.read_parquet(paths[key]) for key in ("scored", "filtered", "input", "poses", "units", "reference", "reference_poses"))
    for name, frame in (("scored", scored), ("filtered", filtered), ("input", inputs), ("units", units)):
        if frame.generated_id.duplicated().any():
            raise ValueError(f"Duplicate generated_id in {name}")
    input_ids = set(inputs.generated_id)
    if len(reference) != 5 or reference.candidate_label.nunique() != 5:
        raise ValueError("Frozen reference must contain exactly the final five")
    if not input_ids.issubset(set(filtered.generated_id)):
        raise ValueError("Docking input is not a subset of filtered generated structures")
    if not set(filtered.generated_id).issubset(set(scored.generated_id)):
        raise ValueError("Filtered structures are not a subset of all valid generated structures")
    if completed and set(units.generated_id) != input_ids:
        raise ValueError("Completed docking does not conserve the input ID set")
    if not set(poses.generated_id).issubset(input_ids):
        raise ValueError("Pose table contains unknown generated IDs")
    for col in ("affinity", "CNNscore", "CNNaffinity"):
        if not np.isfinite(poses[col].astype(float)).all():
            raise ValueError(f"Non-finite pose value: {col}")
    if poses.duplicated(["generated_id", "pose_rank"]).any():
        raise ValueError("Duplicate molecule/pose rank")
    success_ids = set(units.loc[units.status.eq("success"), "generated_id"])
    failed_ids = set(units.loc[units.status.eq("failed"), "generated_id"])
    if set(poses.generated_id) != success_ids:
        raise ValueError("Successful IDs and pose IDs differ")
    if success_ids & failed_ids:
        raise ValueError("An input ID appears in both success and failure sets")
    if completed and input_ids != success_ids | failed_ids:
        raise ValueError("Not all completed input IDs are classified as success/failed")

    reference = enrich(reference, "model_smiles")
    scored = enrich(scored, "smiles")
    filtered = enrich(filtered, "smiles")
    inputs = enrich(inputs, "smiles")
    metadata_cols = [c for c in inputs if c not in poses.columns or c == "generated_id"]
    main = selected_poses(poses, CUTOFF).merge(inputs[metadata_cols], on="generated_id", validate="one_to_one")
    sensitivity = selected_poses(poses, None).merge(inputs[metadata_cols], on="generated_id", validate="one_to_one")
    for frame in (main, sensitivity):
        frame["ligand_efficiency_docking"] = -frame.affinity / frame.heavy_atoms_recomputed
        frame["final_selection_confirmed"] = False
    base_meta = reference[["candidate_label", "chembl_id", "model_smiles", "heavy_atoms_recomputed", "bemis_murcko_scaffold", "scaffold_key", "is_acyclic"]]
    # The sensitivity reference must also use its best pose across all nine.
    ref_all = ref_poses.sort_values(["candidate_label", "affinity", "pose_rank"], kind="stable").drop_duplicates("candidate_label").merge(base_meta, on=["candidate_label", "chembl_id"], validate="one_to_one")
    ref_all["ligand_efficiency_docking"] = -ref_all.affinity / ref_all.heavy_atoms_recomputed
    ref_main_recomputed = ref_poses.loc[ref_poses.CNNscore >= CUTOFF].sort_values(["candidate_label", "affinity", "pose_rank"], kind="stable").drop_duplicates("candidate_label")
    check = ref_main_recomputed.merge(reference[["candidate_label", "affinity", "CNNscore", "CNNaffinity"]], on="candidate_label", suffixes=("_recomputed", "_stored"))
    if len(check) != 5 or any(not np.allclose(check[c + "_recomputed"], check[c + "_stored"], atol=1e-8, rtol=0) for c in ("affinity", "CNNscore", "CNNaffinity")):
        raise ValueError("Frozen five scores do not reproduce the .80/best-affinity rule")
    table(output / "generated_selected_poses_CNNscore_ge_0p80", main)
    table(output / "generated_best_affinity_all_poses_sensitivity", sensitivity)
    table(output / "reference_final_5_main", reference)
    table(output / "reference_final_5_all_poses_sensitivity", ref_all)
    pairs = compare_pairs(main, reference)
    pairs_all = compare_pairs(sensitivity, ref_all)
    table(output / "generated_vs_each_reference", pairs)
    table(output / "generated_vs_each_reference_all_poses_sensitivity", pairs_all)
    table(output / "generated_vs_own_parent", pairs.loc[pairs.reference_is_generation_parent.eq(True)])
    main_summary = improvement_summary(main, reference, pairs)
    all_summary = improvement_summary(sensitivity, ref_all, pairs_all)
    table(output / "distribution_summary", pd.concat([distributions(main, reference, "CNNscore_ge_0p80"), distributions(sensitivity, ref_all, "all_poses_sensitivity")], ignore_index=True))
    scaffold_summary, scaffold_counts = scaffold_analysis({"original_final_5": reference, "all_valid_unique_generated": scored, "all_filtered_novel_generated": filtered, "docking_input": inputs, "successful_docking": sensitivity, "CNNscore_ge_0p80": main}, reference)
    table(output / "scaffold_summary", scaffold_summary)
    table(output / "scaffold_counts", scaffold_counts)
    assignments = scored[["generated_id", "smiles", "bemis_murcko_scaffold", "scaffold_key", "is_acyclic", "heavy_atoms_recomputed"]].copy()
    assignments["passed_generation_filters"] = assignments.generated_id.isin(filtered.generated_id)
    assignments["selected_for_docking"] = assignments.generated_id.isin(inputs.generated_id)
    table(output / "generated_scaffold_assignments", assignments)
    manifest = []
    figures = output / "figures"
    figures.mkdir(exist_ok=True)
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 10, "pdf.fonttype": 42, "svg.fonttype": "none"}):
        plot_ecdfs(main, reference, figures, manifest, "main")
        plot_ecdfs(sensitivity, ref_all, figures, manifest, "all_poses_sensitivity")
        plot_size_context(main, reference, figures, manifest)
    status = {
        "analyzed_at_utc": datetime.now(timezone.utc).isoformat(),
        "status": "completed_comparison" if completed else "partial_comparison",
        "final_selection_confirmed": False,
        "original_final_five_unchanged": True,
        "all_valid_unique_generated_n": len(scored),
        "filtered_novel_generated_n": len(filtered),
        "docking_input_n": len(inputs),
        "docking_success_n": len(success_ids),
        "docking_failed_n": len(failed_ids),
        "docking_pending_n": len(input_ids - success_ids - failed_ids),
        "all_pose_n": len(poses),
        "pose_count_distribution": poses.groupby("generated_id").size().value_counts().to_dict(),
        "CNNscore_cutoff": CUTOFF,
        "CNNscore_pass_molecule_n": len(main),
        "CNNscore_fail_molecule_n": len(success_ids) - len(main),
        "main": main_summary,
        "all_poses_sensitivity": all_summary,
        "scaffolds": scaffold_summary.to_dict(orient="records"),
        "scaffold_policy": "RDKit atom/bond-aware Bemis-Murcko, canonical SMILES, isomericSmiles=False for scaffold counting only; empty frameworks separately counted as <acyclic>. Novel-scaffold comparison is versus the final five, not all ChEMBL.",
        "plot_policy": "Empirical CDFs: all molecule values, no bins/smoothing, no significance claims. Common axis for each metric and both cohorts. 160 mm width, 600 dpi PNG, vector PDF.",
        "sampling": "No resampling, bootstrap, jitter, or RNG in analysis; generation and docking seeds are recorded in pipeline configuration.",
        "limitations": ["Original five were selected using solubility and ADMET; generated set has not been matched on those criteria.", "Scoring-model optimization can exploit predictive-model errors; higher predicted activity or docking score does not establish experimental potency.", "LE is a docking-score size correction, not experimental thermodynamic ligand efficiency.", "Numerical improvements are descriptive; analogues and multiple poses are not independent biological replicates.", "No final generated candidate has been confirmed."],
        "versions": {"python": platform.python_version(), "pandas": pd.__version__, "numpy": np.__version__, "matplotlib": matplotlib.__version__, "rdkit": rdBase.rdkitVersion},
        "sources": {key: {"path": str(path.relative_to(project)) if path.is_relative_to(project) else str(path), "sha256": digest(path)} for key, path in paths.items()},
    }
    write_json(output / "summary.json", status)
    write_json(output / "figure_manifest.json", {"files": manifest, "scope": "Course report, 11 pt body assumed; not a journal compliance claim", "publication_status": "Provisional comparison, not candidate confirmation", "visual_inspection": "Generated automatically; inspect exported figures before inserting into final report."})
    sc = scaffold_summary.set_index("population")
    report = f"""# REINVENT 생성 구조와 기존 최종 5개 비교

상태: **{'완료' if completed else '중간 결과 — 미완료'}**. 생성 후보는 확정하지 않았다. 기존 최종5개 목록과 모델 파일은 변경하지 않았다.

- 도킹 입력 {len(inputs):,}개, 성공 {len(success_ids):,}개, 실패 {len(failed_ids):,}개, 미처리 {status['docking_pending_n']:,}개.
- 주 비교: CNNscore ≥0.80인 포즈가 있는 생성 분자 {len(main):,}개. 각 분자의 해당 포즈 중 affinity 최저 포즈를 사용했다. 기존5개도 같은 규칙으로 재검증했다.
- 보조 비교: CNNscore 제한 없이 9개 중 최저 affinity 포즈. 기존5개 역시 각자의 9개에서 다시 골랐으며 주 비교와 섞지 않았다.

| 주 비교 지표 | 기존5개 중 최선값 | 이를 엄격히 넘은 생성 분자 수 |
| --- | ---: | ---: |
| affinity (낮음 선호) | {main_summary['best_reference_thresholds']['affinity_below']:.5f} | {main_summary['beats_best_reference_affinity_n']:,} |
| CNNaffinity (높음 선호) | {main_summary['best_reference_thresholds']['CNNaffinity_above']:.5f} | {main_summary['beats_best_reference_CNNaffinity_n']:,} |
| LE (높음 선호) | {main_summary['best_reference_thresholds']['LE_above']:.5f} | {main_summary['beats_best_reference_LE_n']:,} |
| 위 세 최선값을 모두 넘음 | 각 지표의 최선 기준은 서로 다른 기존 분자일 수 있음 | {main_summary['beats_all_three_best_reference_thresholds_n']:,} |

기존 분자 중 적어도 하나보다 세 지표가 모두 좋은 생성 분자는 {main_summary['beats_at_least_one_reference_on_all_three_n']:,}개다. 출발 구조 연결 정보가 확인되는 생성 분자는 {main_summary['parent_mapping_available_n']:,}개이고, 자신의 출발 구조 중 하나보다 세 지표 모두 좋은 분자는 {main_summary['beats_at_least_one_own_parent_on_all_three_n']:,}개다. 다중 출발 구조는 각각의 연결을 보존했다. 개선 판정에는 새 합산 점수나 새 생물학적 임계값을 만들지 않았다.

## 골격 탐색 범위

기존5개는 골격 {int(sc.loc['original_final_5','distinct_scaffolds_including_acyclic_bucket']):,}종이다. 필터 전 유효·중복 제거 생성 구조 {len(scored):,}개는 {int(sc.loc['all_valid_unique_generated','distinct_scaffolds_including_acyclic_bucket']):,}종이다. 필터를 통과한 신규 생성 구조 {len(filtered):,}개는 {int(sc.loc['all_filtered_novel_generated','distinct_scaffolds_including_acyclic_bucket']):,}종, 도킹 입력은 {int(sc.loc['docking_input','distinct_scaffolds_including_acyclic_bucket']):,}종, CNNscore 통과 구조는 {int(sc.loc['CNNscore_ge_0p80','distinct_scaffolds_including_acyclic_bucket']):,}종이다. 필터 전 유효 생성 구조에서 기존5개에 없는 골격은 {int(sc.loc['all_valid_unique_generated','scaffolds_not_in_final_5_including_acyclic_bucket']):,}종, 필터 통과 생성 구조에서는 {int(sc.loc['all_filtered_novel_generated','scaffolds_not_in_final_5_including_acyclic_bucket']):,}종이다.

RDKit Bemis–Murcko의 원자·결합 유형을 유지하며 골격 종류 계산에서만 입체정보를 무시했다. 고리가 없는 구조는 `<acyclic>` 한 범주로 따로 표시하며 빈 골격을 유효한 고리 골격이라고 세지 않는다. 전체·비어 있지 않은 고리 골격 수를 모두 `scaffold_summary.csv`에 기록했다. 기존5개에 없는 골격이라는 뜻이며 ChEMBL 전체에 없는 골격이라는 뜻은 아니다. 생성 구조의 ChEMBL 구조 중복 여부는 앞 단계의 신규성 감사 결과를 따른다.

## 그림과 원자료

- [주 비교 ECDF PDF](figures/docking_distributions_main_160mm.pdf) · [PNG](figures/docking_distributions_main_160mm.png)
- [전체 포즈 민감도 PDF](figures/docking_distributions_all_poses_sensitivity_160mm.pdf)
- [중원자 수·크기 편향 문맥 PDF](figures/docking_size_context_160mm.pdf)
- `generated_selected_poses_CNNscore_ge_0p80.csv/parquet`: 주 비교 전체 값.
- `generated_vs_each_reference.csv/parquet`: 기존5개와의 모든 쌍 비교; `generated_vs_own_parent.csv/parquet`: 출발 구조와의 비교.
- `distribution_summary.csv/parquet`, `scaffold_summary.csv/parquet`, `scaffold_counts.csv/parquet`, `summary.json`.

ECDF는 모든 분자 관측값을 쓰며 bin·평활화·통계적 유의성 표시는 없다. 두 집단을 같은 축에 표시하고 표본 수를 적었다. 그림 폭160 mm, PNG600 dpi, PDF벡터이며 최종 보고서에 넣기 전에 시각적으로 확인한다. 수치·소스 해시·버전은 summary.json에 저장했다.

## 해석의 범위

생성 구조는 아직 기존5개와 같은 용해도·ADMET 최종 기준을 적용하지 않았으므로 완전히 같은 선별 집단은 아니다. 활성 모델을 최적화한 생성 구조는 모델 오차를 이용할 수 있다. 도킹 예측이 좋아진 것을 실제 결합력·선택성·약효의 개선으로 부르지 않는다. LE는 −도킹 affinity/중원자 수이며 실측 열역학 지표가 아니다. 어떤 생성 후보도 여기서 최종 확정하지 않는다.

그림 설계에 Scientific Agent Skills의 scientific-visualization 절차를 사용했다. Kassis et al. (2026), https://doi.org/10.48550/arXiv.2609.00065.
"""
    (output / "README.md").write_text(report, encoding="utf-8")
    return status


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", default=str(Path(__file__).resolve().parents[2]))
    parser.add_argument("--work-dir", help="Optional expansion directory; default is experiment/reinvent4_expansion")
    parser.add_argument("--allow-partial", action="store_true", help="Allow explicit interim reports from non-complete docking audits")
    args = parser.parse_args()
    result = run(args)
    print(json.dumps({k: result[k] for k in ("status", "docking_input_n", "docking_success_n", "CNNscore_pass_molecule_n", "final_selection_confirmed")}, ensure_ascii=False))


if __name__ == "__main__":
    main()
