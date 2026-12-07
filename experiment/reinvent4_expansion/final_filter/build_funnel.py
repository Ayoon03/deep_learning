"""Audit molecule and Bemis-Murcko counts without generating or scoring molecules.

The default CLI writes the existing-generation funnel through CNNscore >= 0.80.
append_final_filters() appends caller-supplied, documented final filter masks;
this helper does not choose thresholds or confirm any candidate.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase

PROJECT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(PROJECT / "experiment/activity_model"))
from model_features import scaffold as original_scaffold


ORIGINAL_COLUMNS = ["stage_id", "parent_stage", "stage", "n", "count_unit", "threshold", "basis_and_limit", "evidence_type", "source", "excluded_since_parent"]
SCAFFOLD_COLUMNS = ["scaffold_n", "nonempty_ring_scaffold_n", "acyclic_molecule_n", "scaffolds_lost_since_parent", "scaffolds_not_in_original_final_5", "scaffolds_shared_with_original_final_5"]
SCAFFOLD_POLICY = "Existing model_features.scaffold: remove all isotope labels and stereochemistry, remove H, then RDKit atom/bond-aware Bemis-Murcko; count canonical scaffold SMILES. Empty scaffold is one separately reported acyclic bucket, not a nonempty ring scaffold. This is not a generic-carbon framework."


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def json_safe(value):
    if isinstance(value, dict):
        return {str(k): json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [json_safe(v) for v in value]
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, (np.floating, float)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def write_json(path: Path, data) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(json_safe(data), ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def write_table(path: Path, frame: pd.DataFrame) -> None:
    for extension in (".csv", ".parquet"):
        dest = path.with_suffix(extension)
        tmp = dest.with_suffix(dest.suffix + ".tmp")
        if extension == ".csv":
            frame.to_csv(tmp, index=False, encoding="utf-8-sig")
        else:
            frame.to_parquet(tmp, index=False)
        os.replace(tmp, dest)


@lru_cache(maxsize=100000)
def scaffold_key(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumHeavyAtoms() == 0:
        raise ValueError("Cannot count a scaffold for invalid/empty SMILES")
    return original_scaffold(smiles)


def scaffold_values(frame: pd.DataFrame, smiles_col: str = "smiles") -> pd.Series:
    if smiles_col not in frame:
        raise KeyError(f"Missing {smiles_col!r} for scaffold calculation")
    return frame[smiles_col].map(scaffold_key)


def scaffold_counts(frame: pd.DataFrame, baseline_scaffolds: set[str], previous_scaffolds: set[str] | None = None, smiles_col: str = "smiles") -> tuple[dict, set[str]]:
    keys = scaffold_values(frame, smiles_col)
    unique = set(keys)
    return {
        "scaffold_n": len(unique),
        "nonempty_ring_scaffold_n": len(unique - {""}),
        "acyclic_molecule_n": int(keys.eq("").sum()),
        "scaffolds_lost_since_parent": len(previous_scaffolds - unique) if previous_scaffolds is not None else None,
        "scaffolds_not_in_original_final_5": len(unique - baseline_scaffolds),
        "scaffolds_shared_with_original_final_5": len(unique & baseline_scaffolds),
    }, unique


def add_stage(rows: list[dict], frame: pd.DataFrame, *, stage_id: str, stage: str, threshold: str, basis_and_limit: str, evidence_type: str, source: str, baseline_scaffolds: set[str], previous_scaffolds: set[str] | None = None, parent_stage: str | None = None, previous_n: int | None = None) -> set[str]:
    counts, keys = scaffold_counts(frame, baseline_scaffolds, previous_scaffolds)
    if previous_scaffolds is not None and not keys.issubset(previous_scaffolds):
        raise ValueError(f"Filtering unexpectedly introduced a scaffold at {stage_id}")
    rows.append(dict(stage_id=stage_id, parent_stage=parent_stage, stage=stage, n=len(frame), count_unit="고유 생성 부모 구조 / generated_id", threshold=threshold, basis_and_limit=basis_and_limit, evidence_type=evidence_type, source=source, excluded_since_parent=previous_n - len(frame) if previous_n is not None else None, **counts))
    return keys


def baseline_keys(project: Path) -> tuple[pd.DataFrame, set[str]]:
    frame = pd.read_parquet(project / "experiment/final_selection/final_candidates_5.parquet")
    if len(frame) != 5 or frame.candidate_label.nunique() != 5:
        raise ValueError("Expected unchanged five original final candidates")
    keys = scaffold_values(frame, "model_smiles")
    out = frame[["candidate_label", "chembl_id", "model_smiles"]].copy()
    out["bemis_murcko_scaffold"] = keys
    return out, set(keys)


def build_pre_final_funnel(project: Path = PROJECT) -> tuple[pd.DataFrame, dict, pd.DataFrame]:
    project = Path(project).resolve()
    base = project / "experiment/reinvent4_expansion"
    files = {
        "novelty": base / "generated_novelty.parquet",
        "scored": base / "generated_scored.parquet",
        "filtered": base / "generated_filtered.parquet",
        "docking_input": base / "docking_input.parquet",
        "docking_units": base / "docking/unit_results.parquet",
        "pose_metrics": base / "docking/all_pose_metrics.parquet",
        "selected_946": base / "analysis/generated_selected_poses_CNNscore_ge_0p80.parquet",
        "generation_audit": base / "generation_audit.json",
        "analysis_summary": base / "analysis/summary.json",
        "baseline_5": project / "experiment/final_selection/final_candidates_5.parquet",
        "original_funnel_format": project / "experiment/final_selection/final_funnel.csv",
    }
    data, scored, filtered, docking, units, poses, selected = (pd.read_parquet(files[k]) for k in ("novelty", "scored", "filtered", "docking_input", "docking_units", "pose_metrics", "selected_946"))
    generation_audit = json.loads(files["generation_audit"].read_text(encoding="utf-8"))
    analysis = json.loads(files["analysis_summary"].read_text(encoding="utf-8"))
    baseline, reference_keys = baseline_keys(project)
    for name, frame in (("novelty", data), ("scored", scored), ("filtered", filtered), ("input", docking), ("units", units), ("selected", selected)):
        if not frame.generated_id.is_unique:
            raise ValueError(f"Duplicate generated IDs: {name}")
    if set(data.generated_id) != set(scored.generated_id):
        raise ValueError("Novelty and scored pools differ")
    if len(data) != generation_audit["unique_valid_target_pool"]:
        raise ValueError("Generation audit target-pool count mismatch")
    # Recompute both the original split-definition scaffold and the stored analysis key.
    recomputed = scaffold_values(data)
    stored_scaffold_matches = recomputed.eq(data.scaffold).all()
    if not stored_scaffold_matches:
        raise ValueError("Stored generation scaffold differs from original model_features.scaffold")
    source = "experiment/reinvent4_expansion/generated_novelty.parquet"
    specs = [
        ("valid_score", "활성·물성 계산 성공", data.status.eq("ok"), "기존 동결 모델·RDKit 물성 계산 성공", "모델 재학습 없음; 계산 실패는 보존하고 점수 합격으로 취급하지 않음", "계산 가능성"),
        ("activity", "혼합 활성 MLP 통과", data.jh2_mixed_classifier_score.ge(.1), "jh2_mixed_classifier_score ≥0.10", "원래 주 후보에 사용한 사용자 지정 탐색 경계 유지; 보정된 활성 확률 경계가 아님", "기존 정책 유지"),
        ("Ro5", "Ro5 통과", data.ro5_violations.le(1), "MW>500, cLogP>5, HBD>5, HBA>10 중 위반 ≤1", "원래 프로젝트의 Ro5 경계·위반 1개 허용 정책 유지", "문헌 경험칙 + 기존 정책"),
        ("organic", "유기 구조 통과", data.keep_organic.astype(bool), "원본 생성 구조 금속·dummy atom 없음; 부모 구조 탄소 있음; 단순 무기 탄소 제외", "원본 생성 occurrence의 유기 여부를 보존. 같은 부모가 여러 방식으로 생성됐으면 유기 원본 occurrence가 하나 이상 있어야 통과", "기존 유기 구조 정의"),
        ("PAINS", "생성 단계 PAINS 제외", data.pains_free.eq(1), "RDKit PAINS A+B+C 480개 패턴 일치 0", "기존 PAINS 제외 기준; assay 간섭이 없다는 실험적 인증은 아님", "패턴 기반 기존 기준"),
        ("ChEMBL37_novel", "ChEMBL 37 부재 구조", data.chembl37_novel_structure.astype(bool), "ChEMBL 37 전체 원본 행에서 부모 구조 및 isotope/stereo-free connectivity 일치 없음", "2,897,819행에 대한 구조 부재 확인; 특허·문헌·전 세계 화합물 신규성 보장은 아님", "전수 참조 대조"),
    ]
    rows = []
    last_keys = add_stage(rows, data, stage_id="generated_unique", stage="유효·중복 제거 생성 구조", threshold="유효 canonical parent SMILES 중복 제거; 최대20,000개", basis_and_limit="사용자 목표 1–2만 개. 부모별 기회를 보존하는 round-robin으로 실제 생성된20,534종 중20,000개를 분석 풀에 포함; 제외534종은 raw occurrence에 보존", evidence_type="사용자 지정 생성 규모", source="experiment/reinvent4_expansion/generation_audit.json", baseline_scaffolds=reference_keys)
    mask = pd.Series(True, index=data.index)
    for stage_id, title, criterion, threshold, basis, evidence in specs:
        mask &= criterion
        current = data.loc[mask]
        last_keys = add_stage(rows, current, stage_id=stage_id, stage=title, threshold=threshold, basis_and_limit=basis, evidence_type=evidence, source=source, baseline_scaffolds=reference_keys, previous_scaffolds=last_keys, parent_stage=rows[-1]["stage_id"], previous_n=rows[-1]["n"])
    current = data.loc[mask]
    if set(current.generated_id) != set(filtered.generated_id):
        raise ValueError("Recomputed generated filters differ from saved eligible IDs")
    expected_top = filtered.sort_values(["reward", "jh2_mixed_classifier_score", "sa_score", "smiles"], ascending=[False, False, True, True], kind="stable").head(1000)
    if expected_top.generated_id.tolist() != docking.generated_id.tolist():
        raise ValueError("Docking input does not match documented reward ranking")
    last_keys = add_stage(rows, docking, stage_id="docking_top1000", stage="생성 점수 상위 도킹 대상", threshold="reward↓, 혼합 MLP↓, SA↑, SMILES↑ 순서 상위1,000", basis_and_limit="사용자 지정 도킹 규모1,000. reward는 기존 혼합 MLP·Ro5 desirability·PAINS 없음·SA desirability의 같은 가중 기하평균; 새 SA 임계값 없음", evidence_type="사용자 지정 규모 + 기록된 점수식", source="experiment/reinvent4_expansion/docking_input.parquet", baseline_scaffolds=reference_keys, previous_scaffolds=last_keys, parent_stage=rows[-1]["stage_id"], previous_n=rows[-1]["n"])
    if set(units.generated_id) != set(docking.generated_id):
        raise ValueError("Docking units do not conserve input IDs")
    success_ids = set(units.loc[units.status.eq("success"), "generated_id"])
    successful = docking.loc[docking.generated_id.isin(success_ids)]
    last_keys = add_stage(rows, successful, stage_id="docking_success", stage="준비·도킹 성공", threshold="새3D 준비 및 GNINA 결과 존재; 모든 반환 포즈 보존", basis_and_limit="검증된8S9A 수용체·22Å상자·CNN rescore·exhaustiveness16·seed20261130·num_modes9 그대로 사용; 실패는 별도 기록", evidence_type="기존 도킹 조건 + 계산 성공", source="experiment/reinvent4_expansion/docking/completion_audit.json", baseline_scaffolds=reference_keys, previous_scaffolds=last_keys, parent_stage=rows[-1]["stage_id"], previous_n=rows[-1]["n"])
    recomputed_selected = poses.loc[poses.CNNscore.ge(.8)].sort_values(["generated_id", "affinity", "pose_rank"], kind="stable").drop_duplicates("generated_id")
    if set(recomputed_selected.generated_id) != set(selected.generated_id):
        raise ValueError("CNNscore eligible IDs disagree with saved selected poses")
    scores_check = selected[["generated_id", "affinity", "CNNscore", "CNNaffinity"]].merge(recomputed_selected[["generated_id", "affinity", "CNNscore", "CNNaffinity"]], on="generated_id", suffixes=("_stored", "_recomputed"), validate="one_to_one")
    if any(not np.allclose(scores_check[c + "_stored"], scores_check[c + "_recomputed"], atol=0, rtol=0) for c in ("affinity", "CNNscore", "CNNaffinity")):
        raise ValueError("Selected pose scores differ from original pose table")
    last_keys = add_stage(rows, selected, stage_id="CNNscore_0p80", stage="포즈 신뢰도 통과", threshold="9포즈 중 CNNscore ≥0.80인 포즈 존재; 그 안에서 affinity 최저 포즈", basis_and_limit="원래 후보의0.80 기준 그대로. 재도킹 정답 포즈0.8034를 참조한 사용자 결정; 단일 사례가 전체 포즈 정확도를 보장하지는 않음", evidence_type="재도킹 참조 + 기존 사용자 결정", source="experiment/reinvent4_expansion/analysis/generated_selected_poses_CNNscore_ge_0p80.parquet", baseline_scaffolds=reference_keys, previous_scaffolds=last_keys, parent_stage=rows[-1]["stage_id"], previous_n=rows[-1]["n"])
    result = pd.DataFrame(rows, columns=ORIGINAL_COLUMNS + SCAFFOLD_COLUMNS)
    expected_counts = {v["stage"]: v["remaining"] for v in generation_audit["filters"]}
    for key, n in expected_counts.items():
        if int(result.loc[result.stage_id.eq(key), "n"].iloc[0]) != n:
            raise ValueError(f"Generation stage count differs: {key}")
    compare_stages = {"generated_unique": "all_valid_unique_generated", "ChEMBL37_novel": "all_filtered_novel_generated", "docking_top1000": "docking_input", "docking_success": "successful_docking", "CNNscore_0p80": "CNNscore_ge_0p80"}
    old_scaffolds = {r["population"]: r["distinct_scaffolds_including_acyclic_bucket"] for r in analysis["scaffolds"]}
    for stage_id, population in compare_stages.items():
        if int(result.loc[result.stage_id.eq(stage_id), "scaffold_n"].iloc[0]) != old_scaffolds[population]:
            raise ValueError(f"Original scaffold method disagrees with earlier analysis: {stage_id}")
    audit = dict(created_utc=datetime.now(timezone.utc).isoformat(), status="pre_final_funnel_audited", final_selection_confirmed=False, RDKit=rdBase.rdkitVersion, original_columns_preserved=ORIGINAL_COLUMNS, scaffold_columns_added=SCAFFOLD_COLUMNS, scaffold_policy=SCAFFOLD_POLICY, original_final_5_n=len(baseline), original_final_5_scaffold_n=len(reference_keys), original_generation_scaffold_column_matches_recomputed=bool(stored_scaffold_matches), all_previous_analysis_scaffold_counts_match=True, prior_stage_ID_sets_and_selected_pose_scores_verified=True, sources={k: {"path": str(p.relative_to(project)), "sha256": sha(p)} for k, p in files.items()}, original_million_molecule_scaffold_counts="not recomputed or invented; original reference funnel retained separately")
    # attrs are useful in-memory; portable audit accompanies serialized table.
    result.attrs["baseline_scaffolds"] = sorted(reference_keys)
    result.attrs["last_stage_generated_ids"] = selected.generated_id.tolist()
    return result, audit, baseline


def append_final_filters(pre_funnel: pd.DataFrame, decisions: pd.DataFrame, filter_specs: list[dict], *, project: Path = PROJECT, source: str = "experiment/reinvent4_expansion/final_filter/decisions_946.parquet") -> pd.DataFrame:
    """Append sequential final gates supplied by the caller; never invent cutoffs.

    decisions must be exactly the frozen 946 CNN-qualified IDs with `smiles`.
    Each spec requires stage_id, stage, mask, threshold, basis_and_limit,
    evidence_type. `mask` can name a boolean decision column or be a pandas
    Series indexed exactly like decisions (or a boolean list of equal length).
    Masks are standalone gates: the helper intersects them cumulatively.
    Optional source overrides the decision-file path for a particular gate.
    """
    if pre_funnel.empty or pre_funnel.iloc[-1].stage_id != "CNNscore_0p80":
        raise ValueError("Final filters must start immediately after CNNscore >=0.80")
    project = Path(project).resolve()
    selected = pd.read_parquet(project / "experiment/reinvent4_expansion/analysis/generated_selected_poses_CNNscore_ge_0p80.parquet")
    if not decisions.generated_id.is_unique or set(decisions.generated_id) != set(selected.generated_id):
        raise ValueError("Final decision frame must contain exactly all original CNN-qualified IDs")
    identity = decisions[["generated_id", "smiles"]].merge(selected[["generated_id", "smiles"]], on="generated_id", suffixes=("_decision", "_source"), validate="one_to_one")
    if not identity.smiles_decision.eq(identity.smiles_source).all():
        raise ValueError("Decision-frame molecular identity changed")
    _, reference_keys = baseline_keys(project)
    rows = pre_funnel.to_dict(orient="records")
    mask = pd.Series(True, index=decisions.index)
    last_keys = set(scaffold_values(decisions))
    if rows[-1]["n"] != len(decisions) or rows[-1]["scaffold_n"] != len(last_keys):
        raise ValueError("Final decision count/scaffolds differ from pre-final last stage")
    for spec in filter_specs:
        for required in ("stage_id", "stage", "mask", "threshold", "basis_and_limit", "evidence_type"):
            if required not in spec:
                raise KeyError(f"Final filter spec needs {required}")
        if spec["stage_id"] in {r["stage_id"] for r in rows}:
            raise ValueError(f"Duplicate stage_id: {spec['stage_id']}")
        criterion = decisions[spec["mask"]] if isinstance(spec["mask"], str) else spec["mask"]
        if isinstance(criterion, pd.Series):
            if not criterion.index.equals(decisions.index):
                raise ValueError("Boolean mask index differs from decisions index")
        else:
            criterion = pd.Series(criterion, index=decisions.index)
        if criterion.isna().any() or not pd.api.types.is_bool_dtype(criterion.dtype):
            raise ValueError("Filter masks must be nonmissing booleans; do not silently cast numbers/strings")
        mask &= criterion
        current = decisions.loc[mask]
        last_keys = add_stage(rows, current, stage_id=spec["stage_id"], stage=spec["stage"], threshold=spec["threshold"], basis_and_limit=spec["basis_and_limit"], evidence_type=spec["evidence_type"], source=spec.get("source", source), baseline_scaffolds=reference_keys, previous_scaffolds=last_keys, parent_stage=rows[-1]["stage_id"], previous_n=rows[-1]["n"])
    result = pd.DataFrame(rows, columns=ORIGINAL_COLUMNS + SCAFFOLD_COLUMNS)
    result.attrs["final_pass_generated_ids"] = decisions.loc[mask, "generated_id"].tolist()
    result.attrs["scaffold_policy"] = SCAFFOLD_POLICY
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, default=PROJECT)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    project = args.project_root.resolve()
    dest = args.output_dir or project / "experiment/reinvent4_expansion/final_filter"
    dest.mkdir(parents=True, exist_ok=True)
    funnel, audit, baseline = build_pre_final_funnel(project)
    write_table(dest / "pre_final_funnel", funnel)
    write_json(dest / "pre_final_funnel.json", {"audit": audit, "stages": funnel.to_dict(orient="records")})
    write_table(dest / "original_final_5_scaffold_context", baseline)
    print(funnel[["stage_id", "n", "scaffold_n", "excluded_since_parent"]].to_string(index=False))
    print("Audited counts only; no final generated candidate confirmed.")


if __name__ == "__main__":
    main()
