"""Independent final-gate validation using the original ASCII boundary operators.

Reads only frozen models/data and generated outputs; performs no ADMET inference,
training, calibration, docking, or candidate confirmation. Run with C:/Python314.
"""
from pathlib import Path
import ast
import datetime
import hashlib
import json

import joblib
import numpy as np
import pandas as pd
from scipy.stats import percentileofscore
from rdkit import Chem, rdBase, RDLogger
from rdkit.Chem import Crippen, Descriptors as D, FilterCatalog, Lipinski as L
from rdkit.Chem.Scaffolds import MurckoScaffold

B = Path(__file__).resolve().parent
ROOT = B.parents[2]
EXP = ROOT / "experiment"


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def sha(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def independent_scaffold(molecule):
    mol = Chem.Mol(molecule)
    for atom in mol.GetAtoms():
        atom.SetIsotope(0)
    Chem.RemoveStereochemistry(mol)
    mol = Chem.RemoveHs(mol)
    core = MurckoScaffold.GetScaffoldForMol(mol)
    return Chem.MolToSmiles(core, canonical=True, isomericSmiles=False)


def main():
    RDLogger.DisableLog("rdApp.*")
    assert rdBase.rdkitVersion == "2026.03.6", "Use original chemistry environment"
    source_paths = [
        B.parent / "analysis/generated_selected_poses_CNNscore_ge_0p80.parquet",
        B / "chemistry_946.parquet", B / "admet/admet_predictions_946.parquet",
        EXP / "final_selection/ADMET_30_endpoint_boundaries.csv",
        EXP / "admet_ai_full/endpoint_thresholds.tsv",
        EXP / "final_selection/selection_policy.json",
        EXP / "admet_ai_full/filter_policy.json",
        EXP / "admet_ai_full/reference/drugbank_2579_admet_2_0_1.csv",
        EXP / "solubility/professor_solubility_model.joblib",
        EXP / "solubility/executed_training_ast.py",
        EXP / "final_selection/final_candidates_5.parquet",
        B / "passed_candidates.parquet", B / "passed_candidates.csv",
        B / "passed_candidates_report.parquet", B / "passed_candidates_report.csv",
        B / "decisions_946.parquet", B / "ADMET_endpoint_decisions_946x30.parquet",
        B / "filter_audit.json",
    ]
    hashes = {p.relative_to(ROOT).as_posix(): sha(p) for p in source_paths}
    original = pd.read_parquet(source_paths[0]).set_index("generated_id", drop=False)
    chemistry = pd.read_parquet(source_paths[1]).set_index("generated_id", drop=False).loc[original.index]
    admet = pd.read_parquet(source_paths[2]).set_index("generated_id", drop=False).loc[original.index]
    assert len(original) == len(chemistry) == len(admet) == 946
    assert original.index.is_unique and chemistry.index.is_unique and admet.index.is_unique
    assert original.smiles.tolist() == chemistry.smiles.tolist() == admet.smiles.tolist()
    assert admet.admet_status.eq("ok").all()
    boundaries = pd.read_csv(source_paths[3], encoding="utf-8-sig").set_index("endpoint")
    tsv = pd.read_csv(source_paths[4], sep="\t", encoding="utf-8-sig")
    tsv = tsv[tsv.level.eq("normal")].set_index("endpoint")
    policy = read(source_paths[5])
    admet_policy = read(source_paths[6])
    assert len(boundaries) == len(tsv) == 30
    assert set(boundaries.index) == {x["endpoint"] for x in admet_policy["selected_endpoints"]}
    assert boundaries.operator.value_counts().to_dict() == {"<=": 25, ">=": 5}
    assert boundaries.operator.equals(tsv.loc[boundaries.index, "operator"])
    assert np.allclose(boundaries.normal_percentile_boundary,
                       tsv.loc[boundaries.index, "drugbank_percentile_threshold"], atol=1e-12, rtol=0)
    epsilon = policy["ADMET_boundary_floating_point_tolerance"]
    ref = pd.read_csv(source_paths[7])
    assert len(ref) == 2579
    endpoint_mask = {}
    percentile_difference = 0.0
    # Independent scipy implementation, not the production searchsorted helper.
    for endpoint, row in boundaries.iterrows():
        percentile = percentileofscore(ref[endpoint].to_numpy(), admet[endpoint].to_numpy(), kind="rank")
        saved = admet[endpoint + "_drugbank_approved_percentile"].to_numpy()
        percentile_difference = max(percentile_difference, float(np.abs(percentile - saved).max()))
        threshold = float(row.normal_percentile_boundary)
        if row.operator == ">=":
            mask = percentile >= threshold - epsilon
        elif row.operator == "<=":
            mask = percentile <= threshold + epsilon
        else:
            raise AssertionError("Unknown ASCII comparison operator")
        endpoint_mask[endpoint] = np.isfinite(percentile) & mask
    assert percentile_difference < 1e-10
    pass_admet = np.logical_and.reduce(list(endpoint_mask.values()))

    mols = [Chem.MolFromSmiles(s) for s in original.smiles]
    assert all(m is not None for m in mols)
    heavy_atoms = np.asarray([m.GetNumHeavyAtoms() for m in mols])
    ligand_efficiency = -original.affinity.to_numpy() / heavy_atoms
    assert np.array_equal(heavy_atoms, chemistry.heavy_atoms_recomputed.to_numpy())
    assert np.allclose(ligand_efficiency, chemistry.ligand_efficiency_docking, atol=1e-12, rtol=0)
    pass_le = ligand_efficiency >= policy["ligand_efficiency_min"]
    parameters = FilterCatalog.FilterCatalogParams()
    parameters.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    catalog = FilterCatalog.FilterCatalog(parameters)
    assert catalog.GetNumEntries() == 480
    pass_pains = np.asarray([not catalog.HasMatch(m) for m in mols])
    assert np.array_equal(pass_pains, chemistry.pass_PAINS.to_numpy())
    scaffolds = np.asarray([independent_scaffold(m) for m in mols])
    assert scaffolds.tolist() == chemistry.bm_scaffold_recomputed.tolist()

    # Extract only the professor's feature function. Never execute training nodes.
    tree = ast.parse(source_paths[9].read_text(encoding="utf-8"))
    feat_node = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "feat")
    namespace = dict(D=D, Crippen=Crippen, L=L)
    exec(compile(ast.Module(body=[feat_node], type_ignores=[]), "frozen_feature_only", "exec"), namespace)
    manual_features = np.asarray([[D.MolWt(m), Crippen.MolLogP(m), L.NumHDonors(m),
                                   L.NumHAcceptors(m), D.TPSA(m), L.NumRotatableBonds(m)] for m in mols])
    ast_features = np.asarray([namespace["feat"](m) for m in mols])
    assert np.array_equal(manual_features, ast_features)
    model = joblib.load(source_paths[8])
    logs = model.predict(manual_features)
    logS_difference = float(np.abs(logs - chemistry.professor_pred_logS_recomputed.to_numpy()).max())
    assert logS_difference < 1e-10
    pass_solubility = logs >= policy["solubility_logS_threshold"]
    assert np.array_equal(pass_solubility, logs >= -5.407032)

    decisions = pd.read_parquet(B / "decisions_946.parquet").set_index("generated_id").loc[original.index]
    for expected, column in [(pass_solubility, "pass_solubility_P25"),
                             (pass_admet, "pass_ADMET_normal"),
                             (pass_pains, "pass_PAINS"), (pass_le, "pass_LE_ge_0p30")]:
        assert np.array_equal(expected, decisions[column].to_numpy()), column
    detailed = pd.read_parquet(B / "ADMET_endpoint_decisions_946x30.parquet")
    assert len(detailed) == 946 * 30 and not detailed.duplicated(["generated_id", "endpoint"]).any()
    for endpoint, expected in endpoint_mask.items():
        saved = detailed[detailed.endpoint.eq(endpoint)].set_index("generated_id").loc[original.index]
        assert np.array_equal(saved.passed.to_numpy(), expected), endpoint

    cumulative = np.ones(len(original), dtype=bool)
    sequential = [len(original)]
    scaffold_counts = [len(set(scaffolds))]
    for mask in [pass_solubility, pass_admet, pass_pains, pass_le]:
        cumulative &= mask
        sequential.append(int(cumulative.sum()))
        scaffold_counts.append(len(set(scaffolds[cumulative])))
    assert sequential == [946, 933, 763, 763, 568]
    assert scaffold_counts[-1] == 168
    expected_ids = set(original.index[cumulative])
    passed = pd.read_parquet(B / "passed_candidates.parquet")
    assert set(passed.generated_id) == expected_ids and passed.generated_id.is_unique
    assert passed.affinity.is_monotonic_increasing
    assert np.array_equal(cumulative, decisions.passes_final_criteria.to_numpy())
    assert not passed.final_selection_confirmed.any()
    report = pd.read_parquet(B / "passed_candidates_report.parquet")
    for path in [B / "passed_candidates.csv", B / "passed_candidates_report.csv"]:
        csv = pd.read_csv(path, encoding="utf-8-sig")
        assert len(csv) == 568 and csv.generated_id.tolist() == passed.generated_id.tolist()
        for column in ["affinity", "CNNscore", "CNNaffinity", "ligand_efficiency_docking",
                       "professor_pred_logS_recomputed", "max_tanimoto_jh2_447"]:
            assert np.allclose(csv[column], passed[column], rtol=0, atol=1e-12), (path.name, column)
    assert report.generated_id.tolist() == passed.generated_id.tolist()
    assert report.shape[1] == 24 and not report.final_selection_confirmed.any()

    # Reproduce the preliminary error without depending on console text encoding.
    all_low = np.logical_and.reduce([admet[e + "_drugbank_approved_percentile"].to_numpy()
        <= policy["ADMET_max_adverse_percentile"] + epsilon for e in boundaries.index])
    wrong_mask = pass_solubility & all_low & pass_pains & pass_le
    assert int(wrong_mask.sum()) == 353 and len(set(scaffolds[wrong_mask])) == 131
    five = pd.read_parquet(source_paths[10])
    superior = passed[passed.affinity < five.affinity.min()]
    assert len(superior) == 1
    own = pd.read_parquet(B.parent / "analysis/generated_vs_own_parent.parquet")
    own = own[own.better_all_three & own.generated_id.isin(expected_ids)]
    assert own.generated_id.nunique() == 2
    result = dict(passed=True, completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        independent_method="Original 2026-12-05 boundary CSV ASCII operators; scipy rank; independent RDKit chemistry; frozen professor model only",
        original_boundary_operator_counts=boundaries.operator.value_counts().to_dict(),
        original_csv_matches_original_tsv=True, all_28380_endpoint_decisions_match=True,
        max_percentile_difference=percentile_difference, max_saved_model_logS_difference=logS_difference,
        heavy_atom_LE_PAINS_scaffolds_recomputed=True, sequential_counts=sequential,
        sequential_scaffold_counts=scaffold_counts, exact_final_ID_set_matches=True,
        full_and_report_CSV_rows_and_scores_match=True, pass_n=568, pass_scaffold_n=168,
        preliminary_all_low_error_reproduction=dict(pass_n=353, scaffold_n=131,
            explanation="Treating all 30 endpoints as lower-is-better reproduces the erroneous preliminary count exactly. Five absorption/solubility endpoints must use >=; the saved UTF-8 policy and original ASCII boundary operators agree."),
        affinity_superior_to_best_original=superior[["generated_id", "affinity", "CNNaffinity", "ligand_efficiency_docking"]].to_dict("records"),
        own_parent_all_three_improved_retained=sorted(own.generated_id.unique().tolist()),
        ADMET_reinferred=False, predictive_models_retrained=False, reference_recalibrated=False,
        final_selection_confirmed=False, source_sha256=hashes,
        source_hashes_unchanged=all(sha(ROOT / rel) == value for rel, value in hashes.items()))
    assert result["source_hashes_unchanged"]
    (B / "independent_filter_validation.json").write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({k: v for k, v in result.items() if k != "source_sha256"}, ensure_ascii=True), flush=True)


if __name__ == "__main__":
    main()
