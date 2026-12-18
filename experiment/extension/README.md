# TYK2 JH2 virtual-screening extensions

This directory contains add-on analyses for the five selected candidates (A01, A07, A09, A10, B10), the positive control deucravacitinib (CHEMBL4435170), and the 8S9A co-crystal ligand ZSB. Existing experiment files were left unchanged; `skill/screening-report/SKILL.md` was updated as requested.

## Results at a glance

| Analysis | Outcome |
|---|---|
| Direct RCSB JAK structure search | JAK1 6AAH, JAK2 6AAJ, JAK3 6AAK were found as peficitinib-bound JH1 structures. No suitable JAK1/2/3 JH2 trio was found. GNINA cross-docking was not run because GNINA was unavailable and Docker's Linux engine could not start. |
| AutoDock Vina on 8S9A | Seven ligands docked. ZSB symmetry-corrected heavy-atom RMSD: 0.3337 Å. For the six compounds with archived GNINA scores, Spearman ρ was 0.7714 (Vina favorable rank vs CNNscore) and 0.3714 (Vina affinity vs GNINA empirical affinity). Deucravacitinib had no comparable archived GNINA score. |
| Scaffold-split activity model | RandomForestClassifier held-out AUC 0.9026, EF10 1.046; existing Gradient Boosting AUC 0.9026 and CUDA MLP AUC 0.9333. Test set: 68 compounds, 65 positives, so EF10 has little discriminatory value. |
| Learned synthetic-complexity score | SCScore calculated for 5 finalists and 568 REINVENT-passed molecules (n=573). Spearman correlation with RDKit SA score: ρ=−0.0018, p=0.9663. SA scores recalculated for all 573 matched the stored 568 REINVENT values exactly. |
| Boltz-2 co-folding | GPU run completed for 5/5 candidates, with no failures. Confidence score range 0.8915–0.9069; ligand ipTM 0.9146–0.9644. MSA was empty (single-sequence mode); confidence is not experimental binding evidence. |

## 1. RCSB JAK structure search

`search_jak_structures.py` submitted direct full-text searches to the RCSB Search API for JAK1/2/3 JH2 and peficitinib structures, then queried the RCSB Data API for metadata and downloaded the selected mmCIF coordinates. Search payloads, selected identifiers, UniProt accessions, resolution, metadata, and hashes are recorded in `jak_structure_search.json` and `jak_structure_candidates.csv`; coordinates are in `structures/`.

| Target | PDB | Resolution | Domain and ligand |
|---|---|---:|---|
| JAK1 | [6AAH](https://www.rcsb.org/structure/6AAH) | 1.83 Å | JH1, peficitinib |
| JAK2 | [6AAJ](https://www.rcsb.org/structure/6AAJ) | 2.37 Å | JH1, peficitinib |
| JAK3 | [6AAK](https://www.rcsb.org/structure/6AAK) | 2.67 Å | JH1, peficitinib |

JAK1 JH2 full-text results included false-positive TYK2 entries (UniProt P29597); the JAK3 JH2 query returned no results. Although JAK2 JH2 entries exist, a comparable JAK1/2/3 JH2 set was not identified. The selected JH1 structures therefore cannot establish selectivity for the TYK2 JH2 allosteric site.

GNINA cross-docking was not run: `where.exe gnina` found no executable, and Docker could not connect to its Linux engine. These environmental limitations are recorded in `jak_crossdock_status.json`. No cross-docking scores are reported.

Command:

```powershell
python experiment/extension/search_jak_structures.py
```

## 2. AutoDock Vina redocking and ranking

AutoDock Vina 1.2.7 docked the five finalists, CHEMBL4435170 deucravacitinib, and ZSB into 8S9A chain A. Settings: Vina scoring, exhaustiveness 16, 9 modes, seed 20261130, 8 CPUs, center (9.3595, −36.2905, 26.5560) Å and 22 Å per box dimension. Meeko 0.9.0 prepared the receptor. Its template matching failed for LEU A:791 because the side-chain atoms had zero occupancy; only that residue was omitted from the Vina receptor PDBQT. The source receptor was not modified.

| Ligand | Vina affinity (kcal/mol) |
|---|---:|
| A01 | −10.510 |
| A07 | −10.610 |
| A09 | −10.210 |
| A10 | −11.040 |
| B10 | −10.810 |
| CHEMBL4435170 deucravacitinib | −9.990 |
| ZSB | −9.718 |

ZSB's symmetry-corrected heavy-atom RMSD to its co-crystal coordinates was 0.3337 Å. Ranking correlations use existing archived GNINA scores for the five finalists and ZSB (six shared compounds), not a new same-batch GNINA run. Vina favorable rank versus GNINA CNNscore had ρ=0.7714; raw Vina affinity versus GNINA empirical affinity had ρ=0.3714. The two scores measure different quantities and are not combined. `vina_results.json`, `vina_rank_comparison.csv`, receptor and ligand inputs, and poses contain the run record.

Versions: Vina 1.2.7 (official Windows release; SHA-256 `e0c4b2715e0c1a74f6e92d0f3be0328ac97542eafbc111e6b1efad897a73cce5`), Meeko 0.9.0, gemmi 0.7.5, RDKit 2026.03.6. Command:

```powershell
python experiment/extension/run_vina.py
```

## 3. Additional scaffold-split activity model

`model_and_synth.py` trained a RandomForestClassifier on the existing JH2 scaffold-split training set (312 molecules). The held-out split contains 68 molecules, 65 positive at pAffinity ≥6.0 (1 μM) and 3 negative; no scaffold crosses the split. Configuration: 500 trees, `max_features=sqrt`, `min_samples_leaf=2`, `class_weight=balanced_subsample`, random seed 20261130.

| Model | ROC AUC | EF10 |
|---|---:|---:|
| New RandomForestClassifier | 0.9026 | 1.046 |
| Existing Gradient Boosting model | 0.9026 | 1.046 |
| Existing CUDA MLP model | 0.9333 | 1.046 |

All seven compounds in the EF10 selection were positive. With 95.6% positives in the test set, EF10 is close to its prevalence baseline and does not distinguish ranking quality. Metrics, predictions and fitted model are saved as `activity_model_metrics.json`, `activity_test_predictions.csv` and `random_forest_classifier.joblib`.

Environment: Python 3.14.7, scikit-learn 1.9.1, RDKit 2026.03.6, NumPy 2.5.3. Command:

```powershell
python experiment/extension/model_and_synth.py
```

## 4. SCScore and SA score

The standalone SCScore implementation and pretrained checkpoint were obtained from the [Coley et al. SCScore repository](https://github.com/connorcoley/scscore), upstream commit `37090a6aa8220408f572de20224c33c221312d16`. The NumPy standalone implementation was made compatible with the installed NumPy by using `numpy.exp` in its sigmoid. The model uses 1024-bit Morgan fingerprints (radius 2). The checkpoint SHA-256 is `fa90bd552307b2efd05eb1e53033bc9eadadfd5bdca682e541040982af99536b`; source and license are in `vendor/scscore/`.

| Group | n | SCScore mean (range) | RDKit SA score mean (range) |
|---|---:|---:|---:|
| Final candidates | 5 | 4.9497 (4.8097–5.0000) | 2.9865 (2.3833–3.1905) |
| REINVENT-passed molecules | 568 | 4.7218 (3.6259–5.0000) | 2.7163 (2.1714–3.1521) |

Across all 573 molecules, SCScore and SA score were effectively uncorrelated (Spearman ρ=−0.0018, p=0.9663). These metrics represent different notions: SCScore estimates synthetic complexity from a learned model, while SA score is a fragment-contribution heuristic. `synthesis_scores.csv` contains the per-molecule values and `synthesis_metrics.json` the summary.

## 5. Boltz-2 co-folding

Boltz 2.2.1 ran on an NVIDIA GeForce RTX 4060 (8 GB, CUDA 12.6) using Python 3.11.18 and PyTorch 2.12.0+cu126. The input protein was the 295-residue 8S9A entity 1 sequence and the five finalist SMILES. Single-sequence mode used an empty MSA, no template, one diffusion sample, 200 sampling steps, 3 recycling steps and seed 20261130. Predictions completed for all five candidates; model CIF and confidence JSON files are retained under `boltz2/output/.../predictions/`.

| Candidate | Confidence score | Ligand ipTM |
|---|---:|---:|
| A01 | 0.8996 | 0.9482 |
| A07 | 0.8915 | 0.9471 |
| A09 | 0.9069 | 0.9644 |
| A10 | 0.9003 | 0.9605 |
| B10 | 0.8929 | 0.9146 |

No MSA was supplied, which can reduce prediction accuracy. Confidence scores describe model confidence and do not demonstrate experimental binding or affinity. Boltz documentation: [prediction guide](https://github.com/jwohlwend/boltz/blob/main/docs/prediction.md). Input YAML, exact run configuration, output hashes and summary metrics are stored in `boltz2/inputs/`, `boltz_run_configuration.json`, `boltz_metrics.json` and `boltz_predictions.csv`.

Command template (paths depend on the local Boltz installation and downloaded model cache):

```powershell
& .\experiment\extension\run_boltz.ps1 -BoltzExecutable "C:\path\to\boltz.exe" -PythonExecutable "C:\path\to\python.exe" -Cache "C:\path\to\boltz-cache"
```

The full command line and effective options are recorded in `boltz_run_configuration.json`.
