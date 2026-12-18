# TYK2 JH2 virtual-screening extensions

This directory contains add-on analyses for the five selected candidates (A01, A07, A09, A10, B10), the positive control deucravacitinib (CHEMBL4435170), and the 8S9A co-crystal ligand ZSB. Existing experiment files were left unchanged; `skill/screening-report/SKILL.md` was updated as requested.

## Results at a glance

| Analysis | Outcome |
|---|---|
| Direct RCSB JAK structure search and cross-docking | JAK2 JH2 structure 8B9H (1.50 Å, Z902-A3 co-crystal) was selected from the direct RCSB JAK2 JH2 search. GNINA 1.3.3 ran six ligands on 8S9A and 8B9H; 8B9H contains W659A/W777A/F794H substitutions. |
| AutoDock Vina on 8S9A | Seven ligands docked. ZSB symmetry-corrected heavy-atom RMSD: 0.3337 Å. Vina favorable rank vs GNINA CNNscore had Spearman ρ=0.7714 over six molecules including ZSB; raw Vina affinity vs GNINA affinity had ρ=0.3714. For the final five alone, favorable-rank/CNNscore ρ=0.80 and raw-affinity/affinity ρ=−0.10. |
| Scaffold-split activity model | RandomForestClassifier held-out AUC 0.9026, EF10 1.046; existing Gradient Boosting AUC 0.9026 and CUDA MLP AUC 0.9333. This scaffold-split test set has 68 compounds, 65 positives. It differs from the independent external set (68 actives + 4,453 background compounds). |
| Learned synthetic-complexity score | Final-five SCScore mean 4.95 on a 1–5 scale (near the upper limit), while SA score mean 2.99 indicates easier synthesis; their indications conflict. Across the 573 molecules, Spearman ρ=−0.0018, p=0.9663. |
| Boltz-2 co-folding and pose check | GPU run completed for 5/5. After local protein alignment to 8S9A, Boltz ligand centers were 2.25–3.29 Å from the ZSB center; center distances from GNINA selected poses were 3.57–6.99 Å and symmetry-corrected heavy-atom RMSD was 8.47–9.96 Å. MSA was empty; confidence is not experimental binding evidence. |

## 1. RCSB JAK structure search

`search_jak_structures.py` submitted direct full-text searches to the RCSB Search API for JAK1/2/3 JH2 and peficitinib structures, then queried the RCSB Data API for metadata and downloaded the selected mmCIF coordinates. Search payloads, selected identifiers, UniProt accessions, resolution, metadata, and hashes are recorded in `jak_structure_search.json` and `jak_structure_candidates.csv`; coordinates are in `structures/`.

| Target | PDB | Resolution | Domain and ligand |
|---|---|---:|---|
| JAK1 | [6AAH](https://www.rcsb.org/structure/6AAH) | 1.83 Å | JH1, peficitinib |
| JAK2 | [6AAJ](https://www.rcsb.org/structure/6AAJ) | 2.37 Å | JH1, peficitinib |
| JAK3 | [6AAK](https://www.rcsb.org/structure/6AAK) | 2.67 Å | JH1, peficitinib |

JAK1 JH2 full-text results included false-positive TYK2 entries (UniProt P29597); the JAK3 JH2 query returned no results. Although JAK2 JH2 entries exist, a comparable JAK1/2/3 JH2 set was not identified. The selected JH1 structures therefore cannot establish selectivity for the TYK2 JH2 allosteric site.

The earlier failed-attempt record remains in `jak_crossdock_status.json`; Docker Desktop was subsequently started and the requested GNINA run completed. A second direct RCSB Search API query for `JAK2 JH2` identified [8B9H](https://www.rcsb.org/structure/8B9H), a 1.50 Å X-ray structure titled “Crystal structure of JAK2 JH2 in complex with Z902-A3.” RCSB identifies UniProt O60674, 289 residues, and engineered substitutions W659A, W777A, F794H. It was selected because it is a high-resolution ligand-bound JAK2 JH2 structure whose co-crystal ligand defines a JH2 pocket. The substitutions are a material limitation: the score comparison is structure-specific and is not an experimental selectivity measurement. Search results, selection metadata, structure hashes and ligand-derived docking box are in `jak2_crossdock/rcsb_jak2_jh2_search.json` and `jak2_crossdock/jak2_crossdock_run.json`.

GNINA 1.3.3 (Docker image `gnina/gnina:v1.3.3`) used CNN rescore, Vina scoring, exhaustiveness 16, 9 modes, seed 20261130 and 8 CPUs for each of six molecules against both targets. The 8S9A box matches the existing 22 Å box; the JAK2 box is centered on the Z902-A3 co-crystal ligand with 22 Å sides. The 8B9H receptor was prepared with PDB2PQR 3.8.0, AMBER, PROPKA pH 7.4. Results report the CNNscore-selected mode among returned poses; affinity deltas are descriptive, not calibrated free-energy differences.

| Ligand | 8S9A affinity | 8B9H affinity | Δ affinity (8B9H−8S9A) | 8S9A CNNscore | 8B9H CNNscore |
|---|---:|---:|---:|---:|---:|
| A01 | −10.12 | −8.69 | +1.43 | 0.95 | 0.78 |
| A07 | −9.66 | −9.14 | +0.52 | 0.92 | 0.18 |
| A09 | −10.42 | −9.16 | +1.25 | 0.91 | 0.86 |
| A10 | −11.42 | −9.19 | +2.23 | 0.96 | 0.69 |
| B10 | −8.73 | −7.37 | +1.37 | 0.79 | 0.53 |
| CHEMBL4435170 deucravacitinib | −8.99 | −8.22 | +0.77 | 0.98 | 0.57 |

Affinity values are kcal/mol. The full-precision results, 12 GNINA commands/logs/pose files, receptor preparation, direct RCSB response and selection metadata are retained in `jak2_crossdock/`. Run with:

```powershell
python experiment/extension/run_jak2_crossdock.py
```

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

ZSB's symmetry-corrected heavy-atom RMSD to its co-crystal coordinates was 0.3337 Å. Ranking correlations use existing archived GNINA scores for the five finalists and ZSB (six molecules), not a new same-batch GNINA run. Vina favorable rank versus GNINA CNNscore had ρ=0.7714; raw Vina affinity versus GNINA empirical affinity had ρ=0.3714. For the five finalists without ZSB, favorable Vina rank versus CNNscore had ρ=0.80 and raw Vina affinity versus GNINA affinity had ρ=−0.10. CHEMBL4435170 has no matching archived GNINA score for this Vina data set. Scores measure different quantities and are not combined. `vina_results.json`, `vina_rank_comparison.csv`, receptor and ligand inputs, and poses contain the run record.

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

All seven compounds in the EF10 selection were positive. With 95.6% positives in this scaffold-split test set, EF10 is close to its prevalence baseline and does not distinguish ranking quality. This is a 68-compound test set with 65 positives and 3 negatives. It is different from the independent external evaluation set used in the existing activity report, which has 68 known actives and 4,453 background compounds (4,521 total). Do not mix the metrics between these sets. Metrics, predictions and fitted model are saved as `activity_model_metrics.json`, `activity_test_predictions.csv` and `random_forest_classifier.joblib`.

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

For the final five, SCScore averages 4.95 on the 1–5 scale, close to its upper limit, whereas SA score averages 2.99, the more synthesis-friendly indication. These scores therefore point in opposite directions for this set. Across all 573 molecules, SCScore and SA score were effectively uncorrelated (Spearman ρ=−0.0018, p=0.9663). SCScore estimates synthetic complexity from a learned model, while SA score is a fragment-contribution heuristic. `synthesis_scores.csv` contains the per-molecule values and `synthesis_metrics.json` the summary.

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

`check_boltz_pocket.py` aligned each predicted protein to 8S9A using sequence-matched Cα atoms within 15 Å of ZSB, trimming Cα outliers above 3 Å. After this protein fit, all five Boltz ligand centers were 2.25–3.29 Å from the 8S9A ZSB centroid. Their centers were 3.57–6.99 Å from the corresponding archived GNINA selected-pose centers; symmetry-corrected heavy-atom RMSD without any ligand fitting was 8.47–9.96 Å. Thus the predicted ligand centers lie near the ZSB site, while the Boltz poses do not reproduce the existing GNINA selected poses. Per-candidate measurements and alignment details are in `boltz_pocket_check.csv` and `boltz_pocket_check_method.json`.

```powershell
python experiment/extension/check_boltz_pocket.py
```

Command template (paths depend on the local Boltz installation and downloaded model cache):

```powershell
& .\experiment\extension\run_boltz.ps1 -BoltzExecutable "C:\path\to\boltz.exe" -PythonExecutable "C:\path\to\python.exe" -Cache "C:\path\to\boltz-cache"
```

The full command line and effective options are recorded in `boltz_run_configuration.json`.
