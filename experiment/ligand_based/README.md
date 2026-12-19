# TYK2 JH2 ligand based assessment

All new files in this directory supplement the existing report. The original project outputs remain unchanged.

- `ligand_analysis_audit.json` and `conformer_optimization_audit.json`: input SHA-256 hashes, RDKit version, seed, structure source, conformer generation and MMFF94 convergence status, and the shared evaluation cohort definition.
- `usrcat/usrcat_scores.csv` and `usrcat/usrcat_audit.json`: best conformer USRCAT similarity against crystal pose ZSB.
- `o3a/o3a_scores.csv` and `o3a/o3a_audit.json`: O3A score and RMSD over O3A matched atoms.
- `pharm2d/pharm2d_max_tc.csv`: each final candidate's maximum Gobbi 2D pharmacophore Tanimoto against 447 JH2 actives.
- `pharm2d/evaluation_4521_similarity.csv`: both Morgan and Gobbi Pharm2D scores for the reused independent evaluation cohort.
- `pharm2d/candidate_similarity_for_scatter.csv`: same two axes for the five selected candidates.
- `figures/morgan_vs_pharm2d.png`: 160 mm wide evaluation-set scatter with candidate overlays.
- `chemprop/metrics.json` and `chemprop/README.md`: CUDA Chemprop training and common independent evaluation metrics, runtime, versions, and hashes.
- `REPORT_ADDENDUM.md`: table additions and figure caption text for the report.

Chemprop score is a model prediction ranking measured JH2 actives against assumed-inactive, untested ChEMBL background. None of these computational scores are experimental activity, safety, or selectivity measurements.
