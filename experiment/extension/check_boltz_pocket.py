from __future__ import annotations

import csv
import gzip
import json
import math
from pathlib import Path

import gemmi
import numpy as np
from Bio.Align import PairwiseAligner
from rdkit import Chem


ROOT = Path(__file__).resolve().parents[2]
EXT = Path(__file__).resolve().parent
OUT_CSV = EXT / "boltz_pocket_check.csv"
FINAL_CSV = ROOT / "experiment/final_selection/final_candidates_5.csv"
MANIFEST_CSV = ROOT / "experiment/final_selection/pose_manifest.csv"
GNINA_SELECTED = ROOT / "experiment/final_selection/poses/final_5_selected_poses.sdf.gz"
TYK2_CIF = ROOT / "experiment/sources/8S9A.cif"
BOLTZ_DIR = EXT / "boltz2/output/boltz_results_inputs/predictions"


def aa_code(residue) -> str | None:
    info = gemmi.find_tabulated_residue(residue.name)
    if info is None or not info.is_amino_acid():
        return None
    code = info.one_letter_code
    return code if code and code != "?" else None


def residue_records(chain):
    rows = []
    for residue in chain:
        code = aa_code(residue)
        ca = next((a for a in residue if a.name == "CA" and a.element.name == "C"), None)
        if code and ca is not None:
            rows.append((code, residue, np.array([ca.pos.x, ca.pos.y, ca.pos.z], dtype=float)))
    return rows


def align_ca_pairs(predicted, experimental):
    seq_pred = "".join(row[0] for row in predicted)
    seq_exp = "".join(row[0] for row in experimental)
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -2.0
    aligner.open_gap_score = -8.0
    aligner.extend_gap_score = -0.5
    alignment = aligner.align(seq_pred, seq_exp)[0]
    pred_idx, exp_idx = alignment.indices
    pairs = [(int(i), int(j)) for i, j in zip(pred_idx, exp_idx) if i >= 0 and j >= 0]
    # Retain only identical amino-acid matches with observed CA coordinates.
    return [(i, j) for i, j in pairs if predicted[i][0] == experimental[j][0]], alignment


def kabsch(mobile: np.ndarray, target: np.ndarray):
    mobile_center = mobile.mean(axis=0)
    target_center = target.mean(axis=0)
    m0 = mobile - mobile_center
    t0 = target - target_center
    u, _, vt = np.linalg.svd(m0.T @ t0)
    correction = np.eye(3)
    correction[2, 2] = np.linalg.det(u @ vt)
    rotation = u @ correction @ vt
    translation = target_center - mobile_center @ rotation
    transformed = mobile @ rotation + translation
    rmsd = float(np.sqrt(np.mean(np.sum((transformed - target) ** 2, axis=1))))
    return rotation, translation, rmsd


def fit_to_8s9a(predicted, experimental, pairs, zsb_center):
    # Fit the conserved pocket neighborhood (CA within 15 A of ZSB), then
    # iteratively remove flexible outliers while preserving a broad core fit.
    selected = [
        (i, j) for i, j in pairs
        if np.linalg.norm(experimental[j][2] - zsb_center) <= 15.0
    ]
    scope = "8S9A C-alpha within 15 A of ZSB centroid"
    if len(selected) < 20:
        selected = pairs
        scope = "all sequence-matched C-alpha atoms (fallback; <20 local pairs)"
    keep = list(selected)
    for _ in range(5):
        p = np.array([predicted[i][2] for i, _ in keep])
        e = np.array([experimental[j][2] for _, j in keep])
        rotation, translation, _ = kabsch(p, e)
        fitted = p @ rotation + translation
        errors = np.linalg.norm(fitted - e, axis=1)
        trimmed = [pair for pair, err in zip(keep, errors) if err <= 3.0]
        if len(trimmed) < 20 or len(trimmed) == len(keep):
            break
        keep = trimmed
    p = np.array([predicted[i][2] for i, _ in keep])
    e = np.array([experimental[j][2] for _, j in keep])
    rotation, translation, fit_rmsd = kabsch(p, e)
    return rotation, translation, fit_rmsd, len(keep), scope


def centroid(coords: np.ndarray) -> np.ndarray:
    return coords.mean(axis=0)


def get_ligand_from_boltz(path: Path, expected_elements: list[str]):
    structure = gemmi.read_structure(str(path))
    options = []
    for chain in structure[0]:
        for residue in chain:
            atoms = [a for a in residue if a.element.name not in {"H", "D"}]
            if len(atoms) == len(expected_elements):
                elements = [a.element.name for a in atoms]
                if elements == expected_elements:
                    coords = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in atoms], dtype=float)
                    options.append((chain.name, residue.name, atoms, coords))
    if len(options) != 1:
        raise RuntimeError(f"Expected one ligand residue matching atom sequence in {path}; got {len(options)}")
    return structure, options[0]


def read_gnina_selected():
    manifest = {
        row["candidate_label"]: row["dock_id"]
        for row in csv.DictReader(MANIFEST_CSV.open(encoding="utf-8-sig", newline=""))
    }
    molecules = {
        mol.GetProp("_Name"): mol
        for mol in Chem.ForwardSDMolSupplier(gzip.open(GNINA_SELECTED, "rb"), removeHs=False)
        if mol is not None
    }
    return manifest, molecules


def symmetry_rmsd_no_fit(template: Chem.Mol, pose: Chem.Mol, boltz_coords: np.ndarray) -> tuple[float, int]:
    pose_heavy = Chem.RemoveHs(pose)
    matches = template.GetSubstructMatches(
        pose_heavy, uniquify=False, useChirality=True, maxMatches=100000
    )
    if not matches:
        raise RuntimeError("GNINA selected pose graph does not match candidate SMILES")
    pose_coords = np.asarray(pose_heavy.GetConformer().GetPositions(), dtype=float)
    values = []
    for match in matches:
        mapped_boltz = boltz_coords[np.asarray(match, dtype=int)]
        values.append(float(np.sqrt(np.mean(np.sum((mapped_boltz - pose_coords) ** 2, axis=1)))))
    return min(values), len(matches)


def main():
    candidates = {
        row["candidate_label"]: row
        for row in csv.DictReader(FINAL_CSV.open(encoding="utf-8-sig", newline=""))
    }
    pose_manifest, selected_poses = read_gnina_selected()
    crystal = gemmi.read_structure(str(TYK2_CIF))
    crystal_chain = crystal[0]["A"]
    experimental = residue_records(crystal_chain)
    zsb_residues = [res for res in crystal_chain if res.name == "ZSB"]
    if not zsb_residues:
        raise RuntimeError("ZSB co-crystal ligand not found in 8S9A chain A")
    zsb_atoms = [a for a in zsb_residues[0] if a.element.name not in {"H", "D"}]
    zsb_coords = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in zsb_atoms], dtype=float)
    zsb_center = centroid(zsb_coords)

    rows = []
    for candidate, row in candidates.items():
        template = Chem.MolFromSmiles(row["model_smiles"])
        if template is None:
            raise RuntimeError(f"Could not parse model_smiles for {candidate}")
        expected_elements = [atom.GetSymbol() for atom in template.GetAtoms()]
        boltz_path = BOLTZ_DIR / candidate / f"{candidate}_model_0.cif"
        boltz_structure, ligand_record = get_ligand_from_boltz(boltz_path, expected_elements)
        ligand_chain, ligand_residue, ligand_atoms, pred_ligand_coords = ligand_record
        predicted = residue_records(boltz_structure[0]["A"])
        pairs, alignment = align_ca_pairs(predicted, experimental)
        if len(pairs) < 100:
            raise RuntimeError(f"Insufficient matched protein C-alpha atoms for {candidate}: {len(pairs)}")
        rotation, translation, protein_rmsd, fit_count, fit_scope = fit_to_8s9a(
            predicted, experimental, pairs, zsb_center
        )
        aligned_ligand = pred_ligand_coords @ rotation + translation
        boltz_center = centroid(aligned_ligand)
        zsb_distance = float(np.linalg.norm(boltz_center - zsb_center))

        selected_id = pose_manifest[candidate]
        gnina_pose = selected_poses[selected_id]
        gnina_heavy_coords = np.array([
            gnina_pose.GetConformer().GetAtomPosition(atom.GetIdx())
            for atom in gnina_pose.GetAtoms() if atom.GetAtomicNum() > 1
        ], dtype=float)
        if gnina_heavy_coords.shape != aligned_ligand.shape:
            raise RuntimeError(f"Heavy-atom count differs for {candidate}")
        gnina_center = centroid(gnina_heavy_coords)
        center_delta = float(np.linalg.norm(boltz_center - gnina_center))
        heavy_rmsd, mapping_count = symmetry_rmsd_no_fit(template, gnina_pose, aligned_ligand)
        gnina_zsb_distance = float(np.linalg.norm(gnina_center - zsb_center))

        confidence_path = BOLTZ_DIR / candidate / f"confidence_{candidate}_model_0.json"
        confidence = json.loads(confidence_path.read_text(encoding="utf-8"))
        rows.append({
            "candidate": candidate,
            "boltz_model": boltz_path.relative_to(EXT).as_posix(),
            "gnina_selected_pose_id": selected_id,
            "ligand_heavy_atoms": template.GetNumAtoms(),
            "protein_alignment_CA_pairs": len(pairs),
            "protein_fit_CA_count": fit_count,
            "protein_fit_scope": fit_scope,
            "protein_fit_RMSD_A": protein_rmsd,
            "boltz_ligand_center_x_A": boltz_center[0],
            "boltz_ligand_center_y_A": boltz_center[1],
            "boltz_ligand_center_z_A": boltz_center[2],
            "8S9A_ZSB_center_x_A": zsb_center[0],
            "8S9A_ZSB_center_y_A": zsb_center[1],
            "8S9A_ZSB_center_z_A": zsb_center[2],
            "Boltz_to_ZSB_center_distance_A": zsb_distance,
            "GNINA_to_ZSB_center_distance_A": gnina_zsb_distance,
            "Boltz_to_GNINA_ligand_center_distance_A": center_delta,
            "Boltz_vs_GNINA_selected_heavy_atom_RMSD_A": heavy_rmsd,
            "symmetry_atom_mappings_checked": mapping_count,
            "GNINA_selected_CNNscore": float(gnina_pose.GetProp("CNNscore")),
            "GNINA_selected_minimizedAffinity_kcal_mol": float(gnina_pose.GetProp("minimizedAffinity")),
            "Boltz_confidence_score": confidence["confidence_score"],
            "Boltz_ligand_ipTM": confidence["ligand_iptm"],
            "atom_order_check": "Boltz CIF heavy-atom element sequence exactly matches model_smiles atom sequence; GNINA pose matched by RDKit molecular graph and symmetry permutations.",
        })

    with OUT_CSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    summary = {
        "method": "Align each Boltz protein C-alpha model to the 8S9A chain-A crystal structure using sequence-matched local pocket residues; transform predicted ligand coordinates to the 8S9A frame; compare centroid positions and symmetry-corrected heavy-atom RMSD to the archived GNINA selected pose without ligand fitting.",
        "8S9A_structure": "experiment/sources/8S9A.cif, chain A",
        "ZSB_heavy_atom_count": len(zsb_atoms),
        "ZSB_centroid_A": zsb_center.tolist(),
        "gnina_pose_archive": "experiment/final_selection/poses/final_5_selected_poses.sdf.gz, selected records identified by pose_manifest.csv",
        "boltz_inputs": "single-sequence, no-template outputs already in boltz2/output/boltz_results_inputs/predictions/",
        "mapping_basis": "Boltz CIF ligand heavy-atom element order was checked against the candidate model_smiles atom order; GNINA-vs-Boltz atom correspondence is determined by RDKit graph isomorphisms and all returned symmetry matches.",
        "rmsd_definition": "No ligand alignment after protein alignment; heavy-atom RMSD is minimized over symmetry-equivalent graph mappings.",
        "rows": rows,
    }
    (EXT / "boltz_pocket_check_method.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8", newline="\n"
    )
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
