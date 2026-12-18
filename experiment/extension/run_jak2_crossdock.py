from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import math
import shutil
import subprocess
from pathlib import Path

import gemmi
import requests
from rdkit import Chem


ROOT = Path(__file__).resolve().parents[2]
EXT = Path(__file__).resolve().parent
OUT = EXT / "jak2_crossdock"
SEARCH_API = "https://search.rcsb.org/rcsbsearch/v2/query"
DATA_API = "https://data.rcsb.org/rest/v1/core"
IMAGE = "gnina/gnina:v1.3.3"
SEED = 20261130
EXHAUSTIVENESS = 16
NUM_MODES = 9
CPU = 8
COMPOUNDS = {
    "A01": EXT / "vina/inputs/A01.sdf",
    "A07": EXT / "vina/inputs/A07.sdf",
    "A09": EXT / "vina/inputs/A09.sdf",
    "A10": EXT / "vina/inputs/A10.sdf",
    "B10": EXT / "vina/inputs/B10.sdf",
    "CHEMBL4435170_deucravacitinib": EXT / "vina/inputs/CHEMBL4435170_deucravacitinib.sdf",
}


def write_lf(path: Path, text: str, encoding: str = "utf-8"):
    path.write_bytes(text.replace("\r\n", "\n").replace("\r", "\n").encode(encoding))


def request_json(url: str, **kwargs):
    response = requests.get(url, timeout=90, **kwargs)
    response.raise_for_status()
    return response.json()


def rcsb_search_and_select() -> tuple[str, dict]:
    payload = {
        "query": {
            "type": "terminal",
            "service": "full_text",
            "parameters": {"value": "JAK2 JH2"},
        },
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": 0, "rows": 100},
            "scoring_strategy": "combined",
        },
    }
    response = requests.post(SEARCH_API, json=payload, timeout=90)
    response.raise_for_status()
    search_result = response.json()
    ids = [row["identifier"] for row in search_result.get("result_set", [])]
    candidates = []
    for pdb_id in ids:
        entry = request_json(f"{DATA_API}/entry/{pdb_id}")
        title = entry.get("struct", {}).get("title", "")
        if "jak2" not in title.lower() or "jh2" not in title.lower():
            continue
        polymer_ids = entry.get("rcsb_entry_container_identifiers", {}).get(
            "polymer_entity_ids", []
        )
        polymer = request_json(f"{DATA_API}/polymer_entity/{pdb_id}/{polymer_ids[0]}") if polymer_ids else {}
        resolutions = entry.get("rcsb_entry_info", {}).get("resolution_combined") or []
        resolution = min(resolutions) if resolutions else None
        nonpolymer_ids = entry.get("rcsb_entry_container_identifiers", {}).get(
            "non_polymer_entity_ids", []
        )
        accessions = polymer.get("rcsb_polymer_entity_container_identifiers", {}).get(
            "uniprot_ids", []
        )
        candidate = {
            "pdb_id": pdb_id,
            "title": title,
            "resolution_A": resolution,
            "uniprot_accessions": accessions,
            "mutation": polymer.get("rcsb_polymer_entity", {}).get("pdbx_mutation"),
            "mutation_count": polymer.get("entity_poly", {}).get("rcsb_mutation_count"),
            "sequence_length": polymer.get("entity_poly", {}).get("rcsb_sample_sequence_length"),
            "nonpolymer_entity_ids": nonpolymer_ids,
        }
        candidates.append(candidate)

    # Select the high-resolution Z902-A3 co-crystal from the direct JAK2 JH2
    # search results: JAK2 UniProt identity, JH2 title, Z902-A3 ligand, X-ray
    # resolution available. Resolve any tie using resolution, then PDB ID.
    eligible = [
        c for c in candidates
        if "z902-a3" in c["title"].lower()
        and "O60674" in (c["uniprot_accessions"] or [])
        and c["resolution_A"] is not None
        and "v617f" not in c["title"].lower()
    ]
    if not eligible:
        raise RuntimeError("Direct RCSB JAK2 JH2 search found no eligible Z902-A3 structure")
    selected = sorted(eligible, key=lambda c: (c["resolution_A"], c["pdb_id"]))[0]
    result = {
        "queried_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "search_api": SEARCH_API,
        "data_api": DATA_API,
        "query": payload,
        "http_status": response.status_code,
        "result_ids": ids,
        "jak2_jh2_entry_candidates": candidates,
        "selection_rule": "Among direct JAK2 JH2 full-text search hits, select the highest-resolution entry titled with JAK2 JH2 and Z902-A3, polymer UniProt O60674; ties sort by PDB ID.",
        "selected": selected,
        "selected_entry_metadata": request_json(f"{DATA_API}/entry/{selected['pdb_id']}"),
        "selected_polymer_metadata": request_json(
            f"{DATA_API}/polymer_entity/{selected['pdb_id']}/1"
        ),
    }
    return selected["pdb_id"], result


def write_structure_files(pdb_id: str, metadata: dict) -> tuple[Path, Path, list[float], dict]:
    structure_dir = OUT / "structure"
    structure_dir.mkdir(parents=True, exist_ok=True)
    cif_bytes = requests.get(f"https://files.rcsb.org/download/{pdb_id}.cif", timeout=120)
    cif_bytes.raise_for_status()
    cif_path = structure_dir / f"{pdb_id}.cif"
    cif_path.write_bytes(cif_bytes.content)
    structure = gemmi.read_structure(str(cif_path))
    model = structure[0]

    protein_chains = []
    ligand_candidates = []
    water_names = {"HOH", "WAT", "DOD"}
    amino = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
             "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}
    for chain in model:
        protein_residues = [res for res in chain if res.name.upper() in amino]
        if protein_residues:
            protein_chains.append((chain, protein_residues))
        for residue in chain:
            if residue.name.upper() in amino or residue.name.upper() in water_names:
                continue
            heavy = [a for a in residue if a.element.name not in {"H", "D"}]
            if len(heavy) >= 8:
                ligand_candidates.append((chain.name, residue, heavy))
    if not protein_chains or not ligand_candidates:
        raise RuntimeError(f"Could not identify a protein chain and co-crystal ligand in {pdb_id}")
    # The largest non-water non-polymer residue is the bound small molecule.
    ligand_candidates.sort(key=lambda row: (-len(row[2]), row[0], row[1].name))
    ligand_chain, ligand_residue, ligand_atoms = ligand_candidates[0]
    coords = [[a.pos.x, a.pos.y, a.pos.z] for a in ligand_atoms]
    mins = [min(x[i] for x in coords) for i in range(3)]
    maxs = [max(x[i] for x in coords) for i in range(3)]
    center = [(mins[i] + maxs[i]) / 2 for i in range(3)]
    box = {"center_A": center, "size_A": [22.0, 22.0, 22.0], "method": "co-crystal ligand bounding-box midpoint; 22 A each axis"}

    raw_pdb = structure_dir / f"{pdb_id}_chainA_raw.pdb"
    # Convert the deposited model to standard PDB records, retaining only
    # ATOM records from protein chain A. HETATM small molecules and waters
    # are consequently absent from the docking receptor.
    pdb_lines = structure.make_pdb_string().splitlines()
    protein_lines = [line for line in pdb_lines if line.startswith("ATOM  ") and line[21:22] == "A"]
    if not protein_lines:
        raise RuntimeError(f"No protein ATOM records on auth chain A in {pdb_id}")
    write_lf(raw_pdb, "\n".join(protein_lines + ["TER", "END"]) + "\n", encoding="ascii")
    # PDB2PQR's fixed-column parser rejects Gemmi's multiword CRYST1 space
    # group formatting; crystallographic metadata is not used for docking.
    pdb_lines = [line for line in raw_pdb.read_text(encoding="ascii").splitlines() if not line.startswith("CRYST1")]
    write_lf(raw_pdb, "\n".join(pdb_lines) + "\n", encoding="ascii")

    ligand_meta = {
        "chain": ligand_chain,
        "component_id": ligand_residue.name,
        "residue_number": str(ligand_residue.seqid),
        "heavy_atom_count": len(ligand_atoms),
        "atom_names": [a.name for a in ligand_atoms],
        "center_A": center,
        "bbox_min_A": mins,
        "bbox_max_A": maxs,
    }
    hashes = {
        "cif_sha256": hashlib.sha256(cif_bytes.content).hexdigest(),
        "raw_receptor_sha256": hashlib.sha256(raw_pdb.read_bytes()).hexdigest(),
    }
    return cif_path, raw_pdb, center, {"ligand": ligand_meta, "box": box, "hashes": hashes}


def prepare_receptor(raw_pdb: Path, pdb_id: str) -> tuple[Path, Path, list[str]]:
    receptor_dir = OUT / "receptor"
    receptor_dir.mkdir(parents=True, exist_ok=True)
    pqr = receptor_dir / f"{pdb_id}_chainA_pH7.4.pqr"
    pdb = receptor_dir / f"{pdb_id}_chainA_pH7.4.pdb"
    command = [
        "pdb2pqr", "--ff=AMBER", "--clean", "--keep-chain", "--drop-water",
        "--titration-state-method=propka", "--with-ph=7.4", "--pdb-output", str(pdb),
        str(raw_pdb), str(pqr),
    ]
    result = subprocess.run(command, text=True, capture_output=True)
    write_lf(receptor_dir / "pdb2pqr.log",
        "COMMAND: " + subprocess.list2cmdline(command) + "\n\nSTDOUT:\n" + result.stdout
        + "\nSTDERR:\n" + result.stderr
    )
    generated_log = receptor_dir / f"{pdb_id}_chainA_pH7.4.log"
    if generated_log.exists():
        write_lf(generated_log, generated_log.read_text(encoding="utf-8", errors="replace"))
    if result.returncode != 0 or not pdb.exists() or not pqr.exists():
        raise RuntimeError(f"PDB2PQR failed (exit {result.returncode}); see {receptor_dir / 'pdb2pqr.log'}")
    return pqr, pdb, command


def write_box(path: Path, center: list[float]):
    write_lf(path,
        f"center_x = {center[0]:.4f}\ncenter_y = {center[1]:.4f}\ncenter_z = {center[2]:.4f}\n"
        "size_x = 22.0\nsize_y = 22.0\nsize_z = 22.0\n",
    )


def copy_inputs() -> dict[str, Path]:
    input_dir = OUT / "inputs"
    input_dir.mkdir(parents=True, exist_ok=True)
    copied = {}
    for name, source in COMPOUNDS.items():
        if not source.exists():
            raise FileNotFoundError(source)
        target = input_dir / f"{name}.sdf"
        shutil.copy2(source, target)
        copied[name] = target
    return copied


def dock_one(compound: str, target: str, receptor: Path, ligand: Path, box: Path) -> dict:
    output_dir = OUT / "runs" / target
    output_dir.mkdir(parents=True, exist_ok=True)
    out_sdf = output_dir / f"{compound}.sdf"
    log_path = output_dir / f"{compound}.log"
    repo_in_container = "/work"
    def mounted(path: Path) -> str:
        return repo_in_container + "/" + path.resolve().relative_to(ROOT).as_posix()
    command = [
        "docker", "run", "--rm", "--gpus", "all", "--cpus", str(CPU),
        "--mount", f"type=bind,source={ROOT},target=/work", "--workdir", "/work",
        IMAGE, "gnina", "--receptor", mounted(receptor), "--ligand", mounted(ligand),
        "--config", mounted(box), "--seed", str(SEED), "--num_modes", str(NUM_MODES),
        "--cpu", str(CPU), "--exhaustiveness", str(EXHAUSTIVENESS), "--scoring", "vina",
        "--cnn_scoring", "rescore", "--pose_sort_order", "CNNscore", "--out", mounted(out_sdf),
        "--log", mounted(log_path),
    ]
    result = subprocess.run(command, text=True, capture_output=True)
    execution_record = (
        "COMMAND: " + subprocess.list2cmdline(command) + "\n"
        + f"EXIT_CODE: {result.returncode}\nGNINA_LOG: {log_path.relative_to(EXT).as_posix()}\n"
    )
    if result.returncode != 0:
        execution_record += "STDOUT:\n" + result.stdout.replace("\r\n", "\n")
        execution_record += "\nSTDERR:\n" + result.stderr.replace("\r\n", "\n")
    write_lf(output_dir / f"{compound}.docker.txt", execution_record)
    if log_path.exists():
        write_lf(log_path, log_path.read_text(encoding="utf-8", errors="replace"))
    if result.returncode != 0 or not out_sdf.exists():
        raise RuntimeError(f"GNINA failed for {target}/{compound} (exit {result.returncode})")
    supplier = Chem.SDMolSupplier(str(out_sdf), removeHs=False)
    poses = [mol for mol in supplier if mol is not None]
    if not poses:
        raise RuntimeError(f"No GNINA pose records for {target}/{compound}")
    def val(m, key):
        return float(m.GetProp(key)) if m.HasProp(key) else math.nan
    best = max(poses, key=lambda m: val(m, "CNNscore"))
    return {
        "candidate": compound,
        "target": target,
        "pose_records": len(poses),
        "selected_pose_sort": "maximum CNNscore among returned modes",
        "minimizedAffinity_kcal_mol": val(best, "minimizedAffinity"),
        "CNNscore": val(best, "CNNscore"),
        "CNNaffinity_pK": val(best, "CNNaffinity"),
        "CNN_VS": val(best, "CNN_VS"),
        "output_sdf": out_sdf.relative_to(EXT).as_posix(),
        "log": log_path.relative_to(EXT).as_posix(),
        "command": command,
        "exit_code": result.returncode,
    }


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    pdb_id, search_metadata = rcsb_search_and_select()
    write_lf(OUT / "rcsb_jak2_jh2_search.json", json.dumps(search_metadata, indent=2, ensure_ascii=False))
    cif_path, raw_pdb, jak2_center, structure_details = write_structure_files(pdb_id, search_metadata)
    receptor_pqr, receptor_pdb, prep_command = prepare_receptor(raw_pdb, pdb_id)
    jak2_box = OUT / "box_jak2_jh2.txt"
    write_box(jak2_box, jak2_center)
    tyk2_box = OUT / "box_8s9a_jh2.txt"
    shutil.copy2(ROOT / "experiment/redocking/gnina_box.txt", tyk2_box)
    inputs = copy_inputs()
    receptor_8s9a = ROOT / "experiment/receptor/8S9A_A_receptor_h_std.pdb"
    image_inspect = subprocess.run(
        ["docker", "image", "inspect", IMAGE, "--format", "{{.Id}}"],
        text=True, capture_output=True, check=True,
    ).stdout.strip()
    run_records = []
    for target, receptor, box in [
        ("8S9A_TYK2_JH2", receptor_8s9a, tyk2_box),
        (f"{pdb_id}_JAK2_JH2", receptor_pdb, jak2_box),
    ]:
        for compound, ligand in inputs.items():
            run_records.append(dock_one(compound, target, receptor, ligand, box))

    by_target = {}
    for row in run_records:
        by_target.setdefault(row["target"], {})[row["candidate"]] = row
    compared = []
    for compound in COMPOUNDS:
        tyk = by_target["8S9A_TYK2_JH2"][compound]
        jak = by_target[f"{pdb_id}_JAK2_JH2"][compound]
        compared.append({
            "candidate": compound,
            "8S9A_minimizedAffinity_kcal_mol": tyk["minimizedAffinity_kcal_mol"],
            f"{pdb_id}_minimizedAffinity_kcal_mol": jak["minimizedAffinity_kcal_mol"],
            "delta_minimizedAffinity_JAK2_minus_TYK2": jak["minimizedAffinity_kcal_mol"] - tyk["minimizedAffinity_kcal_mol"],
            "8S9A_CNNscore": tyk["CNNscore"],
            f"{pdb_id}_CNNscore": jak["CNNscore"],
            "delta_CNNscore_JAK2_minus_TYK2": jak["CNNscore"] - tyk["CNNscore"],
            "8S9A_CNNaffinity_pK": tyk["CNNaffinity_pK"],
            f"{pdb_id}_CNNaffinity_pK": jak["CNNaffinity_pK"],
            "delta_CNNaffinity_pK_JAK2_minus_TYK2": jak["CNNaffinity_pK"] - tyk["CNNaffinity_pK"],
        })
    csv_path = OUT / "jak2_crossdock_scores.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(compared[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(compared)

    manifest = {
        "created_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "status": "complete",
        "software": {
            "GNINA": "1.3.3",
            "Docker_image": IMAGE,
            "Docker_image_id": image_inspect,
            "PDB2PQR": subprocess.run(["pdb2pqr", "--version"], text=True, capture_output=True).stdout.strip(),
        },
        "settings": {
            "scoring": "vina",
            "cnn_scoring": "rescore",
            "pose_sort_order": "CNNscore",
            "exhaustiveness": EXHAUSTIVENESS,
            "num_modes": NUM_MODES,
            "seed": SEED,
            "cpu": CPU,
            "box_size_A": [22.0, 22.0, 22.0],
        },
        "selected_structure": search_metadata["selected"],
        "structure_details": structure_details,
        "files": {
            "cif": cif_path.relative_to(EXT).as_posix(),
            "raw_chainA_receptor": raw_pdb.relative_to(EXT).as_posix(),
            "prepared_receptor_pqr": receptor_pqr.relative_to(EXT).as_posix(),
            "prepared_receptor_pdb": receptor_pdb.relative_to(EXT).as_posix(),
            "pdb2pqr_command": prep_command,
            "scores_csv": csv_path.relative_to(EXT).as_posix(),
        },
        "runs": run_records,
        "interpretation_limitations": [
            "Selected JAK2 JH2 structure carries engineered W659A, W777A, and F794H substitutions as recorded by RCSB; scores are structure-specific computational comparisons, not experimental selectivity measurements.",
            "The 8S9A and JAK2 pockets are centered on their own co-crystallized ligands; scores are not a calibrated cross-target free-energy scale.",
        ],
    }
    write_lf(OUT / "jak2_crossdock_run.json", json.dumps(manifest, indent=2, ensure_ascii=False))
    print(json.dumps({"selected": manifest["selected_structure"], "runs": len(run_records), "scores": compared}, indent=2))


if __name__ == "__main__":
    main()
