"""Bounded, resumable exact-parent/connectivity novelty check against all ChEMBL 37.

Reuse normalized model_smiles for the 2,501,912 Ro5 representatives, then process
every remaining original source row (including duplicate aliases and non-Ro5
structures) from the full screening audit. This is a database absence check,
not patent/literature novelty. Query keys stay in memory; the library does not.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiment/activity_model"))
from model_features import normalize, no_isotope_stereo

_QUERY_EXACT: set[str] = set()
_QUERY_CONNECTIVITY: set[str] = set()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def atomic_json(path: Path, data: dict) -> None:
    temp = path.with_suffix(path.suffix + ".tmp")
    with temp.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(data, handle, ensure_ascii=False, indent=2, allow_nan=False)
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(temp, path)


def parent_keys(smiles: str, pre_normalized: bool = False) -> tuple[str, str, str]:
    """Same parent/neutralization rule as frozen MLP; charge-preserving fallback.

    Connectivity additionally removes stereo AND isotope labels, exactly as
    model_features.no_isotope_stereo, to avoid claiming these variants as new.
    No tautomer enumeration/canonicalization beyond the existing normalizer.
    """
    status = "cached_parent" if pre_normalized else "normalized_parent"
    if pre_normalized:
        parent = str(smiles)
        if Chem.MolFromSmiles(parent) is None:
            raise ValueError("cached model_smiles is invalid")
    else:
        mol = Chem.MolFromSmiles(str(smiles))
        if mol is None or mol.GetNumHeavyAtoms() == 0:
            raise ValueError("invalid original SMILES or no heavy atoms")
        try:
            parent = normalize(mol)
        except Exception:
            mol = rdMolStandardize.FragmentParent(mol, skipStandardize=True)
            Chem.SanitizeMol(mol)
            parent = Chem.MolToSmiles(mol, isomericSmiles=True)
            status = "charge_preserved_parent"
    return parent, no_isotope_stereo(parent), status


def _init_worker(exact: set[str], connectivity: set[str]) -> None:
    global _QUERY_EXACT, _QUERY_CONNECTIVITY
    _QUERY_EXACT = exact
    _QUERY_CONNECTIVITY = connectivity
    RDLogger.DisableLog("rdApp.*")


def _scan_block(payload: tuple[list[tuple], bool]) -> dict:
    records, pre_normalized = payload
    matches: dict[str, dict] = {}
    errors = []
    status_counts: dict[str, int] = {}
    for rownum, cid, smiles in records:
        try:
            exact, connectivity, status = parent_keys(smiles, pre_normalized)
            status_counts[status] = status_counts.get(status, 0) + 1
            for kind, key, wanted in (
                ("exact", exact, _QUERY_EXACT),
                ("connectivity", connectivity, _QUERY_CONNECTIVITY),
            ):
                if key in wanted:
                    record = matches.setdefault(kind + "\t" + key, {"count": 0, "ids": []})
                    record["count"] += 1
                    if len(record["ids"]) < 10:
                        record["ids"].append(cid)
        except Exception as exc:
            errors.append({"source_row_number": rownum, "chembl_id": cid,
                           "smiles": smiles, "error": type(exc).__name__ + ": " + str(exc),
                           "cached_parent_error": pre_normalized,
                           "original_structure_parseable": Chem.MolFromSmiles(str(smiles)) is not None})
    return {"rows": len(records), "matches": matches, "errors": errors,
            "normalization_status_counts": status_counts}


def _merge(parts: list[dict]) -> dict:
    merged = {"rows": 0, "matches": {}, "errors": [], "normalization_status_counts": {}}
    for part in parts:
        merged["rows"] += part["rows"]
        merged["errors"].extend(part["errors"])
        for status, count in part["normalization_status_counts"].items():
            merged["normalization_status_counts"][status] = (
                merged["normalization_status_counts"].get(status, 0) + count)
        for key, record in part["matches"].items():
            target = merged["matches"].setdefault(key, {"count": 0, "ids": []})
            target["count"] += record["count"]
            target["ids"] = list(dict.fromkeys(target["ids"] + record["ids"]))[:10]
    return merged


def annotate(frame: pd.DataFrame, *, root: Path = ROOT, output_dir: Path | None = None,
             workers: int = 8, batch_size: int = 25000,
             expected_rows: int = 2897819, expected_ro5_rows: int = 2501912,
             ro5_path: Path | None = None, audit_path: Path | None = None,
             stop_after_batches: int | None = None) -> tuple[pd.DataFrame, dict]:
    """Return annotated input + audit; checkpoints are tied to input/library hashes.

    Call under an ``if __name__ == '__main__'`` guard on Windows. Set workers=1
    for in-process tests. ``stop_after_batches`` deliberately raises after an
    atomic checkpoint, allowing a small fixture to verify resume behavior.
    """
    root = Path(root).resolve()
    output_dir = Path(output_dir or root / "experiment/reinvent4_expansion/novelty").resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    parts_dir = output_dir / "parts"
    parts_dir.mkdir(exist_ok=True)
    ro5_path = Path(ro5_path or root / "experiment/activity_model/full_ro5_screen/ro5_activity_scores.parquet")
    audit_path = Path(audit_path or root / "experiment/screen_full/audit_full.csv")
    if workers < 1 or batch_size < 1:
        raise ValueError("workers and batch_size must be positive")
    if not {"generated_id", "smiles"}.issubset(frame.columns):
        raise ValueError("input must contain generated_id and smiles")
    if frame.generated_id.isna().any() or frame.generated_id.duplicated().any():
        raise ValueError("generated_id must be unique and non-null")
    RDLogger.DisableLog("rdApp.*")
    query = frame.copy()
    keys, query_errors = [], []
    for row in query.itertuples(index=False):
        try:
            exact, connectivity, _ = parent_keys(row.smiles)
            keys.append((exact, connectivity))
            query_errors.append("")
        except Exception as exc:
            keys.append(("", ""))
            query_errors.append(type(exc).__name__ + ": " + str(exc))
    query["novelty_parent_smiles"] = [x[0] for x in keys]
    query["novelty_connectivity_smiles"] = [x[1] for x in keys]
    query["novelty_key_error"] = query_errors
    exact_keys, connectivity_keys = ({x[0] for x in keys if x[0]}, {x[1] for x in keys if x[1]})
    query_bytes = query[["generated_id", "smiles"]].to_json(orient="records").encode("utf-8")
    print("NOVELTY fingerprinting source files", flush=True)
    signature = {
        "query_sha256": hashlib.sha256(query_bytes).hexdigest(),
        "ro5_sha256": sha256(ro5_path), "audit_sha256": sha256(audit_path),
        "code_sha256": sha256(Path(__file__)),
        "normalizer_sha256": sha256(ROOT / "experiment/activity_model/model_features.py"),
        "rdkit": rdBase.rdkitVersion, "expected_rows": expected_rows,
        "expected_ro5_rows": expected_ro5_rows, "batch_size": batch_size,
        "connectivity_rule": "existing no_isotope_stereo: erase stereo/isotopes, canonical SMILES",
    }
    # Production source linkage: the cached parent library must derive from this
    # exact audit, whose manifest links to the complete original ChEMBL archive.
    if ro5_path == root / "experiment/activity_model/full_ro5_screen/ro5_activity_scores.parquet":
        prior_checkpoint = json.loads((ro5_path.parent / "checkpoint.json").read_text(encoding="utf-8"))
        if prior_checkpoint["signature"]["source_sha256"] != signature["audit_sha256"]:
            raise RuntimeError("Ro5 cached parents were computed from a different audit")
        manifest = json.loads((audit_path.parent / "manifest.json").read_text(encoding="utf-8"))
        if manifest["total_rows"] != expected_rows:
            raise RuntimeError("full audit manifest has unexpected input row count")
        signature["chembl37_archive_sha256_in_source_manifest"] = manifest["input_sha256"]
    state_path = output_dir / "checkpoint.json"
    if state_path.exists():
        state = json.loads(state_path.read_text(encoding="utf-8"))
        if state["signature"] != signature:
            raise RuntimeError("Novelty inputs/code changed; use a separate output directory")
    else:
        state = {"signature": signature, "started_utc": datetime.now(timezone.utc).isoformat(),
                 "ro5_batches": 0, "ro5_rows": 0, "audit_byte_offset": 0,
                 "audit_rows_read": 0, "remaining_rows_checked": 0, "parts": [], "complete": False}
        atomic_json(state_path, state)
    for part in state["parts"]:
        if sha256(parts_dir / part["file"]) != part["sha256"]:
            raise RuntimeError("Novelty checkpoint part hash mismatch: " + part["file"])

    # A ~2.8-MiB boolean coverage bitmap, not a library of molecular features.
    covered = np.zeros(expected_rows + 1, dtype=np.bool_)
    source = pq.ParquetFile(ro5_path)
    if source.metadata.num_rows != expected_ro5_rows:
        raise RuntimeError("Wrong cached Ro5 row count")
    for batch in source.iter_batches(batch_size=batch_size, columns=["source_row_number"]):
        positions = batch.column(0).to_numpy().astype(np.int64)
        if len(positions) != len(np.unique(positions)) or np.any(positions < 1) or np.any(positions > expected_rows):
            raise RuntimeError("Invalid/duplicated cached source row number")
        if covered[positions].any():
            raise RuntimeError("Cached source row occurs in multiple batches")
        covered[positions] = True
    if int(covered.sum()) != expected_ro5_rows:
        raise RuntimeError("Cached source bitmap coverage mismatch")

    pool = None
    run_batches = 0
    start = time.perf_counter()
    try:
        if workers > 1 and not state["complete"]:
            pool = ProcessPoolExecutor(max_workers=workers, initializer=_init_worker,
                                       initargs=(exact_keys, connectivity_keys))
        else:
            _init_worker(exact_keys, connectivity_keys)

        def process(records: list[tuple], pre_normalized: bool, updates: dict) -> None:
            nonlocal run_batches
            payloads = [(records[i:i+256], pre_normalized) for i in range(0, len(records), 256)]
            results = list(pool.map(_scan_block, payloads)) if pool else [_scan_block(p) for p in payloads]
            merged = _merge(results)
            name = f"part-{len(state['parts']):06d}.json"
            part_path = parts_dir / name
            atomic_json(part_path, merged)
            state["parts"].append({"file": name, "sha256": sha256(part_path), "rows": len(records)})
            state.update(updates)
            state["updated_utc"] = datetime.now(timezone.utc).isoformat()
            atomic_json(state_path, state)
            run_batches += 1
            print("NOVELTY", json.dumps({"ro5_rows": state["ro5_rows"],
                  "remaining_rows": state["remaining_rows_checked"],
                  "audit_rows_read": state["audit_rows_read"],
                  "seconds_this_run": round(time.perf_counter()-start, 2)}), flush=True)
            if stop_after_batches is not None and run_batches >= stop_after_batches:
                raise RuntimeError("Requested checkpoint stop_after_batches reached")

        if not state["complete"]:
            for number, batch in enumerate(source.iter_batches(
                    batch_size=batch_size, columns=["source_row_number", "chembl_id", "model_smiles"])):
                if number < state["ro5_batches"]:
                    continue
                values = batch.to_pydict()
                records = list(zip(values["source_row_number"], values["chembl_id"], values["model_smiles"]))
                process(records, True, {"ro5_batches": number+1, "ro5_rows": state["ro5_rows"]+len(records)})
            with audit_path.open("rb") as handle:
                header = next(csv.reader([handle.readline().decode("utf-8-sig")]))
                positions = {name: header.index(name) for name in ["row_number", "id", "smiles"]}
                if state["audit_byte_offset"]:
                    handle.seek(state["audit_byte_offset"])
                seen = state["audit_rows_read"]
                while True:
                    records = []
                    while len(records) < batch_size:
                        line = handle.readline()
                        if not line:
                            break
                        row = next(csv.reader([line.decode("utf-8")]))
                        rownum = int(row[positions["row_number"]])
                        seen += 1
                        if rownum != seen or rownum > expected_rows:
                            raise RuntimeError("Full audit source rows are not complete sequential input order")
                        if not covered[rownum]:
                            records.append((rownum, row[positions["id"]], row[positions["smiles"]]))
                    if records:
                        process(records, False, {"audit_byte_offset": handle.tell(), "audit_rows_read": seen,
                                "remaining_rows_checked": state["remaining_rows_checked"]+len(records)})
                    else:
                        state.update(audit_byte_offset=handle.tell(), audit_rows_read=seen)
                        atomic_json(state_path, state)
                        break
            if state["audit_rows_read"] != expected_rows:
                raise RuntimeError("Full ChEMBL coverage row count mismatch")
            if state["ro5_rows"] + state["remaining_rows_checked"] != expected_rows:
                raise RuntimeError("ChEMBL cached + remaining rows do not equal all input rows")
            state["complete"] = True
            state["completed_utc"] = datetime.now(timezone.utc).isoformat()
            atomic_json(state_path, state)
    finally:
        if pool:
            pool.shutdown(wait=True, cancel_futures=True)

    merged = _merge([json.loads((parts_dir / p["file"]).read_text(encoding="utf-8")) for p in state["parts"]])
    exact_counts, conn_counts, examples = [], [], []
    for exact, connectivity in keys:
        exact_hit = merged["matches"].get("exact\t" + exact, {"count": 0, "ids": []})
        conn_hit = merged["matches"].get("connectivity\t" + connectivity, {"count": 0, "ids": []})
        exact_counts.append(exact_hit["count"])
        conn_counts.append(conn_hit["count"])
        examples.append(json.dumps(list(dict.fromkeys(exact_hit["ids"]+conn_hit["ids"]))[:10]))
    query["chembl37_exact_parent_match_count"] = exact_counts
    query["chembl37_connectivity_match_count"] = conn_counts
    query["chembl37_exact_parent_match"] = np.array(exact_counts) > 0
    query["chembl37_connectivity_match"] = np.array(conn_counts) > 0
    query["chembl37_match_ids_sample"] = examples
    query["chembl37_novel_structure"] = ((np.array(exact_counts) == 0) & (np.array(conn_counts) == 0)
                                         & (np.array(query_errors) == ""))
    temp = output_dir / "annotated.parquet.tmp"
    query.to_parquet(temp, index=False)
    os.replace(temp, output_dir / "annotated.parquet")
    # Failures are retained; invalid source rows are not silently counted as
    # chemically compared. Production should have only the known15 parse failures.
    error_frame = pd.DataFrame(merged["errors"], columns=["source_row_number", "chembl_id", "smiles", "error",
                                                        "cached_parent_error", "original_structure_parseable"])
    error_frame.to_parquet(output_dir / "source_structure_errors.parquet", index=False)
    audit = {
        "complete": state["complete"], "all_source_rows_covered": merged["rows"] == expected_rows,
        "source_rows": merged["rows"], "cached_normalized_rows": expected_ro5_rows,
        "remaining_original_rows": state["remaining_rows_checked"],
        "source_structure_error_count": len(merged["errors"]),
        "unresolved_valid_source_errors": sum(e["cached_parent_error"] or e["original_structure_parseable"]
                                               for e in merged["errors"]),
        "normalization_status_counts": merged["normalization_status_counts"],
        "generated_rows": len(query), "generated_invalid_keys": sum(bool(x) for x in query_errors),
        "exact_parent_matches": int(query.chembl37_exact_parent_match.sum()),
        "connectivity_matches": int(query.chembl37_connectivity_match.sum()),
        "novel_structures": int(query.chembl37_novel_structure.sum()),
        "matching_method": "exact canonical parent and stereo/isotope-free parent connectivity; either match excludes",
        "not_assessed": "tautomer-equivalence beyond existing normalization; patent/literature novelty; synthesis feasibility",
        "checkpoint": str(state_path), "signature": signature,
        "completed_utc": datetime.now(timezone.utc).isoformat(),
    }
    atomic_json(output_dir / "audit.json", audit)
    if audit["unresolved_valid_source_errors"]:
        raise RuntimeError("Valid/cached source structures could not be compared; novelty cannot be accepted")
    return query, audit


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=ROOT / "experiment/reinvent4_expansion/novelty")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--batch-size", type=int, default=25000)
    args = parser.parse_args()
    frame = pd.read_parquet(args.input)
    _, audit = annotate(frame, output_dir=args.out, workers=args.workers, batch_size=args.batch_size)
    print(json.dumps(audit, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
