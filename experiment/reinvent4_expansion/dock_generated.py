"""Resume GNINA docking of generated molecules using the validated original setup.

This adapter imports the existing preparation and job helpers without editing
them. Only their output directory and dedicated container name are redirected.
Run with the same RDKit environment as experiment/docking_full. No new model is
trained and no generated candidate is confirmed by this script.
"""
from __future__ import annotations

import argparse
import contextlib
import datetime
import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import threading
import time
import traceback


MODE = {"name": "rescore_e16", "cnn": "rescore", "exhaustiveness": 16}
SHARD_SIZE = 100
OWNER = "experiment/reinvent4_expansion"
CONTAINER = "tyk2-reinvent4-expansion-20261206"
METRIC_COLUMNS = ["generated_id", "dock_id", "pose_rank", "rank", "affinity",
                  "CNNscore", "CNNaffinity", "pose_file", "sdf_record_index",
                  "original_pose_file", "original_record_index"]


def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def write(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    for attempt in range(20):
        try:
            temporary.write_text(json.dumps(data, ensure_ascii=False, indent=2,
                                            allow_nan=False), encoding="utf-8")
            os.replace(temporary, path)
            return
        except OSError:
            if attempt == 19:
                raise
            time.sleep(min(0.1 * (attempt + 1), 1))


def parquet(frame, path):
    path = Path(path)
    temporary = path.with_name(path.name + ".tmp.parquet")
    frame.to_parquet(temporary, index=False, compression="zstd")
    os.replace(temporary, path)


def module_from_path(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def load_original_helpers(root, base, container):
    """Temporarily bind legacy `common` while importing otherwise isolated modules."""
    original = root / "experiment/docking_full"
    common = module_from_path("_reinvent_original_docking_common", original / "common.py")
    previous = sys.modules.get("common")
    sys.modules["common"] = common
    try:
        prepare = module_from_path("_reinvent_original_prepare", original / "prepare_ligands.py")
        dock = module_from_path("_reinvent_original_dock", original / "dock_tools.py")
    finally:
        if previous is None:
            sys.modules.pop("common", None)
        else:
            sys.modules["common"] = previous
    for module in [prepare, dock]:
        module.BASE = base
        module.CONTAINER = container
        module.write = write
    dock.input_elements.cache_clear()
    return common, prepare, dock


def ensure_container(common, base, container):
    """A separate persistent container; never starts or alters the old docking job."""
    workspace_hash = hashlib.sha256(str(common.EXP.resolve()).encode("utf-8")).hexdigest()
    image = json.loads(subprocess.check_output(
        ["docker", "image", "inspect", common.IMAGE], text=True))[0]
    if image["Id"] != common.IMAGE_ID:
        raise RuntimeError("GNINA image differs from the original validated immutable image")
    probe = subprocess.run(["docker", "container", "inspect", container],
                           capture_output=True, text=True)
    if probe.returncode == 0:
        obj = json.loads(probe.stdout)[0]
        labels = obj["Config"].get("Labels", {})
        if (labels.get("tyk2_docking_owner") != OWNER
                or labels.get("tyk2_expansion_workspace_sha256") != workspace_hash
                or obj["Image"] != common.IMAGE_ID):
            raise RuntimeError("Existing named container is not owned by this generated run")
        mounts = [m for m in obj.get("Mounts", []) if m.get("Destination") == "/work"]
        if len(mounts) != 1:
            raise RuntimeError("Dedicated container has an unexpected bind mount")
        if not obj["State"]["Running"]:
            subprocess.run(["docker", "start", container], check=True, capture_output=True)
        return
    started = time.perf_counter()
    command = ["docker", "run", "-d", "--name", container, "--gpus", "all",
               "--cpus", str(common.CPU), "--memory", "12g", "--label",
               f"tyk2_docking_owner={OWNER}", "--label",
               f"tyk2_expansion_workspace_sha256={workspace_hash}", "--mount",
               f"type=bind,source={common.EXP},target=/work", common.IMAGE, "sleep", "infinity"]
    ident = subprocess.check_output(command, text=True).strip()
    subprocess.run(["docker", "exec", container, "true"], check=True)
    write(base / "container_start.json", dict(container=container, id=ident,
          image_id=common.IMAGE_ID, command=command, started_utc=utc(),
          creation_seconds=time.perf_counter() - started))


def lock_run(base):
    import msvcrt
    handle = (base / "run.lock").open("a+b")
    handle.seek(0)
    if not handle.read(1):
        handle.write(b"0")
        handle.flush()
    handle.seek(0)
    try:
        msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
    except OSError:
        handle.close()
        raise RuntimeError("A docking worker already holds this run's checkpoint lock")
    return handle


def observe(base, stop):
    while not stop.wait(10):
        try:
            state = read(base / "checkpoint.json")
            active = read(base / "active_job.json") if (base / "active_job.json").exists() else {}
            heartbeat = {}
            if active.get("folder"):
                hb = base / active["folder"] / "heartbeat.json"
                if hb.exists():
                    heartbeat = read(hb)
            write(base / "progress.json", dict(status="docking", updated_utc=utc(),
                  completed_units=state["completed_units"], total_units=state["total_units"],
                  completed_shards=len(state["shards"]), total_shards=state["total_shards"],
                  active_job=active.get("folder"),
                  current_job_names_seen=heartbeat.get("output_ligand_names_seen", 0),
                  current_job_seconds=heartbeat.get("elapsed_seconds")))
        except Exception as exc:
            # Observability must not interrupt a healthy GNINA process.
            with contextlib.suppress(Exception):
                write(base / "observer_warning.json", dict(reason=str(exc), updated_utc=utc()))


def error_tail(folder):
    path = folder / "console.log"
    if not path.exists():
        return "No GNINA console log"
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    flagged = [line for line in lines if any(x in line.lower() for x in
               ["error", "exception", "unsupported", "failed", "cannot", "memory"])]
    return "\n".join((flagged or lines[-12:])[-12:])[-2500:]


def write_gzip_records(path, blocks):
    """Deterministic gzip of original validated GNINA record text; no coordinate rewrite."""
    temporary = path.with_name(path.name + ".tmp")
    digest = hashlib.sha256()
    with temporary.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as zipped:
            for block in blocks:
                value = block.encode("utf-8")
                zipped.write(value)
                digest.update(value)
    recovered = hashlib.sha256()
    with gzip.open(temporary, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            recovered.update(block)
    if recovered.digest() != digest.digest():
        raise RuntimeError("SDF gzip roundtrip mismatch")
    os.replace(temporary, path)
    return digest.hexdigest()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--input", type=Path, help="Defaults to expansion/docking_input.parquet")
    parser.add_argument("--limit", type=int, help="Isolated docking_smoke_N run, never production checkpoint")
    parser.add_argument("--prepare-only", action="store_true", help="Prepare/checkpoint 3D without touching Docker")
    args = parser.parse_args(argv)
    root = args.root.resolve()
    expansion = root / "experiment/reinvent4_expansion"
    base = expansion / (f"docking_smoke_{args.limit:04d}" if args.limit is not None else "docking")
    base.mkdir(parents=True, exist_ok=True)
    container = CONTAINER + (f"-smoke-{args.limit}" if args.limit else "")
    input_path = (args.input or expansion / "docking_input.parquet").resolve()
    lock = lock_run(base)
    stop = threading.Event()
    thread = None
    try:
        import pandas as pd
        from rdkit import rdBase

        common, prepare, dock = load_original_helpers(root, base, container)
        frame = pd.read_parquet(input_path)
        if not {"generated_id", "smiles"}.issubset(frame.columns):
            raise ValueError("Input must contain generated_id and standardized parent smiles")
        if args.limit is not None:
            if args.limit < 1:
                raise ValueError("--limit must be positive")
            frame = frame.head(args.limit).copy()
        if not 1 <= len(frame) <= 1000:
            raise ValueError("Expected one to 1,000 selected generated molecules")
        if frame.generated_id.isna().any() or not frame.generated_id.is_unique:
            raise ValueError("Generated IDs must be nonmissing and unique")
        if any(not isinstance(i, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,120}", i)
               for i in frame.generated_id):
            raise ValueError("Generated IDs must be safe alphanumeric filenames")
        if frame.smiles.isna().any() or not frame.smiles.is_unique:
            raise ValueError("Input standardized parent SMILES must be nonmissing and unique")
        original_manifest = read(root / "experiment/docking_full/input_manifest.json")
        if rdBase.rdkitVersion != original_manifest["RDKit"]:
            raise RuntimeError(f"Use original RDKit {original_manifest['RDKit']}, found {rdBase.rdkitVersion}")
        for key, value in original_manifest["sources"].items():
            if key.replace("\\", "/").startswith("receptor/"):
                if sha(root / "experiment" / key) != value:
                    raise RuntimeError(f"Original validated receptor/box changed: {key}")
        box = read(common.BOX)
        if box["size"] != [22.0, 22.0, 22.0]:
            raise RuntimeError("Original docking box is no longer 22 Angstrom per axis")
        for folder in ["inputs", "preparation", "shards"]:
            (base / folder).mkdir(exist_ok=True)
        # Copy the exact original text configuration, avoiding float reformatting.
        original_box = root / "experiment/docking_full/inputs/gnina_box.txt"
        text_box = {}
        for line in original_box.read_text(encoding="utf-8-sig").splitlines():
            line = line.split("#", 1)[0].strip()
            if "=" in line:
                key, value = line.split("=", 1)
                text_box[key.strip()] = float(value.strip())
        for kind in ["center", "size"]:
            for axis, value in zip("xyz", box[kind]):
                if abs(text_box[f"{kind}_{axis}"] - value) > 1e-8:
                    raise RuntimeError("Original GNINA text configuration differs from docking_box.json")
        local_box = base / "inputs/gnina_box.txt"
        if local_box.exists() and sha(local_box) != sha(original_box):
            raise RuntimeError("Local docking box differs from original configuration")
        if not local_box.exists():
            shutil.copyfile(original_box, local_box)
        helper_files = ["common.py", "prepare_ligands.py", "dock_tools.py", "container_job.py"]
        signature = dict(input_sha256=sha(input_path), input_IDs=frame.generated_id.tolist(),
            receptor_sha256=sha(common.RECEPTOR), box_sha256=sha(common.BOX),
            gnina_box_sha256=sha(local_box), RDKit=rdBase.rdkitVersion,
            image=common.IMAGE, image_id=common.IMAGE_ID, mode=MODE,
            seed=common.SEED, CPU=common.CPU, num_modes=9, shard_size=SHARD_SIZE,
            code_sha256={name: sha(root / "experiment/docking_full" / name) for name in helper_files},
            adapter_sha256=sha(Path(__file__)))
        manifest_path = base / "input_manifest.json"
        if manifest_path.exists():
            if read(manifest_path)["signature"] != signature:
                raise RuntimeError("Inputs, settings, or code changed; refusing incompatible resume")
        else:
            write(manifest_path, dict(created_utc=utc(), signature=signature,
                input_path=str(input_path.relative_to(root)), input_count=len(frame),
                box=box, preparation="Original prepare_ligands.prepare_one, unchanged 3D algorithm",
                generated_ID_note="dock_id is generated_id; representative_chembl_id is blank (not a ChEMBL molecule)",
                candidate_status="exploratory_not_confirmed"))
        state_path = base / "checkpoint.json"
        if state_path.exists():
            state = read(state_path)
            if state["signature"] != signature:
                raise RuntimeError("Checkpoint signature mismatch")
        else:
            state = dict(signature=signature, total_units=len(frame),
                         total_shards=(len(frame) + SHARD_SIZE - 1) // SHARD_SIZE,
                         completed_units=0, shards=[], complete=False, started_utc=utc())
            write(state_path, state)
        prepared = []
        for index, row in enumerate(frame.itertuples(index=False), 1):
            # Blank legacy ChEMBL field explicitly avoids inventing a ChEMBL ID.
            audit = prepare.prepare_one(dict(dock_id=row.generated_id,
                        model_smiles=row.smiles, chembl_id=""))
            prepared.append({**audit, "generated_id": row.generated_id})
            if index % 25 == 0 or index == len(frame):
                write(base / "progress.json", dict(status="preparing", completed=index,
                      total=len(frame), updated_utc=utc()))
                print(f"PREPARED {index}/{len(frame)}", flush=True)
        parquet(pd.DataFrame([{k: v for k, v in r.items() if k != "attempts"}
                              for r in prepared]), base / "preparation_results.parquet")
        preparation = {r["generated_id"]: r for r in prepared}
        if args.prepare_only:
            write(base / "progress.json", dict(status="prepared_only", total_units=len(frame),
                  prepared=sum(r["status"] == "ok" for r in prepared), updated_utc=utc()))
            return
        ensure_container(common, base, container)
        thread = threading.Thread(target=observe, args=(base, stop), daemon=True)
        thread.start()
        for shard_no in range(state["total_shards"]):
            folder = base / "shards" / f"shard-{shard_no:04d}"
            folder.mkdir(exist_ok=True)
            if shard_no < len(state["shards"]):
                for name, value in state["shards"][shard_no]["files"].items():
                    if sha(folder / name) != value:
                        raise RuntimeError(f"Completed shard changed: {folder / name}")
                continue
            group = frame.iloc[shard_no * SHARD_SIZE:(shard_no + 1) * SHARD_SIZE]
            outcomes, poses, history = {}, {}, []
            started = time.perf_counter()

            def failure(ident, stage, error, source):
                return dict(generated_id=ident, dock_id=ident, status="failed",
                            failure_stage=stage, error=error, num_poses=0, source=source,
                            affinity=None, CNNscore=None, CNNaffinity=None)

            for ident in group.generated_id:
                item = preparation[ident]
                if item["status"] != "ok":
                    outcomes[ident] = failure(ident, "preparation", item["error"], "preparation")

            def process(ids, label):
                if not ids:
                    return
                job = folder / label
                job.mkdir(exist_ok=True)
                ligand = job / "input.sdf"
                if not ligand.exists():
                    with ligand.open("wb") as output:
                        for ident in ids:
                            output.write((base / "inputs" / f"{ident}.sdf").read_bytes())
                observed = [b.lstrip("\r\n").splitlines()[0] for b in common.sdf_records(ligand)]
                if observed != ids:
                    raise RuntimeError("Resumed multi-SDF input ID order differs")
                write(base / "active_job.json", dict(folder=job.relative_to(base).as_posix(),
                      shard=shard_no, expected_inputs=len(ids), started_utc=utc()))
                run = dock.run_job(job, ligand, MODE, len(ids), timeout=max(1800, 40 * len(ids) + 300))
                found, errors = dock.parse_output(job / "poses.sdf", ids, "rescore",
                                                 exit_code=run["exit_code"])
                history.append(dict(folder=job.relative_to(base).as_posix(), inputs=len(ids),
                    success=len(found), seconds=run["gnina_seconds"], exit_code=run["exit_code"],
                    timed_out=run["timed_out"], parse_errors=errors,
                    output_sha256=sha(job / "poses.sdf") if (job / "poses.sdf").exists() else None))
                for ident, rows in found.items():
                    if ident in outcomes:
                        raise RuntimeError("A resolved generated ID was processed twice")
                    scores = [p["CNNscore"] for p in rows]
                    if any(a + 1e-6 < b for a, b in zip(scores, scores[1:])):
                        raise RuntimeError("GNINA pose order differs from requested CNNscore order")
                    poses[ident] = rows
                    outcomes[ident] = dict(generated_id=ident, dock_id=ident, status="success",
                        failure_stage="", error="", num_poses=len(rows), source=job.relative_to(base).as_posix(),
                        **{k: rows[0][k] for k in ["affinity", "CNNscore", "CNNaffinity"]})
                remaining = [ident for ident in ids if ident not in found]
                if not remaining:
                    return
                tail = error_tail(job)
                if any(s in tail.lower() for s in ["out of memory", "cuda error", "no cuda",
                       "driver version", "connection refused", "no space left"]):
                    raise RuntimeError(f"Infrastructure failure; preserving checkpoint: {tail}")
                if len(ids) == 1:
                    detail = next((e["error"] for e in errors if e["dock_id"] == ids[0]),
                                  "GNINA returned no validated complete pose group")
                    outcomes[ids[0]] = failure(ids[0], "docking",
                        f"{detail}; exit={run['exit_code']}; timeout={run['timed_out']}; {tail}",
                        job.relative_to(base).as_posix())
                    return
                middle = max(1, len(remaining) // 2)
                process(remaining[:middle], label + "_a")
                process(remaining[middle:], label + "_b")

            process([i for i in group.generated_id if i not in outcomes], "attempt-000")
            if set(outcomes) != set(group.generated_id):
                raise RuntimeError("Shard ID conservation failed")
            metrics, blocks = [], []
            for ident in group.generated_id:
                for pose in poses.get(ident, []):
                    blocks.append(pose["block"])
                    entry = {k: v for k, v in pose.items() if k != "block"}
                    entry.update(generated_id=ident, pose_rank=pose["rank"],
                        original_pose_file=entry["pose_file"], original_record_index=entry["sdf_record_index"],
                        pose_file=(folder / "poses.sdf.gz").relative_to(base).as_posix(),
                        sdf_record_index=len(metrics))
                    metrics.append(entry)
            raw_hash = write_gzip_records(folder / "poses.sdf.gz", blocks)
            result = pd.DataFrame([outcomes[i] for i in group.generated_id])
            result["shard"] = shard_no
            parquet(result, folder / "results.parquet")
            parquet(pd.DataFrame(metrics, columns=METRIC_COLUMNS), folder / "pose_metrics.parquet")
            write(folder / "attempts.json", history)
            entry = dict(shard=shard_no, units=len(group), success=int((result.status == "success").sum()),
                failed=int((result.status == "failed").sum()), poses=len(metrics),
                raw_SDF_sha256=raw_hash, gzip_roundtrip_verified=True,
                gnina_seconds=sum(r["seconds"] for r in history),
                wall_seconds=time.perf_counter() - started, completed_utc=utc(),
                files={name: sha(folder / name) for name in
                       ["poses.sdf.gz", "results.parquet", "pose_metrics.parquet", "attempts.json"]})
            write(folder / "completion.json", entry)
            state["shards"].append(entry)
            state["completed_units"] += len(group)
            write(state_path, state)
            write(base / "active_job.json", {"folder": None})
            print("SHARD_COMPLETE", json.dumps(entry), flush=True)

        units = pd.concat([pd.read_parquet(base / "shards" / f"shard-{r['shard']:04d}" /
                                          "results.parquet") for r in state["shards"]], ignore_index=True)
        all_poses = pd.concat([pd.read_parquet(base / "shards" / f"shard-{r['shard']:04d}" /
                                              "pose_metrics.parquet") for r in state["shards"]], ignore_index=True)
        units = frame.merge(units, on="generated_id", validate="one_to_one", suffixes=("_input", ""))
        expected = set(frame.generated_id)
        successes = set(units.loc[units.status == "success", "generated_id"])
        failures = set(units.loc[units.status == "failed", "generated_id"])
        if expected != successes | failures or successes & failures:
            raise RuntimeError("Final input = success + failure audit failed")
        if set(all_poses.generated_id) != successes or all_poses.duplicated(["generated_id", "rank"]).any():
            raise RuntimeError("Pose ID/rank audit failed")
        for name, table in [("unit_results", units), ("all_pose_metrics", all_poses),
                            ("failed_molecules", units[units.status == "failed"]),
                            ("top1_pose_metrics", all_poses[all_poses["rank"] == 1])]:
            parquet(table, base / f"{name}.parquet")
        combined = base / "all_poses.sdf.gz"
        temporary = combined.with_name(combined.name + ".tmp")
        with temporary.open("wb") as raw:
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as output:
                for item in state["shards"]:
                    with gzip.open(base / "shards" / f"shard-{item['shard']:04d}" / "poses.sdf.gz", "rb") as source:
                        shutil.copyfileobj(source, output, length=1024 * 1024)
        os.replace(temporary, combined)
        with gzip.open(combined, "rb") as handle:
            records = sum(line.strip() == b"$$$$" for line in handle)
        if records != len(all_poses):
            raise RuntimeError("Combined compressed pose record count mismatch")
        if sha(common.RECEPTOR) != signature["receptor_sha256"] or sha(common.BOX) != signature["box_sha256"]:
            raise RuntimeError("Original receptor/box changed during docking")
        audit = dict(complete=True, completed_utc=utc(), input_IDs=len(expected),
            successful_IDs=len(successes), failed_IDs=len(failures),
            input_equals_success_union_failure=True, success_failure_disjoint=True,
            all_poses_retained=len(all_poses), maximum_requested_modes=9,
            fewer_than_9_pose_successes=int(((units.status == "success") & (units.num_poses < 9)).sum()),
            all_returned_validated_poses_retained=True, mode=MODE, seed=common.SEED,
            GNINA_seconds=sum(r["gnina_seconds"] for r in state["shards"]),
            receptor_and_box_unchanged=True, candidate_status="exploratory_not_confirmed",
            outputs_sha256={name: sha(base / name) for name in
                            ["unit_results.parquet", "all_pose_metrics.parquet", "all_poses.sdf.gz"]})
        write(base / "completion_audit.json", audit)
        state.update(complete=True, completed_utc=utc())
        write(state_path, state)
        stop.set()
        if thread:
            thread.join()
        write(base / "progress.json", dict(status="complete", total_units=len(frame),
              successful_IDs=len(successes), failed_IDs=len(failures), updated_utc=utc()))
        print("DOCKING_COMPLETE", json.dumps(audit), flush=True)
    except BaseException as exc:
        stop.set()
        if thread:
            thread.join()
        write(base / "last_stop.json", dict(reason=str(exc), exception=type(exc).__name__,
              traceback=traceback.format_exc(), updated_utc=utc()))
        write(base / "progress.json", dict(status="stopped", reason=str(exc), updated_utc=utc()))
        raise
    finally:
        stop.set()
        if thread:
            thread.join()
        lock.close()


if __name__ == "__main__":
    main()
