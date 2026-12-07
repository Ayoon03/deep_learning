"""Frozen ADMET-AI inference for 946 generated docking-qualified structures.

No training, reference recomputation, threshold calibration, or candidate
selection is performed. Use experiment/admet_ai/.venv/Scripts/python.exe.
"""
from __future__ import annotations

import os
for variable in ["OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "POLARS_MAX_THREADS"]:
    os.environ[variable] = "4"
os.environ["TQDM_DISABLE"] = "1"

import contextlib
import datetime
import gc
import hashlib
import importlib.util
from importlib import metadata
import io
import json
import logging
import msvcrt
from pathlib import Path
import sys
import time
import traceback

BASE = Path(__file__).resolve().parent
ROOT = BASE.parents[2]
OUT = BASE / "admet"
FULL = ROOT / "experiment/admet_ai_full"
SOURCE = BASE.parent / "analysis/generated_selected_poses_CNNscore_ge_0p80.parquet"
ORIGINAL_FIVE = ROOT / "experiment/final_selection/final_candidates_5.parquet"
REFERENCE = FULL / "reference/drugbank_2579_admet_2_0_1.csv"
BATCH_SIZE = 256
EXPECTED_ROWS = 946
GIB = 1024 ** 3


def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(4 * 1024 ** 2), b""):
            h.update(chunk)
    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def write(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + ".tmp")
    temp.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
    os.replace(temp, path)


def save_parquet(frame, path):
    temp = path.with_name(path.name + ".tmp.parquet")
    frame.to_parquet(temp, index=False, compression="zstd")
    os.replace(temp, path)


def load_common():
    spec = importlib.util.spec_from_file_location("_frozen_admet_common", FULL / "common.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "parts").mkdir(exist_ok=True)
    lock = (OUT / "run.lock").open("a+b")
    lock.seek(0)
    if not lock.read(1):
        lock.write(b"0")
        lock.flush()
    lock.seek(0)
    msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
    started = time.perf_counter()
    try:
        original = read(FULL / "input_manifest.json")
        common = load_common()
        limits = common.apply_cpu_and_ram_limits()
        import numpy as np
        import pandas as pd
        import psutil
        import torch
        from scipy.stats import percentileofscore
        from rdkit import Chem, RDLogger
        from admet_ai import ADMETModel
        from admet_ai.constants import DEFAULT_MODELS_DIR

        versions = {name: metadata.version(name) for name in original["versions"]}
        assert versions == original["versions"], "Use the unchanged original ADMET environment"
        assert sha(REFERENCE) == original["drugbank_sha256"], "Frozen 2579 reference changed"
        models = {str(path.relative_to(DEFAULT_MODELS_DIR)): sha(path)
                  for path in sorted(DEFAULT_MODELS_DIR.rglob("*.pt"))}
        assert models == original["models"], "ADMET weights changed"
        assert torch.cuda.is_available(), "GPU required; no silent CPU fallback"
        torch.set_num_threads(4)
        torch.set_num_interop_threads(1)
        torch.cuda.set_per_process_memory_fraction(min(1.0, 3 * GIB /
                torch.cuda.get_device_properties(0).total_memory))
        torch.cuda.reset_peak_memory_stats()
        RDLogger.DisableLog("rdApp.warning")
        logging.getLogger("lightning.pytorch").setLevel(logging.ERROR)
        logging.getLogger("lightning.fabric").setLevel(logging.ERROR)

        source = pd.read_parquet(SOURCE)[["generated_id", "smiles"]]
        assert len(source) == EXPECTED_ROWS and source.generated_id.is_unique
        assert source.smiles.notna().all() and source.smiles.is_unique
        endpoints = [row["endpoint"] for row in read(ROOT / "experiment/admet_ai/endpoint_directions.json")]
        assert len(endpoints) == 52 and len(set(endpoints)) == 52
        percentiles = [e + "_drugbank_approved_percentile" for e in endpoints]
        values = endpoints + percentiles
        ref = pd.read_csv(REFERENCE)
        assert len(ref) == 2579 and ref.id.is_unique
        assert np.isfinite(ref[endpoints].to_numpy()).all()
        sorted_ref = {e: np.sort(ref[e].to_numpy(dtype=float)) for e in endpoints}
        # Independent rank-equivalence check including exact reference ties.
        max_rank_difference = 0.0
        for endpoint in endpoints:
            data = sorted_ref[endpoint]
            probes = [data[0] - 1, data[0], data[len(data) // 2], data[-1], data[-1] + 1]
            expected = percentileofscore(data, probes, kind="rank")
            observed = common.percentile_rank(data, probes)
            max_rank_difference = max(max_rank_difference, float(np.max(np.abs(expected - observed))))
        assert max_rank_difference < 1e-10

        provenance = {"input": sha(SOURCE), "original_five": sha(ORIGINAL_FIVE),
                      "reference_2579": sha(REFERENCE), "original_manifest": sha(FULL / "input_manifest.json"),
                      "original_percentile_code": sha(FULL / "common.py"),
                      "filter_policy_unchanged": sha(FULL / "filter_policy.json"),
                      "endpoint_directions": sha(ROOT / "experiment/admet_ai/endpoint_directions.json")}
        signature = dict(source_sha256=provenance, model_sha256=models, versions=versions,
                         batch_size=BATCH_SIZE, script_sha256=sha(Path(__file__)))
        checkpoint_path = OUT / "checkpoint.json"
        state = read(checkpoint_path) if checkpoint_path.exists() else dict(
            signature=signature, started_utc=utc(), parts=[], completed_rows=0, complete=False)
        assert state["signature"] == signature, "Refuse incompatible inference resume"
        write(checkpoint_path, state)
        proc = psutil.Process()
        peak_rss = proc.memory_info().rss
        model_started = time.perf_counter()
        # None deliberately disables the package's bundled 2845-drug percentiles.
        model = ADMETModel(num_workers=0, drugbank_path=None)
        assert model.device == "cuda"
        model_init_seconds = time.perf_counter() - model_started

        def predict(smiles):
            """Isolate molecule failures, retaining every requested ID downstream."""
            valid, failures = [], {}
            for smi in smiles:
                if not isinstance(smi, str) or Chem.MolFromSmiles(smi) is None:
                    failures[smi] = "invalid_smiles: RDKit could not parse/sanitize"
                else:
                    valid.append(smi)
            if not valid:
                return pd.DataFrame(columns=values, dtype=float), failures
            try:
                with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                    raw = model.predict(smiles=valid)
                assert raw.index.is_unique
                raw = raw.reindex(columns=endpoints)
                pct = pd.DataFrame({e + "_drugbank_approved_percentile":
                    common.percentile_rank(sorted_ref[e], raw[e].to_numpy()) for e in endpoints}, index=raw.index)
                output = pd.concat([raw, pct], axis=1)
                for smi in valid:
                    if smi not in output.index:
                        failures[smi] = "model_removed_input: ADMET omitted molecule"
                    elif not np.isfinite(output.loc[smi, values].to_numpy(dtype=float)).all():
                        failures[smi] = "non_finite_prediction: missing or nonfinite endpoint"
                return output, failures
            except (MemoryError, torch.OutOfMemoryError):
                gc.collect()
                torch.cuda.empty_cache()
                if len(valid) == 1:
                    raise
            except Exception as exc:
                reason = f"{type(exc).__name__}: {exc}"
                if any(term in reason.lower() for term in ["cuda", "cublas", "cudnn", "driver"]):
                    raise
                if len(valid) == 1:
                    failures[valid[0]] = reason
                    return pd.DataFrame(columns=values, dtype=float), failures
            middle = len(valid) // 2
            left, left_fail = predict(valid[:middle])
            right, right_fail = predict(valid[middle:])
            return pd.concat([left, right]), {**failures, **left_fail, **right_fail}

        def map_result(frame, id_column, smiles_column):
            preds, failures = predict(list(dict.fromkeys(frame[smiles_column].tolist())))
            result = frame.copy()
            for endpoint in values:
                result[endpoint] = result[smiles_column].map(preds[endpoint]).astype("float64")
            result["admet_error"] = result[smiles_column].map(failures).fillna("").astype(str)
            result["admet_status"] = np.where(result.admet_error.eq(""), "ok", "failed")
            assert result[id_column].tolist() == frame[id_column].tolist()
            assert np.isfinite(result.loc[result.admet_status.eq("ok"), values].to_numpy()).all()
            return result

        # Baselines are validation-only and never counted among the 946 inputs.
        five = pd.read_parquet(ORIGINAL_FIVE)
        validation_path = OUT / "validation_original_5_predictions.parquet"
        validation_meta = OUT / "validation_original_5_audit.json"
        if validation_meta.exists():
            validation = read(validation_meta)
            assert validation["signature"] == signature and sha(validation_path) == validation["predictions_sha256"]
            baseline = pd.read_parquet(validation_path)
        else:
            baseline = map_result(five[["candidate_label", "chembl_id", "model_smiles"]], "chembl_id", "model_smiles")
            assert baseline.admet_status.eq("ok").all()
            differences = []
            for row in five.itertuples(index=False):
                old = five.set_index("chembl_id").loc[row.chembl_id]
                new = baseline.set_index("chembl_id").loc[row.chembl_id]
                for column in [c for c in values if c in five.columns]:
                    differences.append(dict(candidate_label=row.candidate_label, chembl_id=row.chembl_id,
                        column=column, old=float(old[column]), new=float(new[column]),
                        absolute_difference=abs(float(new[column]) - float(old[column])),
                        is_percentile=column.endswith("_percentile")))
            difference = pd.DataFrame(differences)
            raw_diff = difference[~difference.is_percentile]
            pct_diff = difference[difference.is_percentile]
            raw_close = bool(np.allclose(raw_diff.old, raw_diff.new, rtol=1e-5, atol=1e-5))
            validation = dict(signature=signature, validation_only_n=5,
                compared_raw_endpoints_per_molecule=len(raw_diff) // 5,
                compared_percentile_endpoints_per_molecule=len(pct_diff) // 5,
                max_raw_absolute_difference=float(raw_diff.absolute_difference.max()),
                max_percentile_absolute_difference=float(pct_diff.absolute_difference.max()),
                raw_equal_within_float32_tolerance=raw_close, raw_comparison_rtol=1e-5,
                raw_comparison_atol=1e-5, percentile_step=100 / 2579,
                percentile_method="scipy percentileofscore(kind=rank), frozen original searchsorted implementation",
                note="GPU float32 batch ordering may cause tiny raw differences; percentile differences reported without rewriting prior predictions.",
                completed_utc=utc())
            assert raw_close, "Original-five raw ADMET validation mismatch beyond float32 tolerance"
            save_parquet(baseline, validation_path)
            baseline.to_csv(OUT / "validation_original_5_predictions.csv", index=False, float_format="%.17g")
            difference.to_csv(OUT / "validation_original_5_differences.csv", index=False, float_format="%.17g")
            validation["predictions_sha256"] = sha(validation_path)
            write(validation_meta, validation)
            print("BASELINE_VALIDATION", json.dumps({k: v for k, v in validation.items() if k != "signature"}), flush=True)

        for number, start in enumerate(range(0, len(source), BATCH_SIZE)):
            path = OUT / "parts" / f"part-{number:03d}.parquet"
            subset = source.iloc[start:start + BATCH_SIZE].reset_index(drop=True)
            if number < len(state["parts"]):
                entry = state["parts"][number]
                assert sha(path) == entry["sha256"]
                assert pd.read_parquet(path).generated_id.tolist() == subset.generated_id.tolist()
                continue
            torch.cuda.synchronize()
            batch_start = time.perf_counter()
            result = map_result(subset, "generated_id", "smiles")
            torch.cuda.synchronize()
            result["admet_batch"] = number
            save_parquet(result, path)
            peak_rss = max(peak_rss, proc.memory_info().rss)
            entry = dict(number=number, filename=path.name, rows=len(result),
                failed=int(result.admet_status.ne("ok").sum()), sha256=sha(path),
                inference_seconds=time.perf_counter() - batch_start, completed_utc=utc())
            write(path.with_suffix(".json"), entry)
            state["parts"].append(entry)
            state["completed_rows"] += len(result)
            write(checkpoint_path, state)
            write(OUT / "progress.json", dict(status="running", completed_rows=state["completed_rows"],
                  total_rows=EXPECTED_ROWS, updated_utc=utc()))
            print("ADMET_BATCH", json.dumps(entry), flush=True)
            gc.collect()

        result = pd.concat([pd.read_parquet(OUT / "parts" / e["filename"]) for e in state["parts"]], ignore_index=True)
        assert len(result) == EXPECTED_ROWS and result.generated_id.tolist() == source.generated_id.tolist()
        assert result.generated_id.is_unique
        assert set(result.admet_status) <= {"ok", "failed"}
        for endpoint in percentiles:
            assert result.loc[result.admet_status.eq("ok"), endpoint].between(0, 100).all()
        output = OUT / "admet_predictions_946.parquet"
        save_parquet(result, output)
        result.to_csv(OUT / "admet_predictions_946.csv", index=False, float_format="%.17g")
        save_parquet(result[result.admet_status.ne("ok")], OUT / "failed_molecules.parquet")
        assert sha(REFERENCE) == provenance["reference_2579"]
        assert sha(FULL / "filter_policy.json") == provenance["filter_policy_unchanged"]
        audit = dict(complete=True, started_utc=state["started_utc"], completed_utc=utc(),
            input_rows=EXPECTED_ROWS, output_rows=len(result), successful_rows=int(result.admet_status.eq("ok").sum()),
            failed_rows=int(result.admet_status.ne("ok").sum()), input_IDs_and_order_preserved=True,
            reference_rows=2579, reference_file=str(REFERENCE.relative_to(ROOT)),
            reference_sha256=provenance["reference_2579"], bundled_2845_reference_used=False,
            raw_endpoints=52, percentile_endpoints=52, percentile_method="scipy percentileofscore(kind=rank)",
            independent_rank_check_max_difference=max_rank_difference,
            predictive_models_retrained=False, reference_repredicted=False, thresholds_recalibrated=False,
            filter_policy_unchanged=True, no_new_candidate_selection=True,
            model_device=model.device, GPU=torch.cuda.get_device_name(0), CUDA=torch.version.cuda,
            limits=limits, peak_RSS_sampled_bytes=peak_rss,
            peak_cuda_allocated_bytes=torch.cuda.max_memory_allocated(),
            peak_cuda_reserved_bytes=torch.cuda.max_memory_reserved(),
            model_initialization_seconds=model_init_seconds,
            total_prediction_seconds=sum(e["inference_seconds"] for e in state["parts"]),
            this_session_seconds=time.perf_counter() - started, validation_original_5=validation,
            signature=signature, outputs_sha256={name: sha(OUT / name) for name in
                ["admet_predictions_946.parquet", "admet_predictions_946.csv", "failed_molecules.parquet"]})
        write(OUT / "audit.json", audit)
        state.update(complete=True, completed_utc=utc())
        write(checkpoint_path, state)
        write(OUT / "progress.json", dict(status="complete", completed_rows=EXPECTED_ROWS,
              failed_rows=audit["failed_rows"], updated_utc=utc()))
        print("ADMET_COMPLETE", json.dumps({k: audit[k] for k in ["input_rows", "successful_rows", "failed_rows", "total_prediction_seconds"]}), flush=True)
    except BaseException as exc:
        write(OUT / "last_stop.json", dict(exception=type(exc).__name__, reason=str(exc),
              traceback=traceback.format_exc(), updated_utc=utc()))
        raise
    finally:
        lock.close()


if __name__ == "__main__":
    main()
