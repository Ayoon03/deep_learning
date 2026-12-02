"""Full, resumable ChEMBL property screening; no activity or scaffold selection.

python screen.py chembl_37_id_smiles.zip
python screen.py chembl_37_id_smiles.zip --limit 10000 --out experiment/screen_full/benchmark_10000
Re-run the identical command to resume. Only complete chunks are committed.
"""
import argparse
from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor
from contextlib import closing, contextmanager
import csv
import hashlib
import io
import json
import multiprocessing
import os
from pathlib import Path
import sqlite3
import time
import zipfile

from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import Crippen, Descriptors, FilterCatalog, Lipinski, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

ROOT = Path(__file__).resolve().parent
FIELDS = ['row_number', 'id', 'smiles', 'canonical_smiles', 'MW', 'cLogP',
          'HBD', 'HBA', 'violations', 'TPSA', 'rotatable_bonds', 'PAINS',
          'PAINS_count', 'PAINS_matches', 'heavy_atoms', 'scaffold',
          'status', 'exclusion_reason', 'duplicate_of', 'error']
CATALOG = None


def init_worker():
    global CATALOG
    RDLogger.DisableLog('rdApp.*')
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    CATALOG = FilterCatalog.FilterCatalog(params)


def ro5_violations(mw, logp, hbd, hba):
    return sum((mw > 500, logp > 5, hbd > 5, hba > 10))


def calculate_chunk(records):
    rows = []
    for number, cid, smiles in records:
        row = dict.fromkeys(FIELDS, '')
        row.update(row_number=number, id=cid, smiles=smiles, status='invalid',
                   exclusion_reason='invalid_smiles')
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                rows.append(row)
                continue
            row['heavy_atoms'] = mol.GetNumHeavyAtoms()
            if not row['heavy_atoms']:
                row['exclusion_reason'] = 'no_heavy_atoms'
                rows.append(row)
                continue
            row['canonical_smiles'] = Chem.MolToSmiles(mol, isomericSmiles=True)
        except Exception as exc:
            row['error'] = f'{type(exc).__name__}: {exc}'
            rows.append(row)
            continue
        # Attempt scaffold even for molecules that fail Ro5 or descriptors.
        errors = []
        try:
            row['scaffold'] = MurckoScaffold.MurckoScaffoldSmiles(
                mol=mol, includeChirality=False) or '(acyclic)'
        except Exception as exc:
            errors.append(f'scaffold: {type(exc).__name__}: {exc}')
        try:
            mw, logp = Descriptors.MolWt(mol), Crippen.MolLogP(mol)
            hbd, hba = Lipinski.NumHDonors(mol), Lipinski.NumHAcceptors(mol)
            # Filter on raw values, not rounded display values.
            row.update(MW=mw, cLogP=logp, HBD=hbd, HBA=hba,
                       violations=ro5_violations(mw, logp, hbd, hba),
                       TPSA=rdMolDescriptors.CalcTPSA(mol, includeSandP=False),
                       rotatable_bonds=rdMolDescriptors.CalcNumRotatableBonds(
                           mol, rdMolDescriptors.NumRotatableBondsOptions.Strict))
        except Exception as exc:
            errors.append(f'descriptors: {type(exc).__name__}: {exc}')
        try:
            matches = sorted(entry.GetDescription() for entry in CATALOG.GetMatches(mol))
            row.update(PAINS=int(bool(matches)), PAINS_count=len(matches),
                       PAINS_matches=';'.join(matches))
        except Exception as exc:
            errors.append(f'PAINS: {type(exc).__name__}: {exc}')
        if errors:
            row.update(status='calculation_error', exclusion_reason='calculation_error',
                       error=' | '.join(errors))
        elif row['violations'] > 1:
            row.update(status='Ro5', exclusion_reason='Ro5_violations_gt_1')
        else:
            row.update(status='passed', exclusion_reason='')
        rows.append(row)
    return rows


@contextmanager
def input_text(path):
    if path.suffix.lower() == '.zip':
        with zipfile.ZipFile(path) as archive:
            members = [n for n in archive.namelist()
                       if Path(n).name == 'chembl_37_id_smiles.txt']
            if len(members) != 1:
                raise ValueError('ZIP must contain exactly one chembl_37_id_smiles.txt')
            with archive.open(members[0]) as raw, io.TextIOWrapper(raw, encoding='utf-8-sig') as f:
                yield f
    else:
        with path.open(encoding='utf-8-sig', newline='') as f:
            yield f


def input_rows(path):
    with input_text(path) as f:
        reader = csv.DictReader(f, delimiter='\t')
        if not {'chembl_id', 'smiles'}.issubset(reader.fieldnames or []):
            raise ValueError('Input requires chembl_id and smiles TSV columns')
        for number, row in enumerate(reader, 1):
            if row.get('chembl_id') is None or row.get('smiles') is None or None in row:
                raise ValueError(f'Malformed input row {number}; no rows silently skipped')
            yield number, row['chembl_id'], row['smiles']


def sha256(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def csv_bytes(rows, fields, header=False):
    buffer = io.StringIO(newline='')
    writer = csv.DictWriter(buffer, fieldnames=fields)
    if header:
        writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue().encode('utf-8')


def atomic_write(path, data):
    tmp = path.with_suffix(path.suffix + '.tmp')
    with tmp.open('wb') as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)


@contextmanager
def output_lock(out):
    # OS lock is released automatically even after forced termination.
    with (out / 'run.lock').open('a+b') as f:
        f.seek(0, 2)
        if not f.tell():
            f.write(b'0')
            f.flush()
        f.seek(0)
        try:
            if os.name == 'nt':
                import msvcrt
                msvcrt.locking(f.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            raise RuntimeError(f'Another screening process holds {out}') from exc
        try:
            yield
        finally:
            f.seek(0)
            if os.name == 'nt':
                msvcrt.locking(f.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(f, fcntl.LOCK_UN)


def publish(out, state, config):
    n = Counter(state['counts'])
    stages = [('input_total', config['total_rows']), ('target_rows', config['target_rows']),
              ('processed', state['processed']), ('valid_structure', n['valid_structure']),
              ('valid_unique_structure', n['valid_unique_structure']),
              ('properties_and_scaffold_complete', n['complete']),
              ('Ro5_pass_unique', n['passed']), ('excluded_invalid', n['invalid']),
              ('excluded_duplicate', n['duplicate']), ('excluded_Ro5', n['Ro5']),
              ('excluded_calculation_error', n['calculation_error']),
              ('PAINS_flagged_all_rows', n['PAINS_flagged']),
              ('remaining', config['target_rows'] - state['processed'])]
    atomic_write(out / 'counts_full.csv', b'\xef\xbb\xbf' + csv_bytes(
        [dict(stage=stage, n=count) for stage, count in stages], ['stage', 'n'], True))
    atomic_write(out / 'progress.json', json.dumps(state, indent=2).encode())


def chunks(path, skip, target, size):
    chunk = []
    for record in input_rows(path):
        if record[0] <= skip:
            continue
        if record[0] > target:
            break
        chunk.append(record)
        if len(chunk) == size:
            yield chunk
            chunk = []
    if chunk:
        yield chunk


def commit_chunk(db, audit, state, rows, elapsed):
    n = Counter(state['counts'])
    with db:
        for row in rows:
            if row['row_number'] != state['processed'] + 1:
                raise RuntimeError('Input order is not contiguous')
            if row['canonical_smiles']:
                n['valid_structure'] += 1
                previous = db.execute('SELECT id FROM seen WHERE smiles=?',
                                      (row['canonical_smiles'],)).fetchone()
                if previous:
                    reason = row['exclusion_reason']
                    row.update(status='duplicate', duplicate_of=previous[0],
                               exclusion_reason='duplicate_structure' + (';' + reason if reason else ''))
                else:
                    db.execute('INSERT INTO seen VALUES (?,?)', (row['canonical_smiles'], row['id']))
                    n['valid_unique_structure'] += 1
            n[row['status']] += 1
            n['complete'] += int(bool(row['canonical_smiles']) and not row['error'])
            n['PAINS_flagged'] += int(row['PAINS'] == 1)
            state['processed'] += 1
        audit.write(csv_bytes(rows, FIELDS))
        audit.flush()
        os.fsync(audit.fileno())
        state.update(counts=dict(n), audit_bytes=audit.tell(),
                     elapsed_seconds=state['elapsed_seconds'] + elapsed,
                     updated_at=time.strftime('%Y-%m-%dT%H:%M:%S%z'))
        # CSV is durable BEFORE the transaction advances its recovery offset.
        db.execute("INSERT OR REPLACE INTO metadata VALUES ('state', ?)", (json.dumps(state),))


def run(args):
    start = time.perf_counter()
    path, out = args.input.resolve(), args.out.resolve()
    if args.workers < 1 or args.chunk_size < 1 or (args.limit is not None and args.limit < 1):
        raise ValueError('workers, chunk-size and limit must be positive')
    out.mkdir(parents=True, exist_ok=True)
    with output_lock(out):
        print('Validating input and counting all records...', flush=True)
        fingerprint = sha256(path)
        total = sum(1 for _ in input_rows(path))
        config = dict(schema_version=1, input=str(path), input_sha256=fingerprint,
                      script_sha256=sha256(Path(__file__)), rdkit=rdBase.rdkitVersion,
                      total_rows=total, target_rows=min(total, args.limit) if args.limit else total,
                      limit=args.limit, ro5_max_violations=1, pains_filter=False,
                      deduplication='canonical isomeric SMILES, first in input order',
                      scaffold='Bemis-Murcko, no chirality; (acyclic) for empty scaffold',
                      TPSA='RDKit N/O only (includeSandP=False)', rotatable_bonds='Strict')
        db_path = out / 'checkpoint.sqlite3'
        if not db_path.exists() and any((out / name).exists() for name in
                                       ['audit_full.csv', 'counts_full.csv', 'manifest.json']):
            raise RuntimeError('Output exists without checkpoint; refusing overwrite')
        with closing(sqlite3.connect(db_path)) as db:
            db.execute('PRAGMA journal_mode=WAL')
            db.execute('PRAGMA synchronous=FULL')
            db.execute('CREATE TABLE IF NOT EXISTS metadata (key TEXT PRIMARY KEY, value TEXT)')
            db.execute('CREATE TABLE IF NOT EXISTS seen (smiles TEXT PRIMARY KEY, id TEXT) WITHOUT ROWID')
            existing = db.execute("SELECT value FROM metadata WHERE key='config'").fetchone()
            if existing and json.loads(existing[0]) != config:
                raise RuntimeError('Input, script, RDKit or limit changed: use a new output directory')
            db.execute("INSERT OR IGNORE INTO metadata VALUES ('config', ?)", (json.dumps(config),))
            db.commit()
            saved = db.execute("SELECT value FROM metadata WHERE key='state'").fetchone()
            audit_path = out / 'audit_full.csv'
            if saved:
                state = json.loads(saved[0])
                if not audit_path.exists() or audit_path.stat().st_size < state['audit_bytes']:
                    raise RuntimeError('Audit file is missing or shorter than the checkpoint')
            else:
                atomic_write(audit_path, b'\xef\xbb\xbf' + csv_bytes([], FIELDS, True))
                state = dict(processed=0, audit_bytes=audit_path.stat().st_size, counts={},
                             elapsed_seconds=0.0, complete=False)
                db.execute("INSERT INTO metadata VALUES ('state', ?)", (json.dumps(state),))
                db.commit()
            atomic_write(out / 'manifest.json', json.dumps(config, indent=2).encode())
            with audit_path.open('r+b') as audit:
                audit.truncate(state['audit_bytes'])  # Discard uncommitted crash tail.
                audit.seek(state['audit_bytes'])
                publish(out, state, config)
                if state['complete']:
                    print(f'Already complete: {state["processed"]:,} rows.', flush=True)
                    return
                initial = state['processed']
                preparation = time.perf_counter() - start
                processing_start = last = time.perf_counter()
                print(f'Input={total:,}; target={config["target_rows"]:,}; resume={initial:,}; '
                      f'workers={args.workers}; chunk={args.chunk_size}', flush=True)
                source = iter(chunks(path, initial, config['target_rows'], args.chunk_size))
                pending = deque()
                with ProcessPoolExecutor(max_workers=args.workers, initializer=init_worker,
                                         mp_context=multiprocessing.get_context('spawn')) as pool:
                    for _ in range(args.workers * 2):
                        chunk = next(source, None)
                        if chunk is None:
                            break
                        pending.append(pool.submit(calculate_chunk, chunk))
                    while pending:
                        rows = pending.popleft().result()
                        now = time.perf_counter()
                        commit_chunk(db, audit, state, rows, now - last)
                        last = now
                        publish(out, state, config)
                        if state['processed'] % (args.chunk_size * 10) == 0 or not pending:
                            elapsed = time.perf_counter() - processing_start
                            rate = (state['processed'] - initial) / max(elapsed, 0.001)
                            eta = (config['target_rows'] - state['processed']) / max(rate, 0.001)
                            print(f'{state["processed"]:,}/{config["target_rows"]:,} '
                                  f'({100 * state["processed"] / max(config["target_rows"], 1):.2f}%) '
                                  f'{rate:.1f} rows/s; ETA {eta / 60:.1f} min', flush=True)
                        chunk = next(source, None)
                        if chunk is not None:
                            pending.append(pool.submit(calculate_chunk, chunk))
                if state['processed'] != config['target_rows']:
                    raise RuntimeError('Input ended before expected row count')
                state.update(complete=True, elapsed_seconds=state['elapsed_seconds'] + time.perf_counter() - last)
                db.execute("UPDATE metadata SET value=? WHERE key='state'", (json.dumps(state),))
                db.commit()
                publish(out, state, config)
                duration = time.perf_counter() - start
                processed = state['processed'] - initial
                processing = time.perf_counter() - processing_start
                timing = dict(session_rows=processed, workers=args.workers, chunk_size=args.chunk_size,
                              preparation_seconds=preparation, processing_seconds=processing,
                              wall_seconds=duration, cumulative_processing_seconds=state['elapsed_seconds'],
                              rows_per_second=processed / processing if processed else None,
                              projected_full_seconds=preparation + processing * total / processed if processed else None,
                              estimate_note='Linear estimate from this session; input complexity and disk costs can vary.')
                atomic_write(out / 'timing.json', json.dumps(timing, indent=2).encode())
                print('COMPLETE ' + json.dumps(timing), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('--out', type=Path, default=ROOT / 'experiment' / 'screen_full')
    parser.add_argument('--workers', type=int, default=getattr(os, 'process_cpu_count', os.cpu_count)() or 1)
    parser.add_argument('--chunk-size', type=int, default=250)
    parser.add_argument('--limit', type=int, help='Benchmark only; omit for entire input')
    run(parser.parse_args())


if __name__ == '__main__':
    multiprocessing.freeze_support()
    main()
