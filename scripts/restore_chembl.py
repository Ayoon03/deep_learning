"""Restore the original course ZIP from a local file or supplied HTTPS URL."""
import argparse
import hashlib
from pathlib import Path
import shutil
import tempfile
import urllib.request
import zipfile

ROOT = Path(__file__).resolve().parents[1]
ZIP_SHA = '016b2b7acbad67d1afab43d1e836d13761811b0db7f627338687b439c2dc1df7'
TXT_SHA = 'dac8af44afb68c7fa7e84c055a6ffd485004850866023d31e81c26ef259420a7'

def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, help='Original course ZIP path or HTTPS URL; source URL was not recorded in the project')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        archive = Path(temp) / 'input.zip'
        if args.source.startswith('https://'):
            with urllib.request.urlopen(args.source) as src, archive.open('wb') as dst:
                shutil.copyfileobj(src, dst)
        else:
            shutil.copyfile(args.source, archive)
        if sha(archive) != ZIP_SHA:
            raise SystemExit('Original ZIP SHA-256 mismatch; no project files changed.')
        txt = Path(temp) / 'input.txt'
        with zipfile.ZipFile(archive) as z:
            names = [n for n in z.namelist() if Path(n).name == 'chembl_37_id_smiles.txt']
            if len(names) != 1:
                raise SystemExit('Expected exactly one input TXT')
            with z.open(names[0]) as src, txt.open('wb') as dst:
                shutil.copyfileobj(src, dst)
        if sha(txt) != TXT_SHA:
            raise SystemExit('Original TXT SHA-256 mismatch; no project files changed.')
        for source, target in [(archive, ROOT/'chembl_37_id_smiles.zip'), (txt, ROOT/'chembl_37_id_smiles.txt'), (txt, ROOT/'chembl_37_id_smiles/chembl_37_id_smiles.txt')]:
            if target.exists():
                if sha(target) != sha(source):
                    raise SystemExit(f'Refusing to replace a different existing file: {target}')
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target)
    print('Original ZIP and both TXT copies verified.')

if __name__ == '__main__':
    main()
