"""Fetch primary-source records for human TYK2, plaque psoriasis and two PDBs."""
from pathlib import Path
import hashlib, json, datetime
import requests

ROOT = Path(__file__).resolve().parent
RAW = ROOT / 'sources'
RAW.mkdir(exist_ok=True)
LOG = RAW / 'retrieval_log.json'
log = json.loads(LOG.read_text()) if LOG.exists() else []

def fetch(name, url, payload=None):
    path = RAW / name
    if path.exists():
        return path
    r = requests.get(url, timeout=60) if payload is None else requests.post(url, json=payload, timeout=60)
    r.raise_for_status()
    path.write_bytes(r.content)
    log.append(dict(file=name, url=url, request=payload, retrieved_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), sha256=hashlib.sha256(r.content).hexdigest()))
    LOG.write_text(json.dumps(log, indent=2), encoding='utf-8')
    print(name, len(r.content), flush=True)
    return path

if __name__ == '__main__':
    for pdb in ['8S9A','6NZP']:
        for ext in ['cif','pdb']:
            fetch(f'{pdb}.{ext}',f'https://files.rcsb.org/download/{pdb}.{ext}')
    fetch('P29597.json','https://rest.uniprot.org/uniprotkb/P29597.json')
    query = '''{ target(ensemblId:"ENSG00000105397") { id approvedSymbol proteinIds { id source } associatedDiseases(page:{index:0,size:100}) { count rows { disease {id name} score datasourceScores {id score} } } } search(queryString:"plaque psoriasis",entityNames:["disease"],page:{index:0,size:10}) {total hits{id name description}} }'''
    p=fetch('opentargets_initial.json','https://api.platform.opentargets.org/api/v4/graphql',{'query':query})
    j=json.loads(p.read_text())
    if 'errors' in j: print(j)
    else:
        print('DISEASE SEARCH',j['data']['search'])
        print('ASSOCIATIONS',[r for r in j['data']['target']['associatedDiseases']['rows'] if 'psoria' in r['disease']['name']])
