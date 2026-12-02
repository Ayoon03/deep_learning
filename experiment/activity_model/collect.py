"""Retrieve all activities for the P29597-derived human single-protein target.

The server's __isnull filter failed, so potency/type/relation filters are local.
Never infer the target ID from a constant or silently use an incomplete download.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from collections import Counter
import datetime, hashlib, json, time, re
import requests
import pandas as pd
from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

ROOT=Path(__file__).resolve().parent
RAW=ROOT/'raw'; RAW.mkdir(exist_ok=True)
BASE='https://www.ebi.ac.uk/chembl/api/data'

def domain_tag(description):
    s=(description or '').lower()
    jh2=bool(re.search(r'\bjh\s*[- ]?\s*2\b|\bpseudo[ -]?kinase\b|\bjanus homology\s*(?:domain\s*)?2\b',s))
    # Remove the whole pseudokinase token before considering 'kinase domain'.
    masked=re.sub(r'\bpseudo[ -]?kinase\b','PSEUDO',s)
    explicit_jh1=bool(re.search(r'\bjh\s*[- ]?\s*1\b|\bjanus homology\s*(?:domain\s*)?1\b',s))
    kinase_domain=bool(re.search(r'\b(?:catalytic|kinase)\s+domain\b',masked))
    if jh2 and explicit_jh1: return 'unknown','both JH2 and JH1 explicitly mentioned'
    if jh2: return 'JH2','explicit JH2/pseudokinase'
    if explicit_jh1 or kinase_domain: return 'JH1','explicit JH1 or catalytic/kinase domain'
    return 'unknown','domain not specified; no inference from TYK2 inhibition alone'

def page(cid,offset):
    path=RAW/f'activities_{offset:06d}.json'
    if path.exists(): return json.loads(path.read_text(encoding='utf-8'))
    params={'target_chembl_id':cid,'limit':1000,'offset':offset,'order_by':'activity_id'}
    for attempt in range(3):
        try:
            r=requests.get(BASE+'/activity.json',params=params,timeout=(12,60)); r.raise_for_status()
            data=r.json(); assert 'activities' in data and 'page_meta' in data
            path.write_text(json.dumps(data),encoding='utf-8')
            (RAW/f'activities_{offset:06d}.meta.json').write_text(json.dumps(dict(url=r.url,retrieved_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),sha256=hashlib.sha256(path.read_bytes()).hexdigest()),indent=2),encoding='utf-8')
            return data
        except (requests.RequestException,ValueError):
            if attempt==2: raise
            time.sleep(2*(attempt+1))

def main():
    # Resolve from the previously downloaded UniProt record, then verify at ChEMBL.
    uniprot_path=ROOT.parent/'sources/P29597.json'
    uniprot=json.loads(uniprot_path.read_text(encoding='utf-8'))
    assert uniprot['primaryAccession']=='P29597'
    ids=[r['id'] for r in uniprot['uniProtKBCrossReferences'] if r['database']=='ChEMBL']
    candidates=[]
    for cid in ids:
        path=RAW/'target_from_uniprot_xref.json'
        if path.exists(): target=json.loads(path.read_text(encoding='utf-8'))
        else:
            r=requests.get(BASE+'/target/'+cid+'.json',timeout=(12,40)); r.raise_for_status(); target=r.json()
        if target['target_chembl_id']==cid and target['organism']=='Homo sapiens' and target['target_type']=='SINGLE PROTEIN' and any(c['accession']=='P29597' for c in target['target_components']): candidates.append(target)
    assert len(candidates)==1, 'Need exactly one verified human single-protein target'
    target=candidates[0]; cid=target['target_chembl_id']
    (ROOT/'target_resolution.json').write_text(json.dumps(dict(uniprot='P29597',resolution='UniProt ChEMBL cross-reference then ChEMBL target record accession/species/type validation; filtered target-list endpoint returned HTTP 500',uniprot_source='https://rest.uniprot.org/uniprotkb/P29597.json',target_url=BASE+'/target/'+cid+'.json',target=target),indent=2),encoding='utf-8')
    first=page(cid,0); total=first['page_meta']['total_count']; pages={0:first}
    print('EXPECTED_ACTIVITIES',total,flush=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        futures={pool.submit(page,cid,offset):offset for offset in range(1000,total,1000)}
        for f in as_completed(futures):
            offset=futures[f]; pages[offset]=f.result()
            print('PAGES',len(pages),'/',(total+999)//1000,flush=True)
    activities=[r for offset in sorted(pages) for r in pages[offset]['activities']]
    assert len(activities)==total and len({r['activity_id'] for r in activities})==total
    assert all(p['page_meta']['total_count']==total for p in pages.values())
    retained=[r for r in activities if r.get('pchembl_value') is not None and r.get('standard_type') in ['IC50','Ki','Kd','EC50']]
    assert all(r['target_chembl_id']==cid for r in retained)
    fields=['activity_id','molecule_chembl_id','parent_molecule_chembl_id','molecule_pref_name','canonical_smiles','pchembl_value','standard_type','standard_relation','standard_value','standard_units','assay_chembl_id','assay_description','assay_type','assay_variant_accession','assay_variant_mutation','data_validity_comment','potential_duplicate','document_chembl_id','document_year']
    rows=[]
    for r in retained:
        row={k:r.get(k) for k in fields}; row['domain'],row['domain_reason']=domain_tag(row['assay_description']); rows.append(row)
    df=pd.DataFrame(rows); df.to_csv(ROOT/'activities_tagged.csv',index=False,encoding='utf-8-sig')
    exact=df[df.standard_relation=='='].copy()
    records=[]; rejected=[]
    cache={}
    for r in exact.to_dict('records'):
        smi=r['canonical_smiles']
        if smi not in cache:
            try:
                mol=Chem.MolFromSmiles(smi) if isinstance(smi,str) else None
                if mol is None: raise ValueError('invalid/missing SMILES')
                mol=rdMolStandardize.FragmentParent(mol)
                mol=rdMolStandardize.Uncharger().uncharge(mol)
                Chem.SanitizeMol(mol)
                cache[smi]=Chem.MolToSmiles(mol,isomericSmiles=True)
            except Exception as e: cache[smi]=None
        if cache[smi] is None: rejected.append(r); continue
        r['model_smiles']=cache[smi]; r['pchembl_value']=float(r['pchembl_value']); records.append(r)
    usable=pd.DataFrame(records)
    usable.to_csv(ROOT/'exact_activities.csv',index=False,encoding='utf-8-sig')
    pd.DataFrame(rejected,columns=list(exact.columns)).to_csv(ROOT/'rejected_structures.csv',index=False,encoding='utf-8-sig')
    # Aggregate by domain AND standardized molecular identity, not across domains.
    aggregates=[]
    for (domain,smi),g in usable.groupby(['domain','model_smiles']):
        aggregates.append(dict(domain=domain,model_smiles=smi,pchembl_median=float(g.pchembl_value.median()),n_measurements=len(g),pchembl_min=float(g.pchembl_value.min()),pchembl_max=float(g.pchembl_value.max()),molecule_chembl_ids=';'.join(sorted(set(g.molecule_chembl_id))),parent_molecule_chembl_ids=';'.join(sorted(set(g.parent_molecule_chembl_id.dropna()))),activity_types=';'.join(sorted(set(g.standard_type))),assay_ids=';'.join(sorted(set(g.assay_chembl_id)))))
    agg=pd.DataFrame(aggregates); agg.to_csv(ROOT/'molecule_medians.csv',index=False,encoding='utf-8-sig')
    assays=df[['assay_chembl_id','assay_description','domain','domain_reason']].drop_duplicates()
    assays.to_csv(ROOT/'assay_domain_tags.csv',index=False,encoding='utf-8-sig')
    counts=dict(all_target_activities=total,retrieved_activities=len(activities),pchembl_types_rows=len(df),relation_counts=dict(Counter(df.standard_relation.fillna('null'))),exact_relation_rows=len(exact),invalid_structure_rows=len(rejected),by_domain={domain:dict(activity_rows=int((df.domain==domain).sum()),exact_activity_rows=int((exact.domain==domain).sum()),unique_assays=int(assays[assays.domain==domain].assay_chembl_id.nunique()),unique_molecules=int((agg.domain==domain).sum()),eligible_for_training=bool(domain!='unknown' and (agg.domain==domain).sum()>=300)) for domain in ['JH2','JH1','unknown']},threshold='At least 300 unique standardized molecules within each domain, after equality filtering and median aggregation',endpoint_types=['IC50','Ki','Kd','EC50'],collection_complete=True)
    (ROOT/'data_counts.json').write_text(json.dumps(counts,indent=2),encoding='utf-8')
    print(json.dumps(counts,indent=2),flush=True)

if __name__=='__main__':
    try:
        main()
    except Exception as exc:
        (ROOT/'collection_failure.json').write_text(json.dumps(dict(collection_complete=False,error_type=type(exc).__name__,message=str(exc),utc=datetime.datetime.now(datetime.timezone.utc).isoformat()),indent=2),encoding='utf-8')
        raise
