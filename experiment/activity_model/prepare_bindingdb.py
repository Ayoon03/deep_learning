from pathlib import Path
import csv,io,zipfile,json,re,math,collections
import pandas as pd
from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize
from collect import domain_tag
ROOT=Path(__file__).resolve().parent; RAW=ROOT/'raw/bindingdb'

def ziprows(name):
    with zipfile.ZipFile(RAW/name) as z:
        with z.open(z.namelist()[0]) as f:
            yield from csv.DictReader(io.TextIOWrapper(f,encoding='utf-8-sig'),delimiter='\t')

rows=list(csv.DictReader((ROOT/'bindingdb_P29597.tsv').open(encoding='utf-8'),delimiter='\t'))
ids={r['BindingDB Reactant_set_id'] for r in rows}
mapping=collections.defaultdict(set)
for r in ziprows('BindingDB_rsid_eaids_202611_tsv.zip'):
    if r['REACTANT_SET_ID'] in ids: mapping[r['REACTANT_SET_ID']].add(r['ENTRYID_ASSAYID'])
wanted=set().union(*mapping.values()); descriptions={}
for r in ziprows('BindingDB_Assays_202611_tsv.zip'):
    k=r['ENTRYID']+'_'+r['ASSAYID']
    if k in wanted: descriptions[k]=r['ASSAY_NAME']+' | '+r['DESCRIPTION']
print('ASSAY_MAPPING',len(mapping),'of',len(ids),flush=True)
records=[]; seen=set(); molcache={}; rejects=collections.Counter()
for r in rows:
    rid=r['BindingDB Reactant_set_id']
    if rid in seen: continue
    seen.add(rid)
    acc=set()
    for k,v in r.items():
        if 'Primary ID of Target Chain' in k and v: acc.update(v.split())
    if 'P29597' not in acc: rejects['uniprot_mismatch']+=1; continue
    target=r['Target Name']; organism=r['Target Source Organism According to Curator or DataSource']
    nchain=int(r['Number of Protein Chains in Target (>1 implies a multichain complex)'] or 0)
    assaykeys=sorted(mapping.get(rid,[])); desc=' || '.join(descriptions[k] for k in assaykeys if k in descriptions)
    domain,reason=domain_tag(target+' '+desc)
    if nchain!=1: domain,reason='unknown','multiple target chains: cannot assign TYK2-specific potency'
    elif domain=='unknown' and reason.startswith('domain not specified'):
        m=re.search(r'\[(\d+)-(\d+)(?:,|\])',target)
        if m:
            lo,hi=map(int,m.groups())
            if lo<=600 and 800<=hi<897: domain,reason='JH2','TYK2 target construct contains JH2 and excludes JH1 (UniProt domains)'
            elif 800<lo<=950 and hi>=1100: domain,reason='JH1','TYK2 target construct contains JH1 and excludes JH2'
    mutant=bool(re.search(r'\b[A-Z]\d+[A-Z]\b',target))
    smi=r['Ligand SMILES']
    if smi not in molcache:
        try:
            m=Chem.MolFromSmiles(smi)
            if m is None: raise ValueError()
            m=rdMolStandardize.Uncharger().uncharge(rdMolStandardize.FragmentParent(m))
            Chem.SanitizeMol(m)
            molcache[smi]=Chem.MolToSmiles(m,isomericSmiles=True)
        except Exception: molcache[smi]=''
    for kind in ['Ki','Kd','IC50','EC50']:
        val=(r.get(kind+' (nM)') or '').strip()
        if not val: continue
        match=re.fullmatch(r'([<>~=≤≥]*)\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?)',val)
        relation=(match[1] or '=') if match else 'unparseable'
        value=float(match[2]) if match else None
        exact=relation=='=' and value is not None and value>0 and math.isfinite(value)
        pa=9-math.log10(value) if exact else None
        # User requested all TYK2 measurements: retain explicitly annotated variants,
        # flag them, and report wild-type-only counts separately rather than silently excluding them.
        eligible=exact and bool(molcache[smi]) and nchain==1 and organism in ['Homo sapiens','Human','']
        records.append(dict(source='BindingDB',reaction_set_id=rid,monomer_id=r['BindingDB MonomerID'],ligand_name=r['BindingDB Ligand Name'],target_name=target,organism=organism,number_of_chains=nchain,explicit_mutant=mutant,uniprot='P29597',assay_ids=';'.join(assaykeys),assay_description=desc,domain=domain,domain_reason=reason,standard_type=kind,standard_relation=relation,value_nM=value,raw_value=val,pAffinity=pa,exact_value=exact,eligible_measurement=eligible,original_smiles=smi,model_smiles=molcache[smi],chembl_ids=r.get('ChEMBL ID of Ligand',''),source_tsv=r['source_tsv']))
df=pd.DataFrame(records); df.to_csv(ROOT/'activities_raw.csv',index=False,encoding='utf-8-sig')
exact=df[df.exact_value]; exact.to_csv(ROOT/'bindingdb_exact_values.csv',index=False,encoding='utf-8-sig')
eligible=df[df.eligible_measurement]
agg=[]
for (domain,smi),g in eligible.groupby(['domain','model_smiles']):
    agg.append(dict(domain=domain,model_smiles=smi,pAffinity=float(g.pAffinity.median()),n_measurements=len(g),n_explicit_mutant_measurements=int(g.explicit_mutant.sum()),pAffinity_min=float(g.pAffinity.min()),pAffinity_max=float(g.pAffinity.max()),monomer_ids=';'.join(sorted(set(g.monomer_id))),reaction_ids=';'.join(sorted(set(g.reaction_set_id))),types=';'.join(sorted(set(g.standard_type)))))
med=pd.DataFrame(agg); med.to_csv(ROOT/'molecule_medians.csv',index=False,encoding='utf-8-sig')
counts=dict(source='BindingDB linked TSV snapshot',tsv_rows=len(rows),unique_reaction_ids=len(ids),duplicate_reaction_rows=len(rows)-len(ids),activity_rows=len(df),exact_positive_activity_rows=len(exact),excluded_censored_or_invalid_value_rows=len(df)-len(exact),assay_description_mapped_reactions=len(mapping),assay_description_missing_reactions=len(ids)-len(mapping),other_rejections=dict(rejects),by_domain={d:dict(raw_activity_rows=int((df.domain==d).sum()),exact_activity_rows=int((exact.domain==d).sum()),eligible_measurement_rows=int((eligible.domain==d).sum()),unique_molecules=int((med.domain==d).sum())) for d in ['JH2','JH1','unknown']},source_completeness_note='All 18 linked TSV files downloaded. Their pre-generated snapshot has fewer rows than the live web index; not claimed to be current whole BindingDB.',training_eligibility='Exact positive measurements; RDKit parent+uncharged valid molecule; single-chain target; no explicit target mutation; human or unspecified organism',model_training_started=False)
counts['training_eligibility']='Exact positive measurements; valid RDKit parent+uncharged molecule; single-chain P29597; Homo sapiens/Human or unspecified organism. Explicit target variants retained and flagged, as no wild-type-only restriction was requested.'
for d in counts['by_domain']:
    sub=eligible[eligible.domain==d]
    counts['by_domain'][d]['explicit_mutant_measurement_rows']=int(sub.explicit_mutant.sum())
    counts['by_domain'][d]['wild_type_or_unspecified_unique_molecules']=int(sub[~sub.explicit_mutant].model_smiles.nunique())
(ROOT/'bindingdb_counts.json').write_text(json.dumps(counts,indent=2),encoding='utf-8')
print(json.dumps(counts,indent=2),flush=True)
