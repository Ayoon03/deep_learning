"""Sample independent ChEMBL background pools and preserve original JH2 folds."""
import csv,json,datetime,collections
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from rdkit import Chem,RDLogger
from model_features import normalize,no_isotope_stereo,scaffold,features
from enhancement_common import BASE,OUT,SEED,write,sha,assign_split

def sample_worker(row):
    RDLogger.DisableLog('rdApp.*')
    number,cid,smi=row
    try:
        s=normalize(smi)
        if Chem.MolFromSmiles(s).GetNumHeavyAtoms()==0: raise ValueError('no heavy atoms')
        return dict(row_number=number,chembl_id=cid,original_smiles=smi,model_smiles=s,
                    family=no_isotope_stereo(s),scaffold=scaffold(s)),features([s])[0],None
    except Exception as exc: return None,None,type(exc).__name__

def main():
    # Preserve the earlier report before any new metrics are added.
    for name in ['metrics.json','README.md']:
        dest=OUT/('original_'+name)
        if not dest.exists(): dest.write_bytes((BASE/name).read_bytes())
    source=BASE.parents[1]/'chembl_37_id_smiles.txt'
    expected=2897819; rng=np.random.default_rng(SEED)
    proposed=rng.choice(expected,size=12000,replace=False)
    wanted=set(proposed.tolist()); found={}
    with source.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f,delimiter='\t')
        for i,row in enumerate(reader):
            if i in wanted: found[i]=(i+1,row['chembl_id'],row['smiles'])
    assert i+1==expected and len(found)==len(proposed)
    raw=pd.read_csv(BASE/'activities_raw.csv',keep_default_na=False)
    benchmarks=json.loads((BASE/'benchmark_structures_and_membership.json').read_text(encoding='utf-8'))
    forbidden={no_isotope_stereo(s) for s in set(raw.model_smiles) if s}
    forbidden.update(no_isotope_stereo(b['smiles']) for b in benchmarks)
    seen=set(); rows=[]; X=[]; rejected=collections.Counter()
    with ProcessPoolExecutor(max_workers=6) as pool:
        for record,x,error in pool.map(sample_worker,[found[int(i)] for i in proposed],chunksize=20):
            if error: rejected['invalid_structure_or_features']+=1; continue
            if record['family'] in forbidden: rejected['known_TYK2_or_benchmark_identity']+=1; continue
            if record['family'] in seen: rejected['duplicate_connectivity']+=1; continue
            seen.add(record['family']); rows.append(record); X.append(x)
            if len(rows)%1000==0: print('BACKGROUND_PREPARED',len(rows),flush=True)
            if len(rows)==9500: break
    assert len(rows)==9500
    bg=pd.DataFrame(rows); bg['pool']=['classifier_background']*4500+['evaluation_background']*5000
    bg['label']=0; bg['label_source']='assumed inactive; activity untested'
    bg.to_csv(OUT/'chembl_background_9500.csv',index=False,encoding='utf-8-sig')
    np.save(OUT/'background_features.npy',np.asarray(X,dtype=np.float32))
    bg.iloc[:4500].to_csv(OUT/'classifier_background_4500.csv',index=False,encoding='utf-8-sig')
    bg.iloc[4500:].to_csv(OUT/'evaluation_background_5000.csv',index=False,encoding='utf-8-sig')
    old=pd.read_csv(BASE/'jh2_scaffold_split.csv',keep_default_na=False)
    old['label']=1; old['chembl_id']=''; old['label_source']='BindingDB JH2 record; no potency cutoff'
    old['family']=old.model_smiles.map(no_isotope_stereo)
    old.to_csv(OUT/'jh2_mixed_regression.csv',index=False,encoding='utf-8-sig')
    oldX=features(old.model_smiles)
    np.save(OUT/'jh2_mixed_regression_features.npy',oldX)
    wt=old[old.n_explicit_mutant_measurements==0].reset_index(drop=True)
    assert len(old)==447 and len(wt)==297
    wt.to_csv(OUT/'jh2_wt_regression.csv',index=False,encoding='utf-8-sig')
    np.save(OUT/'jh2_wt_regression_features.npy',features(wt.model_smiles))
    allmed=pd.read_csv(BASE/'molecule_medians.csv',keep_default_na=False)
    jh1=allmed[allmed.domain=='JH1'].reset_index(drop=True); assert len(jh1)==295
    jh1['scaffold']=jh1.model_smiles.map(scaffold); jh1['split']=assign_split(jh1)
    jh1.to_csv(OUT/'jh1_regression.csv',index=False,encoding='utf-8-sig')
    np.save(OUT/'jh1_regression_features.npy',features(jh1.model_smiles))
    # All class models use the SAME scaffold assignment; WT merely drops variant positives.
    classification=pd.concat([old,bg.iloc[:4500]],ignore_index=True)
    locks=dict(zip(old.scaffold,old.split)); classification['split']=assign_split(classification,locks)
    assert classification.groupby('scaffold').split.nunique().max()==1
    assert classification.iloc[:447].split.tolist()==old.split.tolist()
    classification.to_csv(OUT/'jh2_mixed_classifier.csv',index=False,encoding='utf-8-sig')
    cx=np.concatenate([oldX,np.asarray(X[:4500])]).astype(np.float32)
    np.save(OUT/'jh2_mixed_classifier_features.npy',cx)
    keep=(classification.label==0)|(classification.n_explicit_mutant_measurements.fillna(0)==0)
    cw=classification[keep].reset_index(drop=True)
    cw.to_csv(OUT/'jh2_wt_classifier.csv',index=False,encoding='utf-8-sig')
    np.save(OUT/'jh2_wt_classifier_features.npy',cx[keep])
    counts={}
    for name,d in [('jh2_mixed_classifier',classification),('jh2_wt_classifier',cw),('jh1_regression',jh1),('jh2_wt_regression',wt)]:
        counts[name]=d.groupby('split').size().to_dict()
        if 'label' in d: counts[name]['positives']=d.groupby('split').label.sum().astype(int).to_dict()
    write(OUT/'sampling_audit.json',dict(created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        source_file=str(source),source_sha256=sha(source),source_rows=expected,
        seed=SEED,algorithm='uniform unique row indices in random order; reject invalid/known/duplicate connectivity; no property matching',
        source_download_note='Existing project ChEMBL 37 chemreps-derived TSV; not redownloaded',
        evaluation_background_n=5000,classifier_background_n=4500,pool_identity_overlap=0,
        known_identity_exclusions='All available BindingDB TYK2 molecules plus both benchmark drugs; stereo/isotope-free canonical connectivity',
        rejections=dict(rejected),dataset_counts=counts,
        positive_pAffinity_below_6=int((old.pAffinity<6).sum()),
        WT_definition='Exclude all explicit V731I measurements; remaining 297 are WT or no variant stated, not all experimentally verified WT',
        limitations=['Random background is not experimentally confirmed inactive','BindingDB positive group includes weak measured binders without potency threshold']))
    print('PREPARATION_COMPLETE',json.dumps(counts),flush=True)

if __name__=='__main__': main()
