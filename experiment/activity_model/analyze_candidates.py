"""Audit chemistry/scaffold diversity and add regression scores to the 14,466 primary candidates.

Run with the original feature environment: python experiment/activity_model/analyze_candidates.py
CUDA inference uses the existing reinvent4 environment. No models are retrained.
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
import datetime
import hashlib
import json
import os
import subprocess
import time

import joblib
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from rdkit import Chem, DataStructs, RDLogger, rdBase
from rdkit.Chem import Descriptors, Draw
from rdkit.Chem.Scaffolds import MurckoScaffold
from model_features import GENERATOR, DESCRIPTORS, normalize
from enhancement_common import sha, write, GPU_PYTHON

BASE = Path(__file__).resolve().parent
OUT = BASE / 'candidate_analysis'
SOURCE = BASE / 'full_ro5_screen/ro5_activity_scores.parquet'
SCORE = 'jh2_mixed_classifier_score'
WT = 'jh2_wt_classifier_score'
SIM = 'max_tanimoto_jh2_447'
SIM_ALL = 'max_tanimoto_jh2_unknown_2053'
# Explicit operational metal list: alkali, alkaline earth, transition,
# lanthanide/actinide and post-transition metals. Metalloids are not automatically excluded.
METALS = {3,4,11,12,13,19,20,31,37,38,49,50,55,56,81,82,83,84,87,88,113,114,115,116}
METALS.update(range(21,31)); METALS.update(range(39,49))
METALS.update(range(57,81)); METALS.update(range(89,113))
SIMPLE_INORGANIC_CARBON = {
    'O=C=O', '[C-]#[O+]', 'O=C(O)O', 'O=C([O-])O', 'O=C([O-])[O-]',
    'C#N', '[C-]#N', '[C]', '[C-4]', 'S=C=S',
}
DRUG_FPS = []


def init_worker(drug_smiles=None):
    global DRUG_FPS
    RDLogger.DisableLog('rdApp.warning')
    DRUG_FPS = [GENERATOR.GetFingerprint(Chem.MolFromSmiles(s)) for s in (drug_smiles or [])]


def chemistry_block(records):
    output = []
    for source_row, source_smiles, model_smiles in records:
        source_mol = Chem.MolFromSmiles(source_smiles)
        mol = Chem.MolFromSmiles(model_smiles)
        if source_mol is None or mol is None:
            raise ValueError(f'Parse failure at source row {source_row}')
        elements = {a.GetAtomicNum() for a in source_mol.GetAtoms()}
        metal_symbols = sorted({a.GetSymbol() for a in source_mol.GetAtoms() if a.GetAtomicNum() in METALS})
        parent_metal_symbols = sorted({a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() in METALS})
        no_carbon = not any(a.GetAtomicNum() == 6 for a in mol.GetAtoms())
        fragments = [Chem.MolToSmiles(f, canonical=True) for f in Chem.GetMolFrags(mol, asMols=True)]
        carbon_frags = [s for s in fragments if any(a.GetAtomicNum() == 6 for a in Chem.MolFromSmiles(s).GetAtoms())]
        simple_inorganic_carbon = bool(carbon_frags) and all(s in SIMPLE_INORGANIC_CARBON for s in carbon_frags)
        reasons = []
        if metal_symbols: reasons.append('metal_in_source_structure')
        if no_carbon: reasons.append('carbon_free_parent')
        if simple_inorganic_carbon: reasons.append('simple_inorganic_carbon_parent')
        if 0 in elements: reasons.append('dummy_atom')
        for a in mol.GetAtoms(): a.SetIsotope(0)
        Chem.RemoveStereochemistry(mol)
        mol = Chem.RemoveHs(mol)
        bm = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
        output.append(dict(source_row_number=source_row, keep_organic=not reasons,
            exclusion_reason=';'.join(reasons), metal_elements=';'.join(metal_symbols),
            metal_elements_in_model_parent=';'.join(parent_metal_symbols),
            carbon_free_parent=no_carbon, simple_inorganic_carbon_parent=simple_inorganic_carbon,
            bm_scaffold=bm, acyclic=(bm == '')))
    return output


def feature_block(records):
    result = []
    for source_row, smiles in records:
        mol = Chem.MolFromSmiles(smiles)
        fp = GENERATOR.GetFingerprint(mol)  # One per candidate, reused for the drug similarities.
        bits = np.zeros(2048, dtype=np.float32)
        DataStructs.ConvertToNumpyArray(fp, bits)
        properties = np.array([getattr(Descriptors, name)(mol) for name in DESCRIPTORS], dtype=np.float32)
        result.append((source_row, np.concatenate([bits, properties]),
                       DataStructs.BulkTanimotoSimilarity(fp, DRUG_FPS)))
    return result


def save_parquet(frame, name):
    pq.write_table(pa.Table.from_pandas(frame, preserve_index=False), OUT / name, compression='zstd')


def threshold_summary(frame, threshold, previous_scaffolds=None):
    raw = frame[frame[SCORE] >= threshold]
    kept = raw[raw.keep_organic]
    counts = kept[~kept.acyclic].bm_scaffold.value_counts()
    keys = set(counts.index)
    return dict(threshold=threshold, molecules_before_exclusion=len(raw),
        excluded_molecules=len(raw)-len(kept), molecules_after_exclusion=len(kept),
        unique_parent_structures_after_exclusion=int(kept.model_smiles.nunique()),
        scaffold_types_before_exclusion=int(raw.loc[~raw.acyclic,'bm_scaffold'].nunique()),
        scaffold_types_after_exclusion=len(keys), acyclic_molecules_after_exclusion=int(kept.acyclic.sum()),
        new_scaffold_types_vs_previous_threshold=None if previous_scaffolds is None else len(keys-previous_scaffolds),
        singleton_scaffold_types=int((counts == 1).sum()),
        top_20_scaffold_molecules=int(counts.head(20).sum()),
        top_20_scaffold_fraction=float(counts.head(20).sum()/len(kept)),
        largest_scaffold_molecules=int(counts.max()) if len(counts) else 0), keys


def prepare():
    OUT.mkdir(exist_ok=True)
    signature = dict(source_sha256=sha(SOURCE), code_sha256=sha(Path(__file__)), rdkit=rdBase.rdkitVersion)
    checkpoint = OUT / 'preparation_audit.json'
    if checkpoint.exists():
        prior = json.loads(checkpoint.read_text(encoding='utf-8'))
        assert prior['signature'] == signature, 'Input/code changed; do not mix results'
        assert sha(OUT/'threshold_pool_audited.parquet') == prior['prepared_sha256']
        return pd.read_parquet(OUT/'threshold_pool_audited.parquet'), prior
    selected = []
    for batch in pq.ParquetFile(SOURCE).iter_batches(batch_size=50000):
        table = pa.Table.from_batches([batch])
        selected.append(table.filter(pc.greater_equal(table[SCORE], .01)))
    frame = pa.concat_tables(selected).to_pandas().sort_values('source_row_number').reset_index(drop=True)
    assert len(frame) == 128852 and (frame[SCORE] >= .1).sum() == 14466
    assert frame.source_row_number.is_unique and frame.chembl_id.is_unique
    records = list(frame[['source_row_number','canonical_smiles','model_smiles']].itertuples(index=False,name=None))
    results = []; start = time.perf_counter()
    with ProcessPoolExecutor(max_workers=8, initializer=init_worker) as pool:
        jobs = (records[i:i+256] for i in range(0,len(records),256))
        for block in pool.map(chemistry_block, jobs, buffersize=16):
            results.extend(block)
            if len(results) % 20480 == 0:
                print('CHEMISTRY', len(results), '/',len(frame), 'seconds',round(time.perf_counter()-start,1),flush=True)
    audit_columns = pd.DataFrame(results)
    assert frame.source_row_number.tolist() == audit_columns.source_row_number.tolist()
    frame = frame.merge(audit_columns,on='source_row_number',validate='one_to_one')
    save_parquet(frame,'threshold_pool_audited.parquet')
    audit = dict(signature=signature, rows=len(frame), completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        workers=8, source_read_batch_size=50000, all_source_and_model_structures_parse=True,
        original_scaffold_vs_recomputed_differences=int((frame.scaffold != frame.bm_scaffold).sum()),
        metal_atomic_numbers=sorted(METALS),
        metal_rule='Any listed metal in any ORIGINAL canonical_smiles fragment excludes the record, including metal counterions; no salt rescue',
        no_carbon_rule='Carbon-free model parent is excluded',
        simple_inorganic_carbon_SMILES=sorted(SIMPLE_INORGANIC_CARBON),
        metalloids='B, Si, Ge, As, Sb, Te are not automatically considered metals',
        scaffold_rule='RDKit Bemis-Murcko on existing normalized model_smiles; remove isotopes and stereochemistry; preserve heteroatoms and bond types',
        acyclic_rule='Empty scaffold reported separately, not counted as one scaffold type',
        prepared_sha256=sha(OUT/'threshold_pool_audited.parquet'), seconds=time.perf_counter()-start)
    write(checkpoint,audit)
    return frame,audit


def regress(frame):
    candidates = frame[frame[SCORE] >= .1].copy().reset_index(drop=True)
    drugs = json.loads((BASE/'benchmark_structures_and_membership.json').read_text(encoding='utf-8'))
    assert [d['name'] for d in drugs] == ['deucravacitinib','TAK-279']
    smiles = [normalize(d['smiles']) for d in drugs]
    inventory = json.loads((BASE/'model_review/model_inventory.json').read_text(encoding='utf-8'))
    entries = [r for r in inventory if r['task']=='regression']
    assert len(entries) == 6
    for entry in entries: assert sha(BASE/entry['checkpoint']) == entry['checkpoint_sha256']
    checkpoint = OUT/'regression_audit.json'
    if checkpoint.exists():
        audit = json.loads(checkpoint.read_text(encoding='utf-8'))
        assert audit['prepared_sha256'] == sha(OUT/'threshold_pool_audited.parquet')
        assert sha(OUT/'candidates_14466_with_regression.parquet') == audit['output_sha256']
        return pd.read_parquet(OUT/'candidates_14466_with_regression.parquet'),audit
    start=time.perf_counter(); records=list(candidates[['source_row_number','model_smiles']].itertuples(index=False,name=None))
    X=np.empty((len(records),2064),np.float32); similarities=np.empty((len(records),2),float); offset=0
    with ProcessPoolExecutor(max_workers=8,initializer=init_worker,initargs=(smiles,)) as pool:
        jobs=(records[i:i+128] for i in range(0,len(records),128))
        for block in pool.map(feature_block,jobs,buffersize=16):
            for source_row,features,sims in block:
                assert source_row == records[offset][0]
                X[offset]=features;similarities[offset]=sims;offset+=1
            if offset % 4096 == 0: print('REGRESSION_FEATURES',offset,'/',len(records),flush=True)
    assert offset == len(candidates) and np.isfinite(X).all()
    candidates['tanimoto_deucravacitinib']=similarities[:,0]
    candidates['tanimoto_TAK279']=similarities[:,1]
    candidates['max_tanimoto_two_benchmark_drugs']=similarities.max(axis=1)
    work=OUT/'_work';work.mkdir(exist_ok=True)
    regression_columns=[];artifacts=[]
    for e in entries:
        column=e['model_id']+'_pAffinity'; regression_columns.append(column)
        if e['algorithm']=='MLP':
            transformed=joblib.load(BASE/e['preprocessor']).transform(X).astype(np.float32)
            np.save(work/'scaled.npy',transformed)
            job=dict(mode='predict',name=e['model_id'],features=str(work/'scaled.npy'),
                checkpoint=str(BASE/e['checkpoint']),output=str(work/'predictions.npy'))
            write(work/'inference_job.json',[job])
            subprocess.run([GPU_PYTHON,'-u',str(BASE/'enhancement_gpu.py'),str(work/'inference_job.json')],
                check=True,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
            candidates[column]=np.load(work/'predictions.npy')
        else: candidates[column]=joblib.load(BASE/e['checkpoint']).predict(X)
        assert np.isfinite(candidates[column]).all()
        artifacts.append(dict(model_id=e['model_id'],score_column=column,checkpoint=e['checkpoint'],
            sha256=e['checkpoint_sha256'],fit_rows=e['fit_rows'],dataset_rows=e['dataset_rows'],
            preprocessor=e['preprocessor'],preprocessor_sha256=sha(BASE/e['preprocessor'])))
        print('REGRESSION_SCORED',e['model_id'],len(candidates),flush=True)
    # Cross-check predictions against independent existing inference output, where structures overlap.
    prior=pd.read_parquet(BASE/'model_review/all_model_scores.parquet')
    matched=candidates.merge(prior[['model_smiles']+[e['model_id'] for e in entries]],on='model_smiles')
    assert len(matched)>0
    prediction_checks=[]
    for e in entries:
        error=np.abs(matched[e['model_id']+'_pAffinity']-matched[e['model_id']])
        assert np.allclose(matched[e['model_id']+'_pAffinity'],matched[e['model_id']],rtol=1e-5,atol=1e-5)
        prediction_checks.append(dict(model=e['model_id'],overlap_rows=len(matched),max_absolute_difference=float(error.max())))
    save_parquet(candidates,'candidates_14466_with_regression.parquet')
    save_parquet(candidates[candidates.keep_organic],'organic_candidates_with_regression.parquet')
    save_parquet(candidates[~candidates.keep_organic],'excluded_candidates.parquet')
    gpu = subprocess.run([GPU_PYTHON,'-c',"import torch,json; print(json.dumps({'torch':torch.__version__,'GPU':torch.cuda.get_device_name(0),'CUDA':torch.version.cuda}))"],
        capture_output=True,text=True,check=True,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
    audit=dict(rows=len(candidates),retained_rows=int(candidates.keep_organic.sum()),regression_columns=regression_columns,
        models=artifacts,MLP_device=json.loads(gpu.stdout),retrained=False,
        scoring_scope='Only the original 14,466 primary candidates, including flagged exclusions for full traceability',
        predicted_quantity='pAffinity = 9-log10(affinity_nM); mixed Ki/Kd/IC50/EC50, not a pure IC50 prediction',
        primary_score_unchanged=SCORE, WT_is_crosscheck_only=True,
        feature_generation_rows=len(X),Morgan_calls=len(X),feature_matrix_bytes=X.nbytes,
        feature_order='Morgan 2048 + 16 RDKit descriptors; original saved preprocessors used for MLP',
        existing_prediction_agreement=prediction_checks,
        benchmark_similarity=dict(names=[d['name'] for d in drugs],normalized_smiles=smiles,
            Morgan_radius=2,bits=2048,includeChirality=True),
        prepared_sha256=sha(OUT/'threshold_pool_audited.parquet'),
        output_sha256=sha(OUT/'candidates_14466_with_regression.parquet'),seconds=time.perf_counter()-start)
    write(checkpoint,audit)
    # Temporary features are reproducible; keep only compact scores/metadata as requested.
    for path in [work/'scaled.npy',work/'predictions.npy']:
        assert path.resolve().parent == work.resolve()
        if path.exists(): path.unlink()
    return candidates,audit


def plots(kept,top,thresholds):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from matplotlib.patches import Rectangle
    plt.rcParams.update({'font.family':'Malgun Gothic','font.size':10,'axes.unicode_minus':False,'pdf.fonttype':42})
    comparisons=[(SIM,'JH2 활성 447개'),(SIM_ALL,'JH2 + 불명 2,053개'),('max_tanimoto_two_benchmark_drugs','deucravacitinib · TAK-279')]
    fig,axes=plt.subplots(1,3,figsize=(15,4.8),layout='constrained')
    bins=[]
    for ax,(column,label) in zip(axes,comparisons):
        h,xe,ye=np.histogram2d(kept[column],kept[SCORE],bins=[np.linspace(0,1,51),np.linspace(.1,1,46)])
        assert int(h.sum()) == len(kept)
        mesh=ax.pcolormesh(xe,ye,np.ma.masked_equal(h.T,0),cmap='viridis',norm=LogNorm(vmin=1,vmax=max(2,h.max())),rasterized=True)
        n=int(((kept[column]<.4)&(kept[SCORE]>=.5)).sum())
        ax.add_patch(Rectangle((0,.5),.4,.5,fill=False,edgecolor='#D55E00',linewidth=2))
        ax.axvline(.4,color='#D55E00',linestyle='--',linewidth=1)
        ax.axhline(.5,color='#D55E00',linestyle='--',linewidth=1)
        ax.set(xlim=(0,1),ylim=(.1,1),xlabel='최대 Morgan Tanimoto 유사도',ylabel='혼합 MLP 분류 점수',title=f'{label}\n점수 ≥ 0.5 · 유사도 < 0.4: {n:,}개')
        fig.colorbar(mesh,ax=ax,label='분자 수 (로그 색상)')
        for i,j in zip(*np.nonzero(h)):
            bins.append(dict(similarity_reference=column,x_left=xe[i],x_right=xe[i+1],y_bottom=ye[j],y_top=ye[j+1],molecules=int(h[i,j])))
    fig.suptitle(f'금속·무기 제외 후 주 후보 {len(kept):,}개 — 전체 행의 2차원 분포',fontsize=14)
    fig.savefig(OUT/'score_similarity_distribution.png',dpi=200)
    fig.savefig(OUT/'score_similarity_distribution.pdf')
    plt.close(fig)
    save_parquet(pd.DataFrame(bins),'score_similarity_density_bins.parquet')
    molecules=[Chem.MolFromSmiles(s) for s in top.bm_scaffold]
    legends=[f"{r.scaffold_id} | n={r.molecules:,}" for r in top.itertuples()]
    svg=Draw.MolsToGridImage(molecules,molsPerRow=4,subImgSize=(370,270),legends=legends,useSVG=True)
    (OUT/'top20_scaffold_structures.svg').write_text(svg,encoding='utf-8')
    png=Draw.MolsToGridImage(molecules,molsPerRow=4,subImgSize=(370,270),legends=legends)
    png.save(OUT/'top20_scaffold_structures.png')
    fig,ax=plt.subplots(figsize=(8,8),layout='constrained')
    ax.barh(top.scaffold_id[::-1],top.molecules[::-1],color='#0072B2')
    for y,n in enumerate(top.molecules[::-1]): ax.text(n+1,y,f'{n:,}',va='center')
    ax.set(xlabel='분자 수',title='금속·무기 제외 후 Bemis–Murcko 골격 상위 20개',xlim=(0,top.molecules.max()*1.15))
    fig.savefig(OUT/'top20_scaffold_counts.png',dpi=180)
    fig.savefig(OUT/'top20_scaffold_counts.pdf');plt.close(fig)


def report(frame,candidates,prep,regression):
    thresholds=[];previous=None
    for t in [.1,.05,.01]:
        result,previous=threshold_summary(frame,t,previous)
        thresholds.append(result)
    write(OUT/'threshold_diversity.json',thresholds)
    save_parquet(pd.DataFrame(thresholds),'threshold_diversity.parquet')
    kept=candidates[candidates.keep_organic].copy()
    counts=kept[~kept.acyclic].groupby('bm_scaffold').agg(molecules=('chembl_id','size'),
        unique_model_structures=('model_smiles','nunique'),max_primary_score=(SCORE,'max'),median_primary_score=(SCORE,'median')).reset_index()
    counts=counts.sort_values(['molecules','bm_scaffold'],ascending=[False,True]).reset_index(drop=True)
    counts.insert(0,'scaffold_id',[f'BM{i:05d}' for i in range(1,len(counts)+1)])
    counts['fraction_of_retained_candidates']=counts.molecules/len(kept)
    representatives=kept.sort_values([SCORE,'chembl_id'],ascending=[False,True]).drop_duplicates('bm_scaffold')
    counts=counts.merge(representatives[['bm_scaffold','chembl_id','model_smiles']].rename(columns={
        'chembl_id':'representative_chembl_id','model_smiles':'representative_model_smiles'}),on='bm_scaffold',validate='one_to_one')
    top=counts.head(20)
    save_parquet(counts,'scaffold_counts.parquet');save_parquet(top,'top20_scaffolds.parquet')
    top.to_csv(OUT/'top20_scaffolds.tsv',sep='\t',index=False,encoding='utf-8-sig')
    kept=kept.merge(counts[['bm_scaffold','scaffold_id']],on='bm_scaffold',how='left',validate='many_to_one')
    save_parquet(kept,'organic_candidates_with_regression.parquet')
    novelty=[]
    for population,sub in [('primary_before_exclusion',candidates),('primary_after_exclusion',kept)]:
        for sim in [SIM,SIM_ALL,'max_tanimoto_two_benchmark_drugs']:
            selected=sub[(sub[SCORE]>=.5)&(sub[sim]<.4)]
            novelty.append(dict(population=population,similarity_reference=sim,population_n=len(sub),
                score_at_least=.5,similarity_below=.4,count=len(selected),
                scaffold_types=int(selected.loc[~selected.acyclic,'bm_scaffold'].nunique())))
            if population=='primary_after_exclusion':
                suffix={SIM:'JH2_447',SIM_ALL:'JH2_unknown_2053','max_tanimoto_two_benchmark_drugs':'two_drugs'}[sim]
                save_parquet(selected,f'high_score_low_similarity_{suffix}.parquet')
    write(OUT/'high_score_low_similarity_counts.json',novelty)
    metals=Counter(x for s in candidates.loc[~candidates.keep_organic,'metal_elements'] for x in s.split(';') if x)
    reasons=candidates.loc[~candidates.keep_organic,'exclusion_reason'].value_counts().to_dict()
    both_before=int((candidates[WT]>=.1).sum());both_after=int((kept[WT]>=.1).sum())
    assert both_before==13940
    assert len(kept)+int((~candidates.keep_organic).sum())==14466
    assert counts.molecules.sum()+int(kept.acyclic.sum())==len(kept)
    assert len(counts)==thresholds[0]['scaffold_types_after_exclusion']
    plots(kept,top,thresholds)
    summary=dict(primary_filter='mixed MLP >= 0.1',primary_before=len(candidates),primary_excluded=int((~candidates.keep_organic).sum()),
        primary_retained=len(kept),exclusion_reason_counts=reasons,excluded_metal_element_counts=dict(metals),
        both_classifiers_ge_0_1_before_exclusion=both_before,both_classifiers_ge_0_1_after_exclusion=both_after,
        WT_role='Report-only cross-check, not an independent validation or an inclusion requirement',
        threshold_diversity=thresholds,high_score_low_similarity=novelty,
        regression_rows=len(candidates),regression_models=len(regression['models']),no_retraining=True,
        top20=top[['scaffold_id','molecules','representative_chembl_id','bm_scaffold']].to_dict(orient='records'))
    write(OUT/'summary.json',summary)
    rows=['| 혼합 임계값 ≥ | 제외 전 분자 | 제외 | 남은 분자 | 제외 전 골격 | 남은 골격 | 무고리 분자 | 상위 20 골격 비중 |',
          '|---:|---:|---:|---:|---:|---:|---:|---:|']
    for r in thresholds:
        rows.append(f"| {r['threshold']:.2f} | {r['molecules_before_exclusion']:,} | {r['excluded_molecules']:,} | {r['molecules_after_exclusion']:,} | {r['scaffold_types_before_exclusion']:,} | {r['scaffold_types_after_exclusion']:,} | {r['acyclic_molecules_after_exclusion']:,} | {r['top_20_scaffold_fraction']:.2%} |")
    top_rows=['| ID | 분자 수 | 대표 ChEMBL | 골격 SMILES |','|---|---:|---|---|']
    for r in top.itertuples():top_rows.append(f'| {r.scaffold_id} | {r.molecules:,} | {r.representative_chembl_id} | `{r.bm_scaffold}` |')
    novelty_rows=['| 대상 | 유사도 참조 | 점수 ≥ 0.5 · Tanimoto < 0.4 |','|---|---|---:|']
    for r in novelty:novelty_rows.append(f"| {r['population']} | {r['similarity_reference']} | {r['count']:,} |")
    text=f'''# 주 후보 화학 필터·골격 다양성·유사도·회귀 분석

주 후보는 사용자가 확정한 **혼합 MLP ≥ 0.1인 14,466개**다. 혼합 점수를 주 점수로 유지한다. 두 분류기 모두 ≥ 0.1인 **{both_before:,}개**는 보고용 교차 확인 수치이며 독립 검증이나 추가 포함 조건이 아니다. 금속·무기 제외 후 동시 통과는 {both_after:,}개다.

## 금속·무기 제외

14,466개 중 **{summary['primary_excluded']:,}개 제외**, **{len(kept):,}개 유지**. 사유 조합별 건수: `{json.dumps(reasons,ensure_ascii=False)}`. 금속 원소별 포함 기록 수(중복 가능): `{json.dumps(dict(metals))}`.

원본 canonical_smiles의 모든 조각에서 preparation_audit.json에 열거한 금속 원소가 하나라도 검출되면 제외한다. 따라서 Na 등 금속 반대이온만 있는 염도 제외하며, 염을 떼어 구조를 구제하지 않는다. 탄소가 없는 모델 부모 구조, 열거한 단순 무기 탄소 구조도 제외한다. B/Si/Ge/As/Sb/Te는 자동 금속 제외 대상이 아니다. 이 명시적 규칙을 세 임계값에 동일하게 적용했다. 제외는 파생 후보 파일에만 적용하며 원본 전수 채점 파일은 보존한다.

## 임계값별 Bemis–Murcko 다양성

{chr(10).join(rows)}

골격은 기존 모델 입력의 표준화된 부모 구조에서 RDKit Bemis–Murcko로 다시 계산했다. 동위원소·입체화학은 제거하고 원자 종류·결합 차수는 유지한다(탄소로 통일하는 generic scaffold가 아님). 고리가 없어 빈 골격인 분자는 별도 집계하고 골격 종류 수에서는 제외한다. 분자 수는 ChEMBL 후보 기록 수이며 정규화 후 중복되는 부모 구조 수는 threshold_diversity 파일에서 따로 확인할 수 있다. 골격 수만으로 화학적 거리나 활성 다양성을 보장하지는 않는다.

## 주 후보 상위 20개 골격

{chr(10).join(top_rows)}

골격 ID는 이 주 후보 집합의 빈도순 ID이며 TSV/Parquet/그림에서 공통이다. 대표 ChEMBL ID는 각 골격에서 혼합 점수가 가장 높은 분자다. [구조 그림](top20_scaffold_structures.png), [벡터 구조 그림](top20_scaffold_structures.svg), [개수 그래프](top20_scaffold_counts.png), [전체 골격 집계](scaffold_counts.parquet).

## 점수와 유사도

{chr(10).join(novelty_rows)}

주 유사도는 알려진 JH2 활성 447개에 대한 최대 Morgan Tanimoto다. 2,053개 참조(JH2+불명)와 두 약물(deucravacitinib/TAK-279) 기준도 별도 열과 패널에 표시했다. 447개는 모두 승인 약물이 아니므로 '기존 약'과 동일시하지 않는다. 원래 447/2,053개 유사도는 재계산하지 않고 검증된 기존 열을 그대로 사용했다. 두 약물 기준은 기존 모델과 동일한 Morgan 반지름 2·2048비트·입체화학 포함 조건이다. **주 점수 ≥ 0.5, 유사도 < 0.4**를 정확히 적용했으며 원소 제외 전후 건수도 모두 남겼다.

[2차원 분포 PNG](score_similarity_distribution.png), [PDF](score_similarity_distribution.pdf). 표본 추출 없이 남은 주 후보 전체를 2차원 빈도 격자로 표시한다. 로그 색상은 격자별 분자 수다. 저유사도·고점수 영역은 주황색 상자로 표시한다. 모델과 유사도는 같은 Morgan 정보를 사용하므로 독립적인 실험 근거는 아니다. 낮은 유사도는 모델의 외삽 위험도 함께 뜻한다.

## 회귀 점수 추가

14,466개에만 기존 **혼합 JH2·WT JH2·JH1 × 그래디언트 부스팅·MLP = 6개 회귀 모델**의 예측을 추가했다. 재학습은 하지 않았다. MLP는 `{regression['MLP_device']['GPU']}` GPU에서 추론했다. 모든 회귀 열은 `_pAffinity`로 끝나며 `9-log10(값_nM)` 단위다. 서로 다른 Ki/Kd/IC50/EC50를 합친 예측이므로 특정 IC50의 실측이나 직접적인 JH2/JH1 선택성 확정치로 해석하지 않는다. 사용 모델·학습 건수·SHA-256·전처리기는 regression_audit.json에 기록했다.

- `candidates_14466_with_regression.parquet`: 제외 사유를 포함한 원래 14,466개 전체 + 회귀 6열 + 약물 유사도
- `organic_candidates_with_regression.parquet`: 제외 후 후보 + 골격 ID + 위 점수
- `excluded_candidates.parquet`: 제외 목록과 사유
- `threshold_pool_audited.parquet`: 혼합 ≥ 0.01의 전체 후보와 화학 필터·골격 정보(이 확대 집합에는 회귀를 추가하지 않음)
- `high_score_low_similarity_*.parquet`: 참조 집합별 고점수·저유사도 후보
- `threshold_diversity.json/.parquet`, `scaffold_counts.parquet`, `top20_scaffolds.tsv/.parquet`: 집계

원래 250만 개 분류 점수와 모델 가중치는 그대로 유지했다. 기존 검증 예측과 겹치는 분자에서 회귀 6개 예측이 허용 오차 이내로 일치하는지 확인했다. 코드 재실행: `python experiment/activity_model/analyze_candidates.py`.

## 방법 및 소프트웨어 출처

- RDKit {rdBase.rdkitVersion}, [공식 MurckoScaffold API](https://www.rdkit.org/docs/source/rdkit.Chem.Scaffolds.MurckoScaffold.html).
- RDKit 및 Matplotlib Scientific Agent Skills 절차를 사용했다. Kassis, T., Agarwal, V., He, Y., Patel, D., & Brueckner, A. M. (2026). Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents. [arXiv:2609.00065](https://doi.org/10.48550/arXiv.2609.00065). 서지 정보는 2026-11-30 arXiv 기록(v2)에서 확인했다.
'''
    (OUT/'README.md').write_text(text,encoding='utf-8')
    # The previous policy's null cutoff is now superseded by the user's explicit primary set.
    policy_path=BASE/'screening_policy.json';policy=json.loads(policy_path.read_text(encoding='utf-8'))
    policy.update(selected_primary_threshold=.1,selected_cross_check_threshold=None,
        cross_check_reporting_threshold=.1,primary_threshold_basis='Explicit user confirmation: mixed MLP >=0.1, 14,466 primary candidates',
        candidate_chemistry_filter='candidate_analysis/preparation_audit.json',
        both_pass_is_independent_validation=False,additional_threshold_diversity=[.1,.05,.01])
    write(policy_path,policy)
    report_path=BASE/'README.md';old=report_path.read_text(encoding='utf-8')
    marker='<!-- candidate-analysis-update -->'
    if marker not in old:
        report_path.write_text(marker+'\n최신 후보 분석: 혼합 MLP ≥ 0.1인 14,466개를 주 후보로 확정했다. WT는 보고용 교차 확인이며 독립 검증이 아니다. 금속·무기 제외, 3개 임계값 골격 다양성, 상위 20 골격, 점수–유사도와 회귀 6개 점수는 [candidate_analysis/README.md](candidate_analysis/README.md)에 있다. 아래 이전 기록의 미확정 임계값 표현은 과거 상태다.\n\n'+old,encoding='utf-8')
    verification=dict(source_sha256_unchanged=sha(SOURCE)==prep['signature']['source_sha256'],
        primary_rows=14466,scaffold_count_sum_matches_retained=True,all_scores_finite=True,
        all_six_regressions_agree_with_existing_overlap=True,regression_only_on_primary_14466=True,
        no_source_or_model_changes=True,all_plot_bin_counts_equal_retained_n=True,
        output_sha256={p.name:sha(p) for p in OUT.iterdir() if p.is_file() and p.name!='verification_audit.json'})
    assert verification['source_sha256_unchanged']
    write(OUT/'verification_audit.json',verification)
    print('RESULT',json.dumps({k:v for k,v in summary.items() if k!='top20'},ensure_ascii=False),flush=True)
    print('TOP20',top[['scaffold_id','molecules','representative_chembl_id']].to_string(index=False),flush=True)


def main():
    frame,prep=prepare()
    print('PREPARATION_COMPLETE',len(frame),flush=True)
    candidates,audit=regress(frame)
    report(frame,candidates,prep,audit)


if __name__ == '__main__':
    main()
