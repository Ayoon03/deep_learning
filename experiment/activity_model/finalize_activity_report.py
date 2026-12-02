"""Validate saved artifacts and write the self-contained Korean research audit."""
from pathlib import Path
import json, hashlib, csv, datetime
import numpy as np
import pandas as pd
import joblib
from rdkit import Chem, RDLogger
from model_features import features
from train_bindingdb import metrics as evaluate

ROOT=Path(__file__).resolve().parent
RDLogger.DisableLog('rdApp.warning')
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def write(name,obj): (ROOT/name).write_text(json.dumps(obj,indent=2,ensure_ascii=False),encoding='utf-8')

counts=json.loads((ROOT/'bindingdb_counts.json').read_text())
metrics=json.loads((ROOT/'metrics.json').read_text())
saved_predictions=pd.read_csv(ROOT/'predictions_all_splits.csv')
for model_name in metrics['domains']['JH2']['models']:
    test=saved_predictions[(saved_predictions.model==model_name)&(saved_predictions.split=='test')]
    subgroups={}
    for name,mask in [('WT_or_unspecified',test.n_explicit_mutant_measurements==0),
                      ('explicit_mutant_included',test.n_explicit_mutant_measurements>0)]:
        sub=test[mask]
        subgroups[name]=evaluate(sub.observed_pAffinity.to_numpy(),sub.predicted_pAffinity.to_numpy())
    metrics['domains']['JH2']['models'][model_name]['test_subgroups']=subgroups
write('metrics.json',metrics)
combined=json.loads((ROOT/'bindingdb_combined_manifest.json').read_text())
downloads=json.loads((ROOT/'bindingdb_download_manifest.json').read_text())
raw=pd.read_csv(ROOT/'activities_raw.csv',keep_default_na=False)
med=pd.read_csv(ROOT/'molecule_medians.csv')
split=pd.read_csv(ROOT/'jh2_scaffold_split.csv',keep_default_na=False)
bench=json.loads((ROOT/'benchmark_structures_and_membership.json').read_text())
assert all(digest(ROOT/r['file'])==r['sha256'] for r in downloads)
assert digest(ROOT/'bindingdb_P29597.tsv')==combined['sha256']
with (ROOT/'bindingdb_P29597.tsv').open(encoding='utf-8',newline='') as f:
    reader=csv.reader(f,delimiter='\t'); header=next(reader)
    assert len(header)==len(set(header))
    assert sum(1 for _ in reader)==4447
eligible=raw[raw.eligible_measurement]
assert set(eligible.standard_relation)=={'='}
assert (eligible.value_nM.astype(float)>0).all()
assert np.allclose(eligible.pAffinity.astype(float),9-np.log10(eligible.value_nM.astype(float)))
recalc=eligible.groupby(['domain','model_smiles']).pAffinity.apply(lambda x:np.median(x.astype(float)))
for row in med.itertuples(): assert abs(row.pAffinity-recalc.loc[(row.domain,row.model_smiles)])<1e-10
assert split.groupby('scaffold').split.nunique().max()==1
assert all(n>=20 for n in split.split.value_counts())
assert np.allclose(joblib.load(ROOT/'jh2_gradient_boosting.joblib').predict(features(split.model_smiles)),
                   pd.read_csv(ROOT/'predictions_all_splits.csv').query("model=='gradient_boosting'").predicted_pAffinity,atol=1e-8)
cache={s:Chem.MolToInchiKey(Chem.MolFromSmiles(s)) for s in raw.model_smiles.unique() if s}
keys=raw.model_smiles.map(cache).fillna('')
for b in bench:
    b['full_InChIKey_match_rows']=int((keys==b['InChIKey']).sum())
    b['InChIKey_connectivity_block_match_rows']=int((keys.str[:14]==b['InChIKey'][:14]).sum())
    assert b['full_InChIKey_match_rows']==b['exact_download_rows']
write('benchmark_structures_and_membership.json',bench)
relations=raw.standard_relation.value_counts().to_dict()
audit=dict(verified_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
    all_20_remote_file_sha256_verified=True,combined_sha256_verified=True,duplicate_headers=0,
    original_tsv_rows=4447,domain_tagged_rows=len(raw),relations=relations,
    exact_positive_rows=int(raw.exact_value.sum()),eligible_measurement_rows=len(eligible),
    excluded_exact_rows=dict(multichain_target=int((raw.exact_value & (raw.number_of_chains>1)).sum()),
                             invalid_structure=int((raw.exact_value & (raw.number_of_chains==1) & (raw.model_smiles=='')).sum())),
    pAffinity_formula_verified=True,per_domain_molecular_medians_verified=True,
    scaffold_cross_split_overlap=0,serialized_gradient_boosting_predictions_verified=True,
    endpoint_counts=raw.standard_type.value_counts().to_dict(),
    note='EC50 column was inspected; zero nonempty EC50 values in downloaded rows. Complex target measurements retained in raw/unknown but excluded from training.')
write('data_preparation_audit.json',audit)
pub=ROOT/'raw/deucravacitinib_pubchem.json'
write('benchmark_source_audit.json',dict(deucravacitinib=dict(
    url='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/deucravacitinib/property/IsomericSMILES,InChIKey/JSON',
    retrieved_utc_from_local_file_mtime=datetime.datetime.fromtimestamp(pub.stat().st_mtime,datetime.timezone.utc).isoformat(),
    sha256=digest(pub),crosscheck_url='https://gsrs.ncats.nih.gov/ginas/app/beta/substances/N0A21N6RAU'),
    TAK_279=dict(source_file='../receptor/8S9A_ZSB_A901.sdf',
                 sha256=digest(ROOT.parent/'receptor/8S9A_ZSB_A901.sdf'),
                 identity_verification_url='https://www.rcsb.org/ligand/ZSB',
                 InChIKey='BWINBHTTZLVXGT-NVXWUHKLSA-N')))
rows=['| 도메인 | 원시 활성 기록 | 정확한 양수 값 | 학습 가능 측정값 | 중앙값 집계 후 고유 분자 |',
      '|---|---:|---:|---:|---:|']
for domain,d in counts['by_domain'].items():
    rows.append(f"| {domain} | {d['raw_activity_rows']:,} | {d['exact_activity_rows']:,} | {d['eligible_measurement_rows']:,} | {d['unique_molecules']:,} |")
modelrows=['| JH2 모델 | 테스트 분자 | MAE | R² | Spearman |','|---|---:|---:|---:|---:|']
subgrouprows=['| 모델 | 테스트 하위 집합 | 분자 수 | MAE | R² | Spearman |','|---|---|---:|---:|---:|---:|']
for name,result in metrics['domains']['JH2']['models'].items():
    t=result['test']; modelrows.append(f"| {name} | {t['n']} | {t['MAE']:.4f} | {t['R2']:.4f} | {t['Spearman']:.4f} |")
    for subgroup,t in result['test_subgroups'].items():
        subgrouprows.append(f"| {name} | {subgroup} | {t['n']} | {t['MAE']:.4f} | {t['R2']:.4f} | {t['Spearman']:.4f} |")
brows=['| 기준 약물 | 모델 | 예측 pAffinity | 상위 비율 | 학습 포함 |','|---|---|---:|---:|---|']
for b in metrics['benchmarks']:
    brows.append(f"| {b['name']} | {b['model']} | {b['predicted_pAffinity']:.4f} | {b['top_percent']:.2f}% | 아니오 |")
mlp=json.loads((ROOT/'mlp_training_audit.json').read_text())
baseline=metrics['median_train_baseline']
text=f'''# TYK2 BindingDB 활성 예측 모델

2026-11-30. 대상은 인간 TYK2, UniProt **P29597**이다. 모든 결과물은 이 프로젝트의 `experiment/activity_model/`에 저장했다. JH2 447분자로 두 모델을 학습했고, JH1은 295분자로 300개 기준에 미달하여 학습하지 않았다. **JH2 데이터에는 V731I 변이체 측정값이 포함되며, WT/변이 미기재만 남기면 297분자이다. WT 전용 모델이 아니다.**

## ChEMBL에서 BindingDB로 변경한 이유

ChEMBL target ID를 하드코딩하지 않고 UniProt P29597 교차참조로 조회한 후 target 응답에서 accession·사람·single-protein을 검증했다(`target_resolution.json`). 이후 활성 API가 HTTP 500과 DNS 오류로 실패하여 전체 데이터를 확보하지 못했다(`collection.log`).

대안으로 디스크 여유와 예상 용량·시간을 확인·안내한 뒤 `chembl_downloader.download_extract_sqlite(version='37')`를 실행했지만, 공식 release 및 archived 경로 모두에서 `chembl_37_sqlite.tar.gz`를 확보하지 못했다. 실제 오류는 `sqlite_download_status.json`에 남겼다. 따라서 사용자 지시에 따라 BindingDB로 변경했다. **본 모델 데이터는 ChEMBL 37 데이터가 아니다.**

## 출처, 범위, 무결성

- [BindingDB P29597 조회](https://www.bindingdb.org/rwd/bind/ByUniProtids.jsp?uniprotids=P29597)
- [UniProt별 다운로드 색인](https://www.bindingdb.org/rwd/bind/ByUniProtids.jsp?anchor=P)에서 P29597에 연결된 TSV **18개**를 수집했다. 정확한 개별 URL은 `bindingdb_target_links.json` 및 `bindingdb_download_manifest.json`에 있다.
- `bindingdb_P29597.tsv`는 18개 원본을 연결한 **4,447행**의 파생 TSV다. `source_tsv`로 각 행의 원본 파일을 찾을 수 있다. 복합체에서 반복되는 chain 컬럼 이름에는 `[chain N]`을 붙여 모든 값을 보존했다. 원본은 `raw/bindingdb/`에 그대로 있다.
- 원본 수신 시각(UTC), URL, 최종 URL, SHA-256, 바이트 수는 `bindingdb_download_manifest.json`에 기록했다. 다운로드 시각 범위: {min(r['retrieved_utc'] for r in downloads)} ~ {max(r['retrieved_utc'] for r in downloads)}.
- 합본 SHA-256: `{combined['sha256']}`. 생성 시각과 병합 방식은 `bindingdb_combined_manifest.json`에 있다.
- **제공된 TSV는 미리 생성된 스냅샷이며 현재 웹 색인의 더 큰 전체 기록 수와 일치하지 않는다. 전체 최신 BindingDB를 확보했다고 해석하면 안 된다.**
- BindingDB HTTPS 인증서 검증이 만료 오류로 실패했다. 공개 자료를 받는 해당 요청에서만 인증서 검증을 해제했으며 manifest에 `tls_certificate_verified: false`로 남겼다. SHA-256은 수신 파일의 재현성 확인용이며 서버 진위를 별도로 증명하지는 않는다.
- 어세이 설명은 [202611 Assays TSV](https://www.bindingdb.org/rwd/bind/downloads/BindingDB_Assays_202611_tsv.zip)와 [reaction–assay 연결 TSV](https://www.bindingdb.org/rwd/bind/downloads/BindingDB_rsid_eaids_202611_tsv.zip)를 받아 연결했다. 4,447개 reaction 중 4,397개가 매핑되었고 50개는 설명이 없었다. 도메인이 확정된 JH2/JH1 기록에는 모두 설명이 있다.

## 정리 및 도메인 태깅

Ki, Kd, IC50, EC50의 nM 컬럼을 검사했다. 실제 비어 있지 않은 값은 IC50 2,806개, Ki 952개, Kd 689개, EC50 0개다. `>` 373개, `<` 415개(총 788개)는 원시 데이터에 보존하고 학습에서는 제외했다. 정확한 양수 값에만 `pAffinity = 9 - log10(value_nM)`를 적용했다.

타겟 이름과 연결된 어세이 설명을 함께 사용했다. `JH2` 또는 `pseudokinase`를 JH2로 판정하며, pseudokinase 전체 토큰을 가린 뒤 `kinase domain`을 검색해 문자열 중첩을 방지한다. 명시적 JH1과 JH2가 함께 있으면 불명으로 남긴다. JH1·catalytic/kinase domain은 JH1로 판정한다. 도메인 표현이 없는 경우 타겟명에 적힌 residue construct가 [UniProt P29597](https://www.uniprot.org/uniprotkb/P29597/entry)의 JH2(589–875) 또는 JH1(897–1176)을 포함하고 다른 도메인을 제외할 때만 construct 근거로 태깅했다. 단순히 TYK2 억제라는 설명만으로 JH2를 추정하지 않았다.

JH2 688개 중 683개는 명시적 JH2/pseudokinase 표현, 5개는 construct 근거다. JH1 414개 중 370개는 도메인 표현, 44개는 construct 근거다. 여러 타겟 체인의 복합체는 불명으로 유지하고 학습에서는 제외했다.

{chr(10).join(rows)}

정확한 값 3,659개 중 복합체 측정값 398개와 유효한 RDKit 구조를 만들 수 없는 측정값 28개를 추가로 제외했다. 학습 가능 측정값은 3,233개다. RDKit FragmentParent와 Uncharger로 염·전하를 정리하고 입체화학·동위원소를 보존한 canonical isomeric SMILES로 분자를 식별했다. **동일 도메인·동일 분자의 pAffinity 중앙값**으로 집계했으며 도메인 간에는 합치지 않았다. assay/endpoint/변이체 차이는 입력 특징에 넣지 않고 통합했으므로 예측값은 혼합된 실험 활성의 근사치다.

JH2에는 명시적 V731I 변이체 측정값 150개가 있다. 사용자가 WT만으로 제한하지 않았으므로 포함하되 `explicit_mutant`, `n_explicit_mutant_measurements`로 표시했다. 이를 제외하면 WT/변이 미기재 JH2는 **297분자**로 학습 기준에 못 미친다. unknown 1,606분자는 도메인별 모델 학습에 사용하지 않았다. JH1은 295분자로 학습을 건너뛰었으므로 JH2/JH1 선택성 예측은 아직 할 수 없다.

## 특징과 평가

Morgan 지문 radius 2, 2,048 bits, chirality 사용 + RDKit 물성 16개(총 2,064 특징)를 사용했다. 물성 목록·도구 버전은 `feature_schema.json`에 있다. 물성 StandardScaler는 train에서만 적합했다.

Bemis–Murcko scaffold 125개를 단위로 train **312**, validation **67**, test **68**분자로 나눴다. 큰 scaffold 그룹부터 배정하고 동률은 고정 seed 20261130의 hash 순서로 정했다. 분자를 무작위로 나누지 않았다. 동일 scaffold가 서로 다른 분할에 걸치는 경우는 **0**이다. 기준 약물의 scaffold는 존재할 경우 test로 예약했으며, 실제로는 두 기준 약물과 같은 scaffold가 JH2 데이터에 없었다.

그래디언트 부스팅은 depth 2/3 × estimators 100/300의 4개 후보를 validation MAE로만 선택했다. 선택값은 depth 3, estimators 300, learning_rate 0.03, min_samples_leaf 5다. MLP는 2064→256→64→1, ReLU, dropout 0.2, AdamW(lr 0.001, weight_decay 0.001), batch 64를 사용했다. validation MAE 조기 종료로 {mlp['best_epoch']} epoch의 가중치를 선택했다. 두 모델 모두 test를 모델 선택에 사용하지 않았고, 선택 후 train+validation 재학습도 하지 않았다.

MLP는 실제 **{mlp['GPU']}**, `{mlp['torch_version']}`, CUDA `{mlp['cuda_version']}`, `{mlp['actual_parameter_device']}`에서 학습했다. CPU fallback은 허용하지 않았다. `mlp_training_audit.json`에 학습 이력·장치·버전을 기록했다.

{chr(10).join(modelrows)}

전체 test 68개 중 변이체 측정 포함 분자가 45개, WT/변이 미기재 분자가 23개다. 따라서 전체 지표를 WT 전용 성능으로 해석하면 안 된다. 동일하게 학습한 모델의 test 하위 집합 결과를 별도로 기록했다(별도 재학습 없음).

{chr(10).join(subgrouprows)}

train 중앙값만 예측하는 기준선의 test MAE는 {baseline['MAE']:.4f}, R²는 {baseline['R2']:.4f}다. 한 번의 scaffold holdout 결과이므로 광범위한 일반화 성능으로 확정할 수 없다. `metrics.json`은 train/validation/test 지표를 모두 담고 있으며 산점도용 test 데이터는 `predicted_vs_observed.csv`에 있다.

## 기준 약물 검증

deucravacitinib은 [PubChem CID 134821691](https://pubchem.ncbi.nlm.nih.gov/compound/134821691)의 중수소 포함 구조를 받아 [NCATS GSRS](https://gsrs.ncats.nih.gov/ginas/app/beta/substances/N0A21N6RAU)의 InChIKey와 대조했다. TAK-279는 기존 8S9A ZSB 공결정 SDF를 사용하고 [RCSB ZSB](https://www.rcsb.org/ligand/ZSB)의 입체화학·InChIKey와 대조했다. 경로·해시는 `benchmark_source_audit.json`에 있다.

deucravacitinib은 다운로드 원시 자료에 **1개 기록**(monomer 50507816)으로 존재하지만, 해당 어세이·타겟 설명이 도메인을 지정하지 않아 **unknown**에 속한다. JH2 집계 데이터와 train/validation에는 들어가지 않았다. TAK-279는 이번 다운로드에 없으며 train/validation에도 없다. 정확한 구조, 전체 InChIKey, 동위원소·입체정보를 제외한 연결성 수준에서도 대조했다(`benchmark_structures_and_membership.json`).

{chr(10).join(brows)}

상위 비율은 **동일 모델이 예측한 JH2 test 68분자**를 기준으로 `100 × (기준 약물보다 높은 예측 수 + 0.5 × 동률 수) / 68`로 계산했다. 값이 작을수록 상위다. 데이터베이스 전체나 실제 실험 효능의 백분위가 아니다.

**두 약물을 모두 최상위로 예측한다는 검증 기대는 충족하지 못했다.** 특히 TAK-279의 학습 분자 최대 Morgan Tanimoto는 약 0.265로, 새로운 화학 골격의 예측 한계가 드러난다. 이는 낮은 순위에 대한 가능한 설명이며 원인으로 증명된 것은 아니다. 기대 순위를 맞추려고 태그·분할·모델을 수정하지 않았다. 도킹 후보의 최종 효능이나 선택성을 이 모델만으로 판단하면 안 된다.

## 파일과 재현

- 수집: `fetch_bindingdb.py`, 원본 `raw/bindingdb/`, 합본 `bindingdb_P29597.tsv`, 다운로드 manifest 2종.
- 정리: `prepare_bindingdb.py`, `activities_raw.csv`, `bindingdb_exact_values.csv`, `molecule_medians.csv`, `bindingdb_counts.json`, `data_preparation_audit.json`.
- 모델: `train_bindingdb.py`, `train_mlp_gpu.py`, `model_features.py`, `jh2_gradient_boosting.joblib`, `jh2_mlp.pt`, `jh2_preprocessor.joblib`, `feature_schema.json`.
- 평가: `jh2_scaffold_split.csv`, `metrics.json`, `predicted_vs_observed.csv`, `predictions_all_splits.csv`, `benchmark_predictions.csv`.
- `jh2_mlp.pt`를 사용할 때는 동일한 구조 정규화·특징·`jh2_preprocessor.joblib` 변환을 적용하고 checkpoint의 y_mean/y_std로 출력을 역변환해야 한다.

프로젝트 루트에서 순서대로 실행한다. 수집 스크립트는 내려받은 원본이 있으면 재사용한다. GPU Python 경로는 `train_bindingdb.py`에 기록되어 있다.

```powershell
python experiment/activity_model/fetch_bindingdb.py
python experiment/activity_model/prepare_bindingdb.py
python experiment/activity_model/train_bindingdb.py
python experiment/activity_model/finalize_activity_report.py
```
'''
(ROOT/'README.md').write_text(text,encoding='utf-8')
print(json.dumps(audit,indent=2))
