"""Combine prediction outputs with strict ID/structure alignment; apply no filters."""
from pathlib import Path
import datetime,hashlib,json
import numpy as np
import pandas as pd

BASE=Path(__file__).resolve().parent

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()

def main():
    original=BASE/'activity_model/candidate_analysis/organic_candidates_with_regression.parquet'
    admet_file=BASE/'admet_ai/candidates_14322_admet.parquet'
    sol_file=BASE/'solubility/solubility_predictions.parquet'
    source=pd.read_parquet(original);admet=pd.read_parquet(admet_file);sol=pd.read_parquet(sol_file)
    for other in [admet,sol]:
        assert len(other)==14322 and other.chembl_id.is_unique
        assert other.chembl_id.tolist()==source.chembl_id.tolist()
        assert other.model_smiles.tolist()==source.model_smiles.tolist()
        assert other.source_row_number.tolist()==source.source_row_number.tolist()
    # The full source must survive unchanged, including mixed/WT activity and prior regressions.
    pd.testing.assert_frame_equal(source,admet[source.columns],check_dtype=True)
    result=admet.merge(sol[['chembl_id','pred_logS']],on='chembl_id',how='left',validate='one_to_one',sort=False)
    metadata=pd.read_csv(BASE/'admet_ai/endpoint_metadata_upstream.csv')
    added=list(metadata.id)+[p+'_drugbank_approved_percentile' for p in metadata.id]+['pred_logS']
    assert len(added)==105 and np.isfinite(result[added].to_numpy()).all()
    directions=pd.read_csv(BASE/'admet_ai/endpoint_directions.tsv',sep='\t')
    assert set(directions.endpoint)==set(metadata.id) and len(directions)==52
    assert not directions.filter_applied.any()
    output=BASE/'candidates_14322_all_predictions.parquet'
    result.to_parquet(output,index=False,compression='zstd')
    s=json.loads((BASE/'solubility/metrics.json').read_text(encoding='utf-8'))
    a=json.loads((BASE/'admet_ai/prediction_audit.json').read_text(encoding='utf-8'))
    r=json.loads((BASE/'reinvent4_check/installation_audit.json').read_text(encoding='utf-8'))
    assert sha(original)==s['candidate_source_sha256']==a['signature']['input_sha256']
    assert sha(BASE.parent/'predict.py')==s['source_predict_sha256']
    assert sha(BASE.parent/'delaney-processed.csv')==s['source_data_sha256']
    audit=dict(completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),rows=len(result),columns=len(result.columns),
        new_prediction_columns=105,all_original_columns_unchanged=True,no_row_filtering=True,
        exact_id_order_and_model_smiles_match=True,missing_or_nonfinite_new_values=0,
        solubility_MAE=s['MAE'],reference_MAE=.70,solubility_difference=s['difference_from_reference'],
        admet_version=a['signature']['versions']['admet-ai'],ADMET_endpoints=41,RDKit_properties=11,DrugBank_percentiles=52,
        direction_table_covers_all_outputs=True,REINVENT_version=r['versions']['reinvent'],
        REINVENT_GPU_recognized=r['versions']['cuda_available'],REINVENT_new_download_succeeded=r['fresh_online_prior_download_succeeded'],
        REINVENT_local_prior_available=r['prior_local_available'],REINVENT_prior_matches_official_checksum=r['local_prior_verified_against_official_metadata'],
        REINVENT_not_run=r['generated_molecules']==0 and not r['training_run'] and not r['sampling_run'],
        source_sha256=sha(original),output_sha256=sha(output),
        artifact_sha256={str(p.relative_to(BASE)):sha(p) for p in [admet_file,sol_file,BASE/'solubility/metrics.json',
            BASE/'admet_ai/prediction_audit.json',BASE/'admet_ai/endpoint_directions.tsv',BASE/'reinvent4_check/installation_audit.json']})
    (BASE/'prediction_models_audit.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding='utf-8')
    doc=f'''# 재도킹 전 예측 모델 준비

주 후보 **14,322개 전부**에 용해도와 ADMET 예측을 추가했다. 이번 단계의 **필터링은 0건**이며 모든 ID·SMILES·기존 점수 열을 유지했다. REINVENT는 설치/파일 준비 점검만 수행했다.

통합 결과: **[candidates_14322_all_predictions.parquet](candidates_14322_all_predictions.parquet)** — {len(result):,}행, {len(result.columns)}열. 기존 후보 열에 **105열**을 추가했다(교수님 logS 1 + ADMET 52 + DrugBank 백분위 52). 결측·비유한 예측값은 0개다.

| 작업 | 버전/출처 | 입력 | 출력 | 방향 및 결과 |
|---|---|---|---|---|
| 용해도 | 사용자 제공 predict.py; sklearn {s['versions']['scikit-learn']} | Delaney 1,128개 학습 자료·후보 14,322개 | pred_logS | 높을수록 잘 녹음. 골격 heldout MAE **{s['MAE']:.6f}**, 기준 0.70 대비 **{s['difference_from_reference']:+.6f}**; 두 자리 반올림 0.70 |
| ADMET-AI | {a['signature']['versions']['admet-ai']}; 공식 패키지의 사전학습 모델 | 후보의 model_smiles | 41 예측 endpoint + 11 계산 물성, 각각 백분위 | 모든 endpoint의 방향이 같지 않음; [전체 52개 방향 표](admet_ai/endpoint_directions.md) 참조 |
| REINVENT | {r['versions']['reinvent']}; MolecularAI | 설치 환경·공식 metadata·prior 파일 | 점검 JSON·prior 사본 | 생성 모델이며 고정 양성 방향 없음. CUDA 인식·의존성 검사 통과; 생성/학습 미실행 |

## 세부 보고서

- [용해도 README](solubility/README.md): 교수님 원본 코드의 학습 AST를 그대로 실행했다. 학습 1,025·heldout 103개는 원래 GroupShuffleSplit 결과다. test_size=0.2는 분자 수가 아닌 **골격 그룹 수**에 대한 비율이다. 외부 평가 집합의 골격 겹침은 0이다. 원본 코드와 데이터는 수정하지 않았다.
- [ADMET-AI README](admet_ai/README.md): GPU 전체 예측 완료. 승인 약물 {a['drugbank_reference_rows']:,}개의 패키지 참조 분포로 백분위를 계산했다. **백분위는 원점수의 크기 순서이며 안전성/좋음 순위가 아니다.** 가중치 10개가 wheel에 포함되어 추가 모델 서버 다운로드는 필요하지 않았다.
- [REINVENT README](reinvent4_check/README.md): {r['versions']['GPU']} 인식. 새 prior 다운로드는 DNS 실패로 완료되지 않았으나 **기존 23,528,840-byte PubChem prior를 확보했고 이번 세션의 공식 Zenodo metadata MD5와 일치**한다. 실제 파일 레코드는 20701824다. prior 역직렬화·샘플링·학습은 실행하지 않았다.

ADMET 일부 회귀값은 음의 반감기/청소율 또는 0~100% 밖 PPBR처럼 metadata상 물리 범위를 벗어난다. 원값을 보존하고 개수를 ADMET README와 감사 JSON에 기록했다. 이번에 임의로 잘라내거나 필터에 적용하지 않았다.

상세 파일: `solubility/metrics.json`, `admet_ai/prediction_audit.json`, `admet_ai/endpoint_directions.tsv`, `reinvent4_check/installation_audit.json`, `prediction_models_audit.json`. 각 README에 출처·버전·입출력·해석 방향을 기록했다.

재현 순서: `python experiment/solubility/run_solubility.py` → ADMET 가상환경 Python으로 `experiment/admet_ai/run_admet.py` → `python experiment/admet_ai/document_endpoints.py` → `python experiment/assemble_model_predictions.py`. REINVENT 네트워크 점검은 `python experiment/reinvent4_check/check_installation.py`로 별도 실행하며 분자 생성은 하지 않는다.
'''
    (BASE/'prediction_models_README.md').write_text(doc,encoding='utf-8')
    print(json.dumps(audit,ensure_ascii=False),flush=True)

if __name__=='__main__':main()
