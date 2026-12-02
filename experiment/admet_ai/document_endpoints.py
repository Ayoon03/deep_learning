"""Document every output's meaning without converting raw predictions into filters."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd

BASE=Path(__file__).resolve().parent

# Meaning of label 1 / larger raw value, project interpretation, preferred direction, caveat.
RULES={
 'HIA_Hou':('장 흡수 양성','좋음','높음 선호','흡수율 실측값이나 퍼센트가 아닌 양성 클래스 점수'),
 'Bioavailability_Ma':('경구 생체이용률 양성','좋음','높음 선호','실제 생체이용률 F(%)와 동일하지 않음'),
 'PAMPA_NCATS':('높은 수동 막 투과성','좋음','높음 선호','능동 수송·배출 수송체는 반영하지 않음'),
 'Pgp_Broccatelli':('P-glycoprotein 억제','상호작용 위험','낮음 선호','P-gp 기질 여부가 아님; 억제는 노출을 높일 수도 있어 절대적 독성 판정은 아님'),
 'BBB_Martins':('혈액뇌장벽 투과','맥락 의존','고정 방향 없음','중추 표적에는 유리할 수 있으나 판상 건선/TYK2에서 뇌 노출은 목표로 지정하지 않음'),
 'hERG':('hERG 채널 차단','유해 위험','낮음 선호','심장 전기생리 위험 신호이며 실제 부정맥 발생 확률은 아님'),
 'ClinTox':('임상 독성','유해 위험','낮음 선호','임상시험 성공/FDA 승인 양성으로 반대로 해석하지 말 것'),
 'AMES':('Ames 변이원성','유해 위험','낮음 선호','세균 시험 기반 변이원성 신호'),
 'DILI':('약물 유발 간 손상','유해 위험','낮음 선호','실제 사람에서의 간 손상 발생률과 동일하지 않음'),
 'Carcinogens_Lagunin':('발암성','유해 위험','낮음 선호','설치류 발암성 자료 기반'),
 'Skin_Reaction':('피부 감작성/피부 반응','유해 위험','낮음 선호','건선 치료 효과나 피부 투과성이 아님'),
 'Solubility_AqSolDB':('수용해도 logS 증가','좋음','높음 선호','log10(mol/L); 덜 음수일수록 잘 녹음; 교수님 Delaney 모델과 별개'),
 'Caco2_Wang':('Caco-2 투과성 증가','흡수 측면에서 좋음','높음 선호','패키지 단위 log(10^-6 cm/s); 전체 생체이용률과 동일하지 않음'),
 'Lipophilicity_AstraZeneca':('친유성 증가','맥락 의존','적정 범위 필요','무조건 높을수록 좋은 지표가 아님'),
 'HydrationFreeEnergy_FreeSolv':('수화 자유에너지 증가','맥락 의존','고정 방향 없음','더 음수이면 수화가 열역학적으로 더 유리; 약물 적합성 단독 판정 불가'),
 'PPBR_AZ':('혈장 단백 결합률 증가','맥락 의존','고정 방향 없음','높으면 비결합 분율 감소; 결합률은 안정성/효능과 단순 일대일 관계가 아님'),
 'VDss_Lombardo':('정상상태 분포용적 증가','맥락 의존','고정 방향 없음','목표 조직과 노출에 따라 평가'),
 'Half_Life_Obach':('반감기 증가','맥락 의존','고정 방향 없음','지속 노출과 축적 위험을 함께 고려해야 함'),
 'Clearance_Hepatocyte_AZ':('간세포 청소율 증가','맥락 의존','고정 방향 없음','빠른 제거가 노출을 낮출 수 있으나 무조건 유해한 것은 아님'),
 'Clearance_Microsome_AZ':('미세소체 청소율 증가','맥락 의존','고정 방향 없음','빠른 대사가 노출을 낮출 수 있으나 무조건 유해한 것은 아님'),
 'LD50_Zhu':('log10(1/LD50[mol/kg]) 증가','유해 위험','낮음 선호','역수 로그 단위이므로 값이 높을수록 치사 용량은 낮음; 원래 LD50 용량의 방향과 반대'),
 'molecular_weight':('분자량 증가','맥락 의존','적정 범위 필요','계산 물성; 양성 클래스 없음'),
 'logP':('옥탄올/물 분배 친유성 증가','맥락 의존','적정 범위 필요','계산 물성; 무조건 낮거나 높게 최적화하지 않음'),
 'hydrogen_bond_acceptors':('수소 결합 수용체 수 증가','맥락 의존','적정 범위 필요','계산 물성; 양성 클래스 없음'),
 'hydrogen_bond_donors':('수소 결합 공여체 수 증가','맥락 의존','적정 범위 필요','계산 물성; 양성 클래스 없음'),
 'Lipinski':('충족한 Ro5 규칙 수 증가','규칙 적합 측면에서 좋음','높음 선호','위반 수가 아니라 충족 수; 4가 모두 충족'),
 'QED':('정량적 약물 유사성 점수 증가','약물 유사성 측면에서 좋음','높음 선호','0~1의 계산 지표; 활성/안전성 보장 아님'),
 'stereo_centers':('입체 중심 수 증가','맥락 의존','고정 방향 없음','계산 물성; 양성 클래스 없음'),
 'tpsa':('극성 표면적 증가','맥락 의존','적정 범위 필요','투과성과 용해도 등에 함께 영향을 미침'),
 'PAINS_alert':('PAINS 구조 경고 수 증가','분석 간섭 경고','낮음 선호','경고 패턴 일치 수이며 실험적 간섭이나 독성 확정은 아님'),
 'BRENK_alert':('BRENK 구조 경고 수 증가','구조 경고','낮음 선호','경고 패턴 일치 수이며 독성 확정은 아님'),
 'NIH_alert':('NIH 구조 경고 수 증가','구조 경고','낮음 선호','경고 패턴 일치 수이며 독성 확정은 아님'),
}
for cyp in ['1A2','2C19','2C9','2D6','3A4']:
    RULES[f'CYP{cyp}_Veith']=(f'CYP{cyp} 억제','상호작용 위험','낮음 선호','기질 여부와 구분; 대사 효소 억제에 따른 약물 상호작용 우려')
for cyp in ['2C9','2D6','3A4']:
    RULES[f'CYP{cyp}_Substrate_CarbonMangels']=(f'CYP{cyp}의 기질','맥락 의존','고정 방향 없음','해당 효소로 대사되는 분자; 억제제나 독성 양성과 동일하지 않음')
tox21={
 'NR-AR':'안드로겐 수용체 전체 길이 시험 활성',
 'NR-AR-LBD':'안드로겐 수용체 결합 도메인 시험 활성',
 'NR-AhR':'AhR 경로 시험 활성',
 'NR-Aromatase':'아로마타제 시험 활성/억제',
 'NR-ER':'에스트로겐 수용체 전체 길이 시험 활성',
 'NR-ER-LBD':'에스트로겐 수용체 결합 도메인 시험 활성',
 'NR-PPAR-gamma':'PPAR-gamma 경로 시험 활성',
 'SR-ARE':'항산화 반응 요소/Nrf2 경로 활성',
 'SR-ATAD5':'ATAD5 유전자독성 관련 스트레스 반응',
 'SR-HSE':'열 충격 스트레스 반응',
 'SR-MMP':'미토콘드리아 막 전위 교란',
 'SR-p53':'p53 스트레스 경로 활성',
}
for endpoint,meaning in tox21.items():
    RULES[endpoint]=(meaning,'잠재 유해성/비표적 활성 경고','낮음 선호','Tox21 시험 양성 신호; 모든 경로 활성화를 실제 생체 독성과 동일시하지 않음')

def main():
    meta=pd.read_csv(BASE/'endpoint_metadata_upstream.csv',keep_default_na=False)
    assert set(RULES)==set(meta.id) and len(RULES)==52
    rows=[]
    for r in meta.itertuples():
        meaning,interpretation,direction,note=RULES[r.id]
        rows.append(dict(endpoint=r.id,category=r.category,
            output_type='RDKit computed property' if r.category=='Physicochemical' else r.task_type,
            units='P(label=1), 0–1 model score' if r.task_type=='classification' else r.units,
            positive_or_higher_meaning=meaning,interpretation=interpretation,preferred_direction=direction,
            percentile_higher_means='Higher numerical raw prediction, not a universal good/safe score',
            filter_applied=False,note=note,source_url=r.url,
            metadata_source='https://github.com/swansonk14/admet_ai/blob/main/admet_ai/resources/data/admet.csv'))
    table=pd.DataFrame(rows)
    table.to_csv(BASE/'endpoint_directions.tsv',sep='\t',index=False,encoding='utf-8-sig')
    table.to_parquet(BASE/'endpoint_directions.parquet',index=False,compression='zstd')
    (BASE/'endpoint_directions.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding='utf-8')
    lines=['# 全 endpoint의 판정 방향',
        '', '양성 클래스가 있는 것은 분류 endpoint뿐이다. 회귀·계산 물성은 큰 값의 의미를 적었다. 아래 선호 방향은 해석용이며 이번 작업에는 어떤 필터도 적용하지 않았다.',
        '', '**DrugBank 백분위는 원점수의 오름차순 백분위다. hERG·DILI·AMES 등이 90백분위이면 위험 방향 점수가 참조 약물보다 높은 것이며, 안전성이 상위 10%라는 뜻이 아니다.**',
        '', '출처는 각 행의 공식 데이터 설명과 설치된 ADMET-AI 2.0.1 endpoint metadata다. 유해성·흡수처럼 단조 방향이 있는 항목과 BBB·기질·분포·제거처럼 목표에 따라 달라지는 항목을 구분했다.',
        '', '| endpoint | 출력/단위 | 양성 또는 큰 값의 의미 | 해석 | 선호 방향 | 주의 및 출처 |',
        '|---|---|---|---|---|---|']
    for r in rows:
        lines.append(f"| `{r['endpoint']}` | {r['output_type']}; {r['units']} | {r['positive_or_higher_meaning']} | {r['interpretation']} | {r['preferred_direction']} | {r['note']} ([출처]({r['source_url']})) |")
    (BASE/'endpoint_directions.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    audit=json.loads((BASE/'prediction_audit.json').read_text(encoding='utf-8'))
    outliers=audit['raw_predictions_outside_metadata_range']
    outlier_table=['| endpoint | metadata 최소값 미만 | 최대값 초과 |','|---|---:|---:|']
    outlier_table += [f"| {r['endpoint']} | {r['below_metadata_min']:,} | {r['above_metadata_max']:,} |" for r in outliers]
    doc=f'''# ADMET-AI: 후보 14,322개 예측

**ADMET-AI 2.0.1**을 프로젝트 내부 `.venv`에 `pip install admet-ai`로 설치했다. 기존 reinvent4 환경의 Python 3.11 및 CUDA PyTorch를 읽기 전용으로 공유하는 system-site-packages venv이며, 추가 패키지는 이 venv에 설치했다. 기존 REINVENT 환경의 패키지는 제거하거나 변경하지 않았다. 버전과 설치 기록은 `installation_report.json`, `installation.log`, `parquet_installation_report.json`, `prediction_audit.json`에 있다.

## 입력·출력

- 입력: 금속·무기 제외 후 주 후보 **14,322개**, 기존 `model_smiles`.
- 동일 부모 구조는 한 번만 계산했다: **14,169개**를 추론한 뒤 153개 중복 기록을 원래 ChEMBL ID에 복원했다. 출력은 **14,322행**, 누락 0, 순서·ID 보존.
- GPU: {audit['GPU']}, PyTorch {audit['signature']['versions']['torch']}, CUDA {audit['CUDA']}.
- 출력: **41개 학습 endpoint**(분류 31·회귀 10) + **11개 RDKit 물성** = **52개 값**, 각각에 대한 **DrugBank 백분위 52개**. 총 104개 ADMET 관련 숫자 열.
- 배치: 고유 구조 1,024개씩, 총 14개. 배치 추론·처리 합계 {audit['batch_seconds_sum']:.1f}초. 체크포인트와 배치 Parquet를 보존했다.
- **필터링·후보 삭제·점수 클리핑을 하지 않았다.** 혼합 MLP 주 점수와 WT 교차 확인 역할도 그대로 유지했다.

파일:

- `candidates_14322_admet.parquet`: 기존 후보의 모든 열 + ADMET 104열
- `admet_predictions.parquet`: 식별자·입력 SMILES + ADMET 104열
- `drugbank_percentiles.parquet`: 식별자 + 백분위 52열
- `endpoint_directions.md/.tsv/.json/.parquet`: **52개 endpoint 전부의 판정 방향**
- `drugbank_approved_reference.csv`: 설치 패키지의 승인 약물 참조 표 사본
- `endpoint_metadata_upstream.csv`: 설치 패키지의 endpoint·단위·출처·공개 성능 metadata 사본
- `prediction_audit.json`: 버전, 모델 10개 SHA-256, 참조 데이터 SHA-256, 행 수, 결측/범위 검증

## 양성 방향과 백분위

**[전체 endpoint 방향 표](endpoint_directions.md)**를 필터 설계 전에 확인한다. HIA/Bioavailability/PAMPA 양성은 흡수·투과 측면의 좋은 방향이다. hERG/AMES/DILI/ClinTox/발암성/피부 반응 양성은 위험 방향이다. CYP 억제와 기질은 별개이며 기질 양성에 고정된 좋음/유해 판정을 적용하지 않는다. BBB 투과도 목표에 따라 달라진다. **Lipinski는 위반 수가 아니라 충족 규칙 수**다. **LD50_Zhu는 log10(1/LD50[mol/kg])이므로 높을수록 더 독성인 방향**이다.

DrugBank 참조는 **{audit['drugbank_reference_rows']:,}개 승인 약물**, ATC 필터 없음이다. 이 참조 수치는 ADMET 모델 예측값이며 해당 약물의 모든 endpoint가 실험으로 측정됐다는 뜻은 아니다. 라이브 DrugBank에서 최신 데이터를 별도 내려받은 것이 아니라 패키지에 포함된 고정 참조다.

백분위는 `scipy.stats.percentileofscore(..., kind='rank')`의 원점수 오름차순 값이다. **높은 백분위가 항상 좋다는 뜻이 아니다.** 유해 endpoint에서는 높은 백분위가 오히려 위험 방향이다. 일부 값은 부동소수점 연산으로 100.00000000000001이 되며 그대로 저장했다(범위 검증 허용 오차 1e-10). 향후 표시할 때 반올림할 수 있지만 원자료를 바꾸지는 않았다.

## 네트워크와 모델 가중치

설치와 CUDA 시험 예측은 성공했다. 가중치 10개(분류 앙상블 5개·회귀 앙상블 5개)와 DrugBank 참조는 배포 wheel에 포함돼 있었다. 이번 버전에서는 별도 가중치 서버에서 추가 다운로드할 필요가 없었다. 원본 API `ADMETModel(num_workers=0).predict()`를 사용했다.

## 결과 해석 제한

이번 14,322개에는 실측 endpoint 값이 없어 새 예측 MAE/AUC를 계산하지 않았다. metadata의 성능 숫자는 배포 모델 측의 공개 평가값이며 이번 후보 검증 성능이 아니다. 실측 독성이나 임상 안전성 확정으로 해석하지 않는다.

일부 회귀 출력이 metadata상 물리적 범위를 벗어난다. 원점수를 유지했고 별도 감사 기록으로 남겼다. 후속 필터에 그대로 넣기 전에 다음 항목을 확인해야 한다.

{chr(10).join(outlier_table)}

## 출처·재현

[공식 ADMET-AI 저장소](https://github.com/swansonk14/admet_ai), [공식 PyPI](https://pypi.org/project/admet-ai/2.0.1/), [TDC ADME 데이터 정의](https://tdcommons.ai/single_pred_tasks/adme/), [TDC 독성 데이터 정의](https://tdcommons.ai/single_pred_tasks/tox/). 실제 사용 버전은 설치 metadata 및 체크포인트 해시로 고정했다. 판정 방향의 프로젝트 해석은 endpoint 원래 정의와 구분해 표에 표시했다.

PowerShell에서 `.venv/Scripts/python.exe run_admet.py`로 기존 배치를 재사용할 수 있다. `python document_endpoints.py`로 방향 표를 재생성한다.
'''
    (BASE/'README.md').write_text(doc,encoding='utf-8')
    print('DOCUMENTED',len(rows),'properties; classifications',audit['classification_endpoints'])

if __name__=='__main__':main()
