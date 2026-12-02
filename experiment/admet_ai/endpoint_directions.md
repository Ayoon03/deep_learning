# 全 endpoint의 판정 방향

양성 클래스가 있는 것은 분류 endpoint뿐이다. 회귀·계산 물성은 큰 값의 의미를 적었다. 아래 선호 방향은 해석용이며 이번 작업에는 어떤 필터도 적용하지 않았다.

**DrugBank 백분위는 원점수의 오름차순 백분위다. hERG·DILI·AMES 등이 90백분위이면 위험 방향 점수가 참조 약물보다 높은 것이며, 안전성이 상위 10%라는 뜻이 아니다.**

출처는 각 행의 공식 데이터 설명과 설치된 ADMET-AI 2.0.1 endpoint metadata다. 유해성·흡수처럼 단조 방향이 있는 항목과 BBB·기질·분포·제거처럼 목표에 따라 달라지는 항목을 구분했다.

| endpoint | 출력/단위 | 양성 또는 큰 값의 의미 | 해석 | 선호 방향 | 주의 및 출처 |
|---|---|---|---|---|---|
| `molecular_weight` | RDKit computed property; Dalton | 분자량 증가 | 맥락 의존 | 적정 범위 필요 | 계산 물성; 양성 클래스 없음 ([출처](https://www.rdkit.org/docs/source/rdkit.Chem.Descriptors.html#rdkit.Chem.Descriptors.MolWt)) |
| `logP` | RDKit computed property; log-ratio | 옥탄올/물 분배 친유성 증가 | 맥락 의존 | 적정 범위 필요 | 계산 물성; 무조건 낮거나 높게 최적화하지 않음 ([출처](https://www.rdkit.org/docs/source/rdkit.Chem.Crippen.html#rdkit.Chem.Crippen.MolLogP)) |
| `hydrogen_bond_acceptors` | RDKit computed property; # | 수소 결합 수용체 수 증가 | 맥락 의존 | 적정 범위 필요 | 계산 물성; 양성 클래스 없음 ([출처](https://www.rdkit.org/docs/source/rdkit.Chem.rdMolDescriptors.html#rdkit.Chem.rdMolDescriptors.CalcNumHBA)) |
| `hydrogen_bond_donors` | RDKit computed property; # | 수소 결합 공여체 수 증가 | 맥락 의존 | 적정 범위 필요 | 계산 물성; 양성 클래스 없음 ([출처](https://www.rdkit.org/docs/source/rdkit.Chem.rdMolDescriptors.html#rdkit.Chem.rdMolDescriptors.CalcNumHBD)) |
| `Lipinski` | RDKit computed property; # of 4 | 충족한 Ro5 규칙 수 증가 | 규칙 적합 측면에서 좋음 | 높음 선호 | 위반 수가 아니라 충족 수; 4가 모두 충족 ([출처](https://en.wikipedia.org/wiki/Lipinski%27s_rule_of_five#Components_of_the_rule)) |
| `QED` | RDKit computed property; - | 정량적 약물 유사성 점수 증가 | 약물 유사성 측면에서 좋음 | 높음 선호 | 0~1의 계산 지표; 활성/안전성 보장 아님 ([출처](https://www.rdkit.org/docs/source/rdkit.Chem.QED.html#rdkit.Chem.QED.qed)) |
| `stereo_centers` | RDKit computed property; # | 입체 중심 수 증가 | 맥락 의존 | 고정 방향 없음 | 계산 물성; 양성 클래스 없음 ([출처](https://www.rdkit.org/docs/source/rdkit.Chem.rdMolDescriptors.html#rdkit.Chem.rdMolDescriptors.CalcNumAtomStereoCenters)) |
| `tpsa` | RDKit computed property; Å^2 | 극성 표면적 증가 | 맥락 의존 | 적정 범위 필요 | 투과성과 용해도 등에 함께 영향을 미침 ([출처](https://www.rdkit.org/docs/source/rdkit.Chem.rdMolDescriptors.html#rdkit.Chem.rdMolDescriptors.CalcTPSA)) |
| `PAINS_alert` | RDKit computed property; # | PAINS 구조 경고 수 증가 | 분석 간섭 경고 | 낮음 선호 | 경고 패턴 일치 수이며 실험적 간섭이나 독성 확정은 아님 ([출처](https://www.rdkit.org/docs/GettingStartedInPython.html#filtering-unwanted-substructures)) |
| `BRENK_alert` | RDKit computed property; # | BRENK 구조 경고 수 증가 | 구조 경고 | 낮음 선호 | 경고 패턴 일치 수이며 독성 확정은 아님 ([출처](https://www.rdkit.org/docs/GettingStartedInPython.html#filtering-unwanted-substructures)) |
| `NIH_alert` | RDKit computed property; # | NIH 구조 경고 수 증가 | 구조 경고 | 낮음 선호 | 경고 패턴 일치 수이며 독성 확정은 아님 ([출처](https://www.rdkit.org/docs/GettingStartedInPython.html#filtering-unwanted-substructures)) |
| `HIA_Hou` | classification; P(label=1), 0–1 model score | 장 흡수 양성 | 좋음 | 높음 선호 | 흡수율 실측값이나 퍼센트가 아닌 양성 클래스 점수 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#hia-human-intestinal-absorption-hou-et-al)) |
| `Bioavailability_Ma` | classification; P(label=1), 0–1 model score | 경구 생체이용률 양성 | 좋음 | 높음 선호 | 실제 생체이용률 F(%)와 동일하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#bioavailability-ma-et-al)) |
| `Solubility_AqSolDB` | regression; log(mol/L) | 수용해도 logS 증가 | 좋음 | 높음 선호 | log10(mol/L); 덜 음수일수록 잘 녹음; 교수님 Delaney 모델과 별개 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#solubility-aqsoldb)) |
| `Lipophilicity_AstraZeneca` | regression; log-ratio | 친유성 증가 | 맥락 의존 | 적정 범위 필요 | 무조건 높을수록 좋은 지표가 아님 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#lipophilicity-astrazeneca)) |
| `HydrationFreeEnergy_FreeSolv` | regression; kcal/mol | 수화 자유에너지 증가 | 맥락 의존 | 고정 방향 없음 | 더 음수이면 수화가 열역학적으로 더 유리; 약물 적합성 단독 판정 불가 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#hydration-free-energy-freesolv)) |
| `Caco2_Wang` | regression; log(10^-6 cm/s) | Caco-2 투과성 증가 | 흡수 측면에서 좋음 | 높음 선호 | 패키지 단위 log(10^-6 cm/s); 전체 생체이용률과 동일하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#caco-2-cell-effective-permeability-wang-et-al)) |
| `PAMPA_NCATS` | classification; P(label=1), 0–1 model score | 높은 수동 막 투과성 | 좋음 | 높음 선호 | 능동 수송·배출 수송체는 반영하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#pampa-permeability-ncats)) |
| `Pgp_Broccatelli` | classification; P(label=1), 0–1 model score | P-glycoprotein 억제 | 상호작용 위험 | 낮음 선호 | P-gp 기질 여부가 아님; 억제는 노출을 높일 수도 있어 절대적 독성 판정은 아님 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#pgp-p-glycoprotein-inhibition-broccatelli-et-al)) |
| `BBB_Martins` | classification; P(label=1), 0–1 model score | 혈액뇌장벽 투과 | 맥락 의존 | 고정 방향 없음 | 중추 표적에는 유리할 수 있으나 판상 건선/TYK2에서 뇌 노출은 목표로 지정하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#bbb-blood-brain-barrier-martins-et-al)) |
| `PPBR_AZ` | regression; % | 혈장 단백 결합률 증가 | 맥락 의존 | 고정 방향 없음 | 높으면 비결합 분율 감소; 결합률은 안정성/효능과 단순 일대일 관계가 아님 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#ppbr-plasma-protein-binding-rate-astrazeneca)) |
| `VDss_Lombardo` | regression; L/kg | 정상상태 분포용적 증가 | 맥락 의존 | 고정 방향 없음 | 목표 조직과 노출에 따라 평가 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#vdss-volumn-of-distribution-at-steady-state-lombardo-et-al)) |
| `Half_Life_Obach` | regression; hr | 반감기 증가 | 맥락 의존 | 고정 방향 없음 | 지속 노출과 축적 위험을 함께 고려해야 함 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#half-life-obach-et-al)) |
| `Clearance_Hepatocyte_AZ` | regression; uL/min/10^6 cells | 간세포 청소율 증가 | 맥락 의존 | 고정 방향 없음 | 빠른 제거가 노출을 낮출 수 있으나 무조건 유해한 것은 아님 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#clearance-astrazeneca)) |
| `Clearance_Microsome_AZ` | regression; uL/min/mg | 미세소체 청소율 증가 | 맥락 의존 | 고정 방향 없음 | 빠른 대사가 노출을 낮출 수 있으나 무조건 유해한 것은 아님 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#clearance-astrazeneca)) |
| `CYP1A2_Veith` | classification; P(label=1), 0–1 model score | CYP1A2 억제 | 상호작용 위험 | 낮음 선호 | 기질 여부와 구분; 대사 효소 억제에 따른 약물 상호작용 우려 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#cyp-p450-1a2-inhibition-veith-et-al)) |
| `CYP2C19_Veith` | classification; P(label=1), 0–1 model score | CYP2C19 억제 | 상호작용 위험 | 낮음 선호 | 기질 여부와 구분; 대사 효소 억제에 따른 약물 상호작용 우려 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#cyp-p450-2c19-inhibition-veith-et-al)) |
| `CYP2C9_Veith` | classification; P(label=1), 0–1 model score | CYP2C9 억제 | 상호작용 위험 | 낮음 선호 | 기질 여부와 구분; 대사 효소 억제에 따른 약물 상호작용 우려 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#cyp-p450-2c9-inhibition-veith-et-al)) |
| `CYP2D6_Veith` | classification; P(label=1), 0–1 model score | CYP2D6 억제 | 상호작용 위험 | 낮음 선호 | 기질 여부와 구분; 대사 효소 억제에 따른 약물 상호작용 우려 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#cyp-p450-2d6-inhibition-veith-et-al)) |
| `CYP3A4_Veith` | classification; P(label=1), 0–1 model score | CYP3A4 억제 | 상호작용 위험 | 낮음 선호 | 기질 여부와 구분; 대사 효소 억제에 따른 약물 상호작용 우려 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#cyp-p450-3a4-inhibition-veith-et-al)) |
| `CYP2C9_Substrate_CarbonMangels` | classification; P(label=1), 0–1 model score | CYP2C9의 기질 | 맥락 의존 | 고정 방향 없음 | 해당 효소로 대사되는 분자; 억제제나 독성 양성과 동일하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#cyp2c9-substrate-carbon-mangels-et-al)) |
| `CYP2D6_Substrate_CarbonMangels` | classification; P(label=1), 0–1 model score | CYP2D6의 기질 | 맥락 의존 | 고정 방향 없음 | 해당 효소로 대사되는 분자; 억제제나 독성 양성과 동일하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#cyp2d6-substrate-carbon-mangels-et-al)) |
| `CYP3A4_Substrate_CarbonMangels` | classification; P(label=1), 0–1 model score | CYP3A4의 기질 | 맥락 의존 | 고정 방향 없음 | 해당 효소로 대사되는 분자; 억제제나 독성 양성과 동일하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/adme/#cyp3a4-substrate-carbon-mangels-et-al)) |
| `hERG` | classification; P(label=1), 0–1 model score | hERG 채널 차단 | 유해 위험 | 낮음 선호 | 심장 전기생리 위험 신호이며 실제 부정맥 발생 확률은 아님 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#herg-blockers)) |
| `ClinTox` | classification; P(label=1), 0–1 model score | 임상 독성 | 유해 위험 | 낮음 선호 | 임상시험 성공/FDA 승인 양성으로 반대로 해석하지 말 것 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#clintox)) |
| `AMES` | classification; P(label=1), 0–1 model score | Ames 변이원성 | 유해 위험 | 낮음 선호 | 세균 시험 기반 변이원성 신호 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#ames-mutagenicity)) |
| `DILI` | classification; P(label=1), 0–1 model score | 약물 유발 간 손상 | 유해 위험 | 낮음 선호 | 실제 사람에서의 간 손상 발생률과 동일하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#dili-drug-induced-liver-injury)) |
| `Carcinogens_Lagunin` | classification; P(label=1), 0–1 model score | 발암성 | 유해 위험 | 낮음 선호 | 설치류 발암성 자료 기반 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#carcinogens)) |
| `LD50_Zhu` | regression; log(1/(mol/kg)) | log10(1/LD50[mol/kg]) 증가 | 유해 위험 | 낮음 선호 | 역수 로그 단위이므로 값이 높을수록 치사 용량은 낮음; 원래 LD50 용량의 방향과 반대 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#acute-toxicity-ld50)) |
| `Skin_Reaction` | classification; P(label=1), 0–1 model score | 피부 감작성/피부 반응 | 유해 위험 | 낮음 선호 | 건선 치료 효과나 피부 투과성이 아님 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#skin-reaction)) |
| `NR-AR` | classification; P(label=1), 0–1 model score | 안드로겐 수용체 전체 길이 시험 활성 | 잠재 유해성/비표적 활성 경고 | 낮음 선호 | Tox21 시험 양성 신호; 모든 경로 활성화를 실제 생체 독성과 동일시하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#tox21)) |
| `NR-AR-LBD` | classification; P(label=1), 0–1 model score | 안드로겐 수용체 결합 도메인 시험 활성 | 잠재 유해성/비표적 활성 경고 | 낮음 선호 | Tox21 시험 양성 신호; 모든 경로 활성화를 실제 생체 독성과 동일시하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#tox21)) |
| `NR-AhR` | classification; P(label=1), 0–1 model score | AhR 경로 시험 활성 | 잠재 유해성/비표적 활성 경고 | 낮음 선호 | Tox21 시험 양성 신호; 모든 경로 활성화를 실제 생체 독성과 동일시하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#tox21)) |
| `NR-Aromatase` | classification; P(label=1), 0–1 model score | 아로마타제 시험 활성/억제 | 잠재 유해성/비표적 활성 경고 | 낮음 선호 | Tox21 시험 양성 신호; 모든 경로 활성화를 실제 생체 독성과 동일시하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#tox21)) |
| `NR-ER` | classification; P(label=1), 0–1 model score | 에스트로겐 수용체 전체 길이 시험 활성 | 잠재 유해성/비표적 활성 경고 | 낮음 선호 | Tox21 시험 양성 신호; 모든 경로 활성화를 실제 생체 독성과 동일시하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#tox21)) |
| `NR-ER-LBD` | classification; P(label=1), 0–1 model score | 에스트로겐 수용체 결합 도메인 시험 활성 | 잠재 유해성/비표적 활성 경고 | 낮음 선호 | Tox21 시험 양성 신호; 모든 경로 활성화를 실제 생체 독성과 동일시하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#tox21)) |
| `NR-PPAR-gamma` | classification; P(label=1), 0–1 model score | PPAR-gamma 경로 시험 활성 | 잠재 유해성/비표적 활성 경고 | 낮음 선호 | Tox21 시험 양성 신호; 모든 경로 활성화를 실제 생체 독성과 동일시하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#tox21)) |
| `SR-ARE` | classification; P(label=1), 0–1 model score | 항산화 반응 요소/Nrf2 경로 활성 | 잠재 유해성/비표적 활성 경고 | 낮음 선호 | Tox21 시험 양성 신호; 모든 경로 활성화를 실제 생체 독성과 동일시하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#tox21)) |
| `SR-ATAD5` | classification; P(label=1), 0–1 model score | ATAD5 유전자독성 관련 스트레스 반응 | 잠재 유해성/비표적 활성 경고 | 낮음 선호 | Tox21 시험 양성 신호; 모든 경로 활성화를 실제 생체 독성과 동일시하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#tox21)) |
| `SR-HSE` | classification; P(label=1), 0–1 model score | 열 충격 스트레스 반응 | 잠재 유해성/비표적 활성 경고 | 낮음 선호 | Tox21 시험 양성 신호; 모든 경로 활성화를 실제 생체 독성과 동일시하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#tox21)) |
| `SR-MMP` | classification; P(label=1), 0–1 model score | 미토콘드리아 막 전위 교란 | 잠재 유해성/비표적 활성 경고 | 낮음 선호 | Tox21 시험 양성 신호; 모든 경로 활성화를 실제 생체 독성과 동일시하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#tox21)) |
| `SR-p53` | classification; P(label=1), 0–1 model score | p53 스트레스 경로 활성 | 잠재 유해성/비표적 활성 경고 | 낮음 선호 | Tox21 시험 양성 신호; 모든 경로 활성화를 실제 생체 독성과 동일시하지 않음 ([출처](https://tdcommons.ai/single_pred_tasks/tox/#tox21)) |
