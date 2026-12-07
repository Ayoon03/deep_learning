# REINVENT 생성 구조와 기존 최종 5개 비교

> **후속 분석:** 이 문서의946개에 기존 용해도P25·ADMET보통·PAINS제외·LE≥0.30을 적용한 결과는 [동일 기준 적용 보고서](../final_filter/README.md)에 있다. **568개·골격168종**이 통과했다. 아래는 이 최종필터 적용 전의 도킹 비교를 보존한 기록이다.

상태: **완료**. 생성 후보는 확정하지 않았다. 기존 최종5개 목록과 모델 파일은 변경하지 않았다.

- 도킹 입력 1,000개, 성공 1,000개, 실패 0개, 미처리 0개.
- 주 비교: CNNscore ≥0.80인 포즈가 있는 생성 분자 946개. 각 분자의 해당 포즈 중 affinity 최저 포즈를 사용했다. 기존5개도 같은 규칙으로 재검증했다.
- 보조 비교: CNNscore 제한 없이 9개 중 최저 affinity 포즈. 기존5개 역시 각자의 9개에서 다시 골랐으며 주 비교와 섞지 않았다.

| 주 비교 지표 | 기존5개 중 최선값 | 이를 엄격히 넘은 생성 분자 수 |
| --- | ---: | ---: |
| affinity (낮음 선호) | -11.55223 | 1 |
| CNNaffinity (높음 선호) | 8.00058 | 15 |
| LE (높음 선호) | 0.39835 | 0 |
| 위 세 최선값을 모두 넘음 | 각 지표의 최선 기준은 서로 다른 기존 분자일 수 있음 | 0 |

기존 분자 중 적어도 하나보다 세 지표가 모두 좋은 생성 분자는 10개다. 출발 구조 연결 정보가 확인되는 생성 분자는 946개이고, 자신의 출발 구조 중 하나보다 세 지표 모두 좋은 분자는 3개다. 다중 출발 구조는 각각의 연결을 보존했다. 개선 판정에는 새 합산 점수나 새 생물학적 임계값을 만들지 않았다.

## 골격 탐색 범위

기존5개는 골격 5종이다. 필터 전 유효·중복 제거 생성 구조 20,000개는 7,285종이다. 필터를 통과한 신규 생성 구조 16,772개는 5,707종, 도킹 입력은 319종, CNNscore 통과 구조는 296종이다. 필터 전 유효 생성 구조에서 기존5개에 없는 골격은 7,280종, 필터 통과 생성 구조에서는 5,702종이다.

RDKit Bemis–Murcko의 원자·결합 유형을 유지하며 골격 종류 계산에서만 입체정보를 무시했다. 고리가 없는 구조는 `<acyclic>` 한 범주로 따로 표시하며 빈 골격을 유효한 고리 골격이라고 세지 않는다. 전체·비어 있지 않은 고리 골격 수를 모두 `scaffold_summary.csv`에 기록했다. 기존5개에 없는 골격이라는 뜻이며 ChEMBL 전체에 없는 골격이라는 뜻은 아니다. 생성 구조의 ChEMBL 구조 중복 여부는 앞 단계의 신규성 감사 결과를 따른다.

## 그림과 원자료

- [주 비교 ECDF PDF](figures/docking_distributions_main_160mm.pdf) · [PNG](figures/docking_distributions_main_160mm.png)
- [전체 포즈 민감도 PDF](figures/docking_distributions_all_poses_sensitivity_160mm.pdf)
- [중원자 수·크기 편향 문맥 PDF](figures/docking_size_context_160mm.pdf)
- `generated_selected_poses_CNNscore_ge_0p80.csv/parquet`: 주 비교 전체 값.
- `generated_vs_each_reference.csv/parquet`: 기존5개와의 모든 쌍 비교; `generated_vs_own_parent.csv/parquet`: 출발 구조와의 비교.
- `distribution_summary.csv/parquet`, `scaffold_summary.csv/parquet`, `scaffold_counts.csv/parquet`, `summary.json`.

ECDF는 모든 분자 관측값을 쓰며 bin·평활화·통계적 유의성 표시는 없다. 두 집단을 같은 축에 표시하고 표본 수를 적었다. 그림 폭160 mm, PNG600 dpi, PDF벡터이며 최종 보고서에 넣기 전에 시각적으로 확인한다. 수치·소스 해시·버전은 summary.json에 저장했다.

## 해석의 범위

생성 구조는 아직 기존5개와 같은 용해도·ADMET 최종 기준을 적용하지 않았으므로 완전히 같은 선별 집단은 아니다. 활성 모델을 최적화한 생성 구조는 모델 오차를 이용할 수 있다. 도킹 예측이 좋아진 것을 실제 결합력·선택성·약효의 개선으로 부르지 않는다. LE는 −도킹 affinity/중원자 수이며 실측 열역학 지표가 아니다. 어떤 생성 후보도 여기서 최종 확정하지 않는다.

그림 설계에 Scientific Agent Skills의 scientific-visualization 절차를 사용했다. Kassis et al. (2026), https://doi.org/10.48550/arXiv.2609.00065.
