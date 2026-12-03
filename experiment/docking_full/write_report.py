"""Human-readable configuration/status; final results only after audited completion."""
from common import *
import importlib.metadata

def optional(name,default=None):
    path=BASE/name
    return read(path) if path.exists() else default

def main():
    m=read(BASE/'input_manifest.json');bench=optional('benchmark/results.json',[])
    selection=optional('mode_selection.json',{});chosen=selection.get('selected')
    progress=optional('progress.json',{});audit=optional('completion_audit.json',{})
    summary=optional('summary.json',{})
    lines=['# TYK2 JH2 full docking', '',f"Updated UTC: {utc()}", '',
        f"상태: **{progress.get('status','benchmarking')}**. 전체 완료 여부는 completion_audit.json과 pipeline_status.json에서 확인한다.", '',
        '## 대상과 중복 처리','',
        '| 구분 | ChEMBL ID 수 | 서로 다른 입력 구조 수 |','|---|---:|---:|',
        f"| 혼합 MLP ≥ 0.1 유기 주 후보 | {m['primary_IDs']:,} | {m['primary_unique_structures']:,} |",
        f"| JH2 447개 기준 최대 Tanimoto 상위 대조군 | {m['control_IDs']:,} | {m['control_unique_structures']:,} |",
        f"| 두 집합의 합집합 | {m['union_IDs']:,} | {m['unique_docking_structures']:,} |",'',
        f"공통 ChEMBL ID는 {m['ID_overlap']:,}개이다. 합집합에서 동일한 model_smiles에 연결되는 추가 ID {m['duplicate_structure_alias_IDs']:,}개는 한 구조의 결과에 연결한다. 서로 다른 명시적 입체이성질체와 전하는 유지한다.",
        '대조군은 Ro5 통과 2,501,912개 전체에서 유사도로만 선정했다. 활성 모델이나 ADMET 기준으로 미리 제한하지 않았다. 유사도 동률은 원본 행 번호, ChEMBL ID 순으로 정했다.',
        f"대조군 최소 최대-Tanimoto 값: {m['control_cutoff_tanimoto']:.9f}. input_membership.parquet에 두 집합 소속과 중복 관계를 보존한다.",'',
        '## 속도 측정과 선택','',
        '동일한 새 3D 좌표 100개를 하나의 multi-SDF로 묶어 각 조건당 GNINA를 한 번 호출했다. 아래 시간은 컨테이너 내부에서 GNINA 프로세스를 측정한 값으로 Docker 생성 및 docker exec 왕복 시간은 제외한다. GNINA 초기화 시간은 한 번 포함되어 100개에 분산된다.', '',
        '| CNN | exhaustiveness | 100개 GNINA 시간(초) | 초/분자 | 전체 예상(시간) | 성공/입력 | 포즈 |',
        '|---|---:|---:|---:|---:|---:|---:|']
    for r in bench:
        lines.append(f"| {r['cnn']} | {r['exhaustiveness']} | {r['gnina_seconds']:.2f} | {r['seconds_per_molecule']:.3f} | {r['projected_total_seconds']/3600:.2f} | {r['successful_ligands']}/100 | {r['output_poses']} |")
    start=optional('container_start.json',{})
    lines+=['',f"별도 측정한 컨테이너 최초 생성·준비 시간: {start.get('docker_creation_and_readiness_seconds',0):.3f}초. 관행적으로 8초를 차감하지 않았다."]
    if chosen:
        lines += [f"선택: **CNN {chosen['cnn']}, exhaustiveness {chosen['exhaustiveness']}**. 3일 이내인 조건 중 rescore 16 > rescore 8 > none 8 순으로 선택했다.",
            f"{m['unique_docking_structures']:,}개 전체에 대한 GNINA 예상은 {chosen['projected_total_seconds']/3600:.2f}시간이며, 선택한 벤치마크 100개는 재사용한다."]
    else:lines+=['세 조건의 결과가 확정되기 전에는 본 도킹을 시작하지 않는다. 모두 3일을 넘으면 시작하지 않는다.']
    lines += ['예상 시간은 표본 평균에 기반하며 신뢰구간이 아니다. 준비·후처리 시간과 실패 재시도는 별도다. 균일 무작위 표본 100개가 드문 큰 분자·유연한 분자의 소요 시간을 완전히 대표하지 않을 수 있다.', '',
        '## 설정과 입력 준비','',
        f"- GNINA: {IMAGE}, immutable image `{IMAGE_ID}`; CPU {CPU}, NVIDIA GPU 사용.",
        f"- 수용체: `../receptor/8S9A_A_receptor.pdb` (수소 없음). 이전 재도킹 top-1 RMSD 0.771 Å 구조를 그대로 사용한다.",
        f"- 상자: `../receptor/docking_box.json`, 중심 {m['box']['center']}, 크기 {m['box']['size']} Å.",
        f"- seed={SEED}, empirical scoring=vina, num_modes=9. CNN rescore에서는 CNNscore 순서, none에서는 Energy 순서이다.",
        '- num_modes는 최대 포즈 수다. GNINA가 반환한 포즈를 모두 보존하며, 반환 수가 9 미만이어도 숨기지 않고 num_poses로 기록한다.',
        f"- RDKit {m['RDKit']}: SMILES → 수소 추가 → ETKDGv3 → MMFF94s(가능하지 않으면 UFF) 최소화. 기존 결정 좌표나 수용체 기반 정렬을 사용하지 않고, 시작 좌표의 중원자 중심만 상자 중심으로 이동한다.",
        '- 입력 model_smiles의 전하와 명시된 입체화학을 유지한다. pH별 이온화/호변이성질체 및 미지정 입체이성질체를 열거하지 않는다. 실패·최소화 미수렴은 준비 감사 파일에 기록한다.',
        '- 원본 수용체와 상자 파일의 SHA-256을 실행 전후 검증한다. 새 입력과 도킹 산출물은 이 폴더에 저장한다.', '',
        '## 체크포인트와 진행률','',
        '- 500개 고유 구조당 한 샤드, 총 33개. 처음부터 끝까지 동일한 컨테이너를 재사용한다.',
        '- `progress.json`: 약 10초마다 현재 작업 상태. `checkpoint.json`: 검증·저장 완료된 샤드와 입력 ID 수. 현재 샤드의 출력 이름 수는 잠정 진행률이다.',
        '- `shards/shard-NNNN/poses.sdf`와 `pose_metrics.parquet`: 해당 샤드의 모든 포즈 및 affinity, CNNscore, CNNaffinity.',
        '- `shards/shard-NNNN/results.parquet`: 성공/실패, 실패 단계와 이유, 포즈 수, top-1 점수. 실행 로그와 시도별 결과도 보존한다.',
        '- 중단 후 `launch.ps1`을 다시 실행하면 입력·코드 해시를 검증하고 완료된 샤드를 건너뛴다. 살아 있는 컨테이너 작업은 기다리고, 중단된 작업은 완전한 결과 그룹을 보존한 뒤 미해결 입력만 재시도한다.',
        '- GNINA 분자 처리 오류는 미해결 집합을 분할해 격리한다. GPU/컨테이너 장애는 작업 중단으로 알리며 대량의 분자 실패로 둔갑시키지 않는다.',
        '- Windows에서 약 1시간마다 진행 알림, 전체 결과 검증·요약 완료 후 완료 알림을 표시한다. 채팅에 자동 메시지를 전송하는 기능은 아니다.', '',
        '## 최종 파일과 통계 정의','',
        '- `record_results.parquet`: 원래 ChEMBL ID별 결과. 입력 ID 집합 = 성공 ID ∪ 실패 ID, 두 결과 집합의 교집합이 비어 있는지 검증한다.',
        '- `unit_results.parquet`: 중복 제거한 구조별 결과. `failed_molecules.parquet`: 실패 ID와 이유.',
        '- `all_poses.sdf`, `all_pose_metrics.parquet`: 모든 반환 포즈. `top1_pose_metrics.parquet`: GNINA 정렬 1위 포즈.',
        '- `summary.json`, `score_distribution_summary.tsv`, `histogram_data.tsv`, `figures/score_distributions.png` 및 PDF: 완료 후 분포와 순위 상관관계.',
        '- 분포·주 상관계수는 고유 구조당 top-1 포즈 하나로 계산한다. 동일 ID 별칭과 한 분자의 9개 포즈를 독립 관측치로 세지 않는다. 주 후보/대조군별 통계에서는 공유 구조가 양쪽에 포함됨을 명시한다.',
        '- affinity(kcal/mol)는 낮을수록, CNNscore와 CNNaffinity는 높을수록 선호한다. 원래 affinity 대 CNNscore와 -affinity 대 CNNscore의 Spearman 계수를 함께 기록한다.',
        '- CNN을 끈 조건의 CNNscore=-1/CNNaffinity=0 자리표시자는 실제 예측으로 취급하지 않고 null로 저장한다.', '',
        '## 해석 제한','',
        '도킹 점수와 CNNscore는 계산 모델의 점수이며 실험적 결합력이나 임상 유효성의 검증값이 아니다. 기존 수용체 준비에서 나온 OpenBabel 방향족 인식 경고는 로그에 보존한다. 수용체 명명·결손 부위·이온화 상태를 이번에 새로 바꾸지 않았다. 고정 22 Å 상자는 드문 큰 분자의 탐색을 제한할 수 있다.',
        '일부 OpenBabel 출력은 SDF 헤더에 2D를 남기지만 실제 3D 좌표를 갖는다. 원본 SDF를 보존하고 각 포즈의 유한 좌표, 입력 대비 중원자 원소 구성, 유한 점수와 ID를 별도로 검사한다.', '']
    if audit.get('complete'):
        lines+=['## 완료 결과','',f"원래 ID {audit['input_IDs']:,}개 = 성공 {audit['successful_IDs']:,}개 + 실패 {audit['failed_IDs']:,}개.",
            f"고유 구조 성공 {audit['successful_structures']:,}개, 실패 {audit['failed_structures']:,}개; 저장된 포즈 {audit['all_poses_retained']:,}개."]
        for name,item in summary.get('groups',{}).items():
            c=item.get('spearman',{})
            lines += [f"- {name}: n={item['successful_structures']:,}; affinity 대 CNNscore ρ={c.get('affinity_vs_CNNscore')}; -affinity 대 CNNscore ρ={c.get('negative_affinity_vs_CNNscore')}."]
    else:lines+=['전체 결과가 아직 완료되지 않았으므로 분포·상관관계는 최종 결과로 제시하지 않는다.']
    repair=optional('repair_audit.json',{})
    if repair:
        lines+=['','## 진행률 관찰 오류 복구','',
            '2026-12-02 Docker/Windows 공유 파일을 읽는 관찰자에서 일시적인 OSError(61)가 발생했다. GNINA는 계속 실행했고 해당 작업의 493개 입력, 4,437개 포즈를 모두 검증하여 재사용했다.',
            '진행률 읽기·쓰기 오류가 도킹을 중단하지 않도록 재시도를 추가했다. GNINA 명령 구성은 AST 비교로 동일함을 확인했고, 입력과 이미 완료된 샤드의 해시도 검증했다. 코드 해시 변경과 체크포인트 이전 기록은 repair_audit.json 및 repairs/20261202_io_recovery/에 보존한다.',
            '관찰자가 종료된 한 작업의 소요 시간은 출력 파일의 마지막 작성 시각에서 GNINA 시작 시각을 뺀 추정값이다. 해당 작업의 실제 프로세스 종료 코드는 확인할 수 없으므로 성공 종료 코드로 대체하지 않았다. 포즈 검증 결과에 따라 계산 결과를 재사용했다. 총 GNINA 시간에는 이 추정값이 포함된다.']
    lines+=['','## 출처','',
        '- GNINA official documentation/source: https://github.com/gnina/gnina (v1.3.3).',
        '- RDKit: https://www.rdkit.org/docs/ .',
        '- Kassis, T., Agarwal, V., He, Y., Patel, D., & Brueckner, A. M. (2026). Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents. https://doi.org/10.48550/arXiv.2609.00065 . RDKit/Matplotlib 작업 절차에 활용.', '']
    if progress:
        lines+=['## 현재 진행률','',f"최근 갱신: {progress.get('updated_utc')}",
            f"확정 저장: {progress.get('confirmed_completed_units',progress.get('completed_units',0)):,} / {m['unique_docking_structures']:,} 구조; 완료 샤드 {progress.get('completed_shards',33 if audit.get('complete') else 0)} / 33."]
        if progress.get('status')=='preparing_all_ligands':
            prep=optional('preparation_progress.json',{})
            lines += [f"3D 입력 준비: {prep.get('completed',0):,} / {m['unique_docking_structures']:,} 구조."]
        if progress.get('active_job'):
            lines += [f"현재 작업 `{progress['active_job']}`: 출력 이름 {progress.get('current_job_output_names_seen',0)} / {progress.get('current_job_expected_inputs')} (검증 전 잠정값)."]
    temp=BASE/'README.tmp.md';temp.write_text('\n'.join(lines),encoding='utf-8');os.replace(temp,BASE/'README.md')

if __name__=='__main__':main()
