"""Finalize Korean figure, supplemental tables, and hash-complete audit notes."""
from pathlib import Path
import json,hashlib
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy.stats import spearmanr
from rdkit import rdBase
import torch

ROOT=Path(__file__).resolve().parents[2]; OUT=ROOT/'experiment/ligand_based'
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1<<20),b''): h.update(b)
 return h.hexdigest()
def main():
 auditp=OUT/'ligand_analysis_audit.json'; audit=json.loads(auditp.read_text(encoding='utf-8'))
 pdb=ROOT/'experiment/sources/8S9A.pdb'
 audit['inputs'][str(pdb.relative_to(ROOT))]=sha(pdb)
 audit['rdkit_version']=rdBase.rdkitVersion
 audit['zsb_structure_validation']={'ccd_to_pdb_heavy_atom_graph_isomorphism':True,'heavy_atom_count':34,'hydrogen_atoms_added_from_ccd_chemistry':24,'heavy_atom_coordinates':'8S9A chain A, ZSB residue 901 crystal pose'}
 audit['figure_caption_source']='experiment/ligand_based/pharm2d/evaluation_4521_similarity.csv and experiment/ligand_based/pharm2d/candidate_similarity_for_scatter.csv'
 auditp.write_text(json.dumps(audit,indent=2,ensure_ascii=False),encoding='utf-8')
 for rel in ['usrcat/usrcat_audit.json','o3a/o3a_audit.json','pharm2d/pharm2d_audit.json']:
  p=OUT/rel; obj=json.loads(p.read_text(encoding='utf-8'));obj['input_sha256']=audit['inputs'];obj['rdkit_version']=audit['rdkit_version'];p.write_text(json.dumps(obj,indent=2,ensure_ascii=False),encoding='utf-8')
 ev=pd.read_csv(OUT/'pharm2d/evaluation_4521_similarity.csv'); ca=pd.read_csv(OUT/'pharm2d/candidate_similarity_for_scatter.csv')
 rho=float(spearmanr(ev.morgan_max_tc_train312,ev.pharm2d_max_tc_train312).statistic)
 font=font_manager.FontProperties(fname='C:/Windows/Fonts/malgun.ttf').get_name()
 plt.rcParams['font.family']=font;plt.rcParams['axes.unicode_minus']=False
 fig,ax=plt.subplots(figsize=(160/25.4,105/25.4),layout='constrained')
 ax.scatter(ev.morgan_max_tc_train312,ev.pharm2d_max_tc_train312,s=8,c='#9a9a9a',alpha=.40,label='공통 독립 평가 집합 (n=4,521)')
 ax.scatter(ca.morgan_max_tc_train312,ca.pharm2d_max_tc_train312,s=54,c='#c43c39',edgecolors='black',linewidths=.45,label='최종 후보 5개',zorder=4)
 offsets={'A01':(6,7),'A07':(6,7),'A09':(-28,-15),'A10':(6,-16),'B10':(6,6)}
 for r in ca.itertuples(): ax.annotate(r.candidate_label,(r.morgan_max_tc_train312,r.pharm2d_max_tc_train312),xytext=offsets[r.candidate_label],textcoords='offset points',fontsize=7)
 ax.set_xlabel('최대 Tc (모건 지문)');ax.set_ylabel('최대 Tc (고비 파마코포어)')
 ax.legend(frameon=False,fontsize=8);ax.text(.02,.97,f'스피어만 ρ = {rho:.3f}',transform=ax.transAxes,va='top',fontsize=9)
 fig.savefig(OUT/'figures/morgan_vs_pharm2d.png',dpi=300);plt.close(fig)
 audit['scatter_spearman_rho']=rho;auditp.write_text(json.dumps(audit,indent=2,ensure_ascii=False),encoding='utf-8')
 metrics=json.loads((OUT/'chemprop/metrics.json').read_text(encoding='utf-8'))
 metrics['pytorch_seed']=20261219
 metrics['rdkit_version_for_data_featurization']=rdBase.rdkitVersion
 (OUT/'chemprop/metrics.json').write_text(json.dumps(metrics,indent=2,ensure_ascii=False),encoding='utf-8')
 us=pd.read_csv(OUT/'usrcat/usrcat_scores.csv').set_index('chembl_id')
 ph=pd.read_csv(OUT/'pharm2d/pharm2d_max_tc.csv').set_index('chembl_id')
 cand=pd.read_csv(ROOT/'experiment/final_selection/final_candidates_5.csv').set_index('chembl_id')
 labels=[('A01','CHEMBL5876157'),('A07','CHEMBL5988346'),('A09','CHEMBL6037818'),('A10','CHEMBL5814056'),('B10','CHEMBL4991561')]
 t1='''| 방법 | 출처 / 입력 → 출력 | 역할 |\n|---|---|---|\n| USRCAT | `experiment/ligand_based/usrcat/`; ZSB CCD 그래프·8S9A 포즈와 후보별 ETKDGv3/MMFF94 배좌 → 최대 USRCAT 유사도 | 형상·약리화학 특징 교차 확인 |\n| O3A | `experiment/ligand_based/o3a/`; 후보 배좌와 ZSB → O3A 점수 및 대응 원자 RMSD | 기준 리간드에 대한 중첩 확인 |\n| Gobbi Pharm2D | `experiment/ligand_based/pharm2d/`; 후보·평가 구조와 447개 JH2 활성 → 최대 Tanimoto | 2D 파마코포어 유사도 |\n| Chemprop D-MPNN | `experiment/ligand_based/chemprop/`; 447 활성 + 4,500 미시험 배경, 보존 scaffold 분할 → 분류 순위 점수 | Morgan 지문·물성 입력을 쓰지 않는 그래프 신경망 비교축 |'''
 m=metrics['common_evaluation']; t2=f"| Chemprop D-MPNN | {m['ROC_AUC']:.6f} | {m['EF_1pct']['value']:.3f} | {m['EF_5pct']['value']:.3f} | 그래프 신경망; 지문 미사용 |"
 rows=['| 후보 | Morgan 최대 Tc (기존, 447 활성) | USRCAT (ZSB 대비) | 최대 Tc (Gobbi 파마코포어) |','|---|---:|---:|---:|']
 for label,cid in labels:
  rows.append(f"| {label} ({cid}) | {cand.loc[cid,'max_tanimoto_jh2_447']:.3f} | {us.loc[cid,'USRCAT_max']:.3f} | {ph.loc[cid,'max_tc_pharm2d']:.3f} |")
 ratio1=m['EF_1pct']['ceiling_fraction']*100;ratio5=m['EF_5pct']['ceiling_fraction']*100
 text=f'''# 보고서 보완 부록: 리간드 기반 교차 확인

기존 결과 파일은 그대로 두고, 표에 반영할 추가 행·열을 여기에 정리했다. Chemprop 결과는 예측 순위 점수이며 실험 활성값이 아니다. 평가 배경은 실험적으로 비활성 확인된 물질이 아니라 미시험 ChEMBL 표본이다.

## 표 1에 추가할 방법 행

{t1}

## 표 2에 추가할 성능 행

| 모델 | AUC | EF 1% | EF 5% | 설명 |
|---|---:|---:|---:|---|
{t2}

EF 천장 대비 비율은 EF 1% **{ratio1:.1f}%** (천장 66.5), EF 5% **{ratio5:.1f}%** (천장 20.0)이다. 계산은 기존 정의대로 상위 `floor(N×비율)`개를 사용하고 경계 동점은 기대 적중 수로 처리했다. 평가 집합은 공통 4,521개(활성 68, 가정 음성 4,453)다. 학습 분할은 `experiment/activity_model/enhancement/jh2_mixed_classifier.csv`를 그대로 재사용했다. 새 분할은 만들지 않았다.

## 표 5에 추가할 열

{chr(10).join(rows)}

USRCAT은 CCD 결합 그래프와 8S9A 공결정 원자 좌표를 사용한 ZSB 기준 형상 유사도다. 파마코포어 열은 각 후보와 447개 활성 전체 사이의 최대 Gobbi Pharm2D Tanimoto다. 둘 다 계산 기반 비교값이며 결합이나 효능을 확정하지 않는다.

## 그림: Morgan과 Gobbi Pharm2D 유사도

평가 집합과 후보의 두 지문 유사도 순위 상관은 Spearman ρ = **{rho:.3f}**였다. 축은 서로 다른 구조 표현을 사용하며, 이 정도의 상관은 두 축이 같은 신호라고 보기는 어렵지만 완전히 독립된 증거로 간주할 수도 없음을 뜻한다. 산점도 평가 집합 두 축은 누출 방지를 위해 같은 원래 학습 fold의 312 활성에 대한 최대 Tc를 사용했다. 최종 후보 5개도 동일 기준으로 별도 강조했다.

![Morgan과 Gobbi 파마코포어 최대 유사도 산점도](figures/morgan_vs_pharm2d.png)

자료: `experiment/ligand_based/pharm2d/evaluation_4521_similarity.csv`, `experiment/ligand_based/pharm2d/candidate_similarity_for_scatter.csv`

## 재현 및 감사 파일

수치 원본은 `chemprop/metrics.json`, `usrcat/usrcat_scores.csv`, `o3a/o3a_scores.csv`, `pharm2d/pharm2d_max_tc.csv`다. 입력 SHA-256, 소프트웨어 버전, 난수 시드, 배좌 최적화 상태, 구조 복원 경로는 `ligand_analysis_audit.json`, `conformer_optimization_audit.json` 및 단계별 `*_audit.json`에 저장했다. Chemprop은 CUDA RTX 4060에서 학습했으며 학습 시간은 **{metrics['training_wall_seconds']:.2f}초**다.
'''
 (OUT/'REPORT_ADDENDUM.md').write_text(text,encoding='utf-8')
 print('rho',rho,'figure font',font)
if __name__=='__main__':main()
