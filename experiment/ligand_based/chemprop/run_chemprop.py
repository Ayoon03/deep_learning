"""Train Chemprop on the preserved JH2/background scaffold assignment and score the common holdout."""
from pathlib import Path
import sys, subprocess, time, json, hashlib, datetime
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
OUT=ROOT/'experiment/ligand_based/chemprop'; OUT.mkdir(parents=True,exist_ok=True)
PY=Path(sys.executable); CLI=PY.parent/'Scripts'/'chemprop.exe'
DATA=ROOT/'experiment/activity_model/enhancement/jh2_mixed_classifier.csv'
EXT=ROOT/'experiment/activity_model/enhancement/strict_classifier_external_scores.csv'
SPLIT=ROOT/'experiment/activity_model/jh2_scaffold_split.csv'
def sha(p):
 h=hashlib.sha256();
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def run(args,log):
 st=time.perf_counter()
 with open(log,'w',encoding='utf-8') as f:
  p=subprocess.run([str(CLI),*map(str,args)],cwd=OUT,stdout=f,stderr=subprocess.STDOUT)
 return p.returncode,time.perf_counter()-st
def main():
 import torch, chemprop
 d=pd.read_csv(DATA,keep_default_na=False)
 assert len(d)==4947 and int(d.label.sum())==447
 assert d.groupby('scaffold').split.nunique().max()==1
 # This is the exact saved development matrix, retaining its split labels.
 traincsv=OUT/'training_4947_reused_split.csv'
 d[['model_smiles','label','split']].to_csv(traincsv,index=False)
 start=time.perf_counter()
 rc,seconds=run(['train','--data-path',traincsv,'--smiles-columns','model_smiles','--target-columns','label',
   '--splits-column','split','--task-type','classification','--class-balance','--accelerator','gpu','--devices','1',
   '--epochs','100','--patience','15','--batch-size','128','--ensemble-size','1','--pytorch-seed','20261219',
   '--output-dir',OUT/'model','--message-hidden-dim','300','--depth','3','--ffn-hidden-dim','300','--ffn-num-layers','2',
   '--dropout','0.1','--num-workers','0'],OUT/'train.log')
 if rc: raise RuntimeError(f'Chemprop training failed with code {rc}; see train.log')
 ext=pd.read_csv(EXT,keep_default_na=False)
 predinput=OUT/'common_evaluation_4521.csv'; ext[['model_smiles']].to_csv(predinput,index=False)
 ckpts=list((OUT/'model').rglob('*.ckpt'))
 if not ckpts: raise RuntimeError('No Chemprop checkpoint found')
 rc,predsec=run(['predict','--test-path',predinput,'--smiles-columns','model_smiles','--model-paths',ckpts[0],
  '--accelerator','gpu','--devices','1','--preds-path',OUT/'common_evaluation_predictions.csv'],OUT/'predict.log')
 if rc: raise RuntimeError(f'Chemprop prediction failed with code {rc}; see predict.log')
 pdat=pd.read_csv(OUT/'common_evaluation_predictions.csv'); predcol=[c for c in pdat.columns if c!='model_smiles'][0]
 pred=pdat[predcol].to_numpy(float); y=ext.label.to_numpy(int)
 sys.path.insert(0,str(ROOT/'experiment/activity_model'))
 from sklearn.metrics import roc_auc_score, average_precision_score
 import math
 met={'n':len(y),'positives':int(y.sum()),'assumed_negatives':int((y==0).sum()),
      'ROC_AUC':float(roc_auc_score(y,pred)),'average_precision':float(average_precision_score(y,pred))}
 # Match the original report's floor(N*f) top-fraction convention and expected-hit tie handling.
 for pct,frac,ceiling in [(1,.01,66.5),(5,.05,20.0)]:
  k=math.floor(frac*len(y)); threshold=np.sort(pred)[-k]; above=pred>threshold; tied=pred==threshold
  hits=float(y[above].sum()+(k-int(above.sum()))*y[tied].mean())
  met[f'EF_{pct}pct']={'value':hits/k/(y.sum()/len(y)),'selected_n':k,'expected_positive_hits':hits,
   'recall':hits/y.sum(),'cutoff_score':float(threshold),'tied_at_cutoff':int(tied.sum()),
   'tie_policy':'uniform expected hits','theoretical_ceiling':ceiling,
   'ceiling_fraction':float((hits/k/(y.sum()/len(y)))/ceiling)}
 scoreout=ext[['record_key','cohort','model_smiles','scaffold','split','label','chembl_id']].copy()
 scoreout['chemprop_prediction']=pred
 scoreout.to_csv(OUT/'common_evaluation_scored.csv',index=False)
 runtime=time.perf_counter()-start
 metrics={'model':'Chemprop D-MPNN','chemprop_version':chemprop.__version__,'torch_version':torch.__version__,
  'pytorch_seed':20261219,
  'cuda_version':torch.version.cuda,'gpu':torch.cuda.get_device_name(0),'device':'cuda:0',
  'training_rows_total':len(d),'training_positives_total':int(d.label.sum()),'training_background_total':int((d.label==0).sum()),
  'split_counts':d.groupby('split').size().to_dict(),'split_positive_counts':d.groupby('split').label.sum().astype(int).to_dict(),
  'split_reused':'experiment/activity_model/enhancement/jh2_mixed_classifier.csv; original jh2_scaffold_split.csv for active molecule folds; no new split generated',
  'common_evaluation':met,'training_wall_seconds':seconds,'prediction_wall_seconds':predsec,'total_wall_seconds':runtime,
  'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in [DATA,SPLIT,EXT]},'checkpoint':str(ckpts[0].relative_to(ROOT)),
  'notes':['Classifier labels denote measured JH2 BindingDB actives versus untested random ChEMBL background; output is a model score, not calibrated activity probability.','Table-compatible EF uses floor(N*f) top fractions and uniform expected-hit tie handling, matching the supplied EF ceilings of 66.5 and 20.0.']}
 (OUT/'metrics.json').write_text(json.dumps(metrics,indent=2,ensure_ascii=False),encoding='utf-8')
 (OUT/'README.md').write_text('# Chemprop D-MPNN\n\nGPU 학습 및 공통 독립 평가 결과는 `metrics.json`에 저장했다. 모델 점수는 TYK2 JH2 실험 활성을 확정하지 않는다. 입력·분할 해시, 버전, GPU, 실행 시간 및 지표를 함께 기록했다. 실행 로그: `train.log`, `predict.log`.\n',encoding='utf-8')
if __name__=='__main__': main()
