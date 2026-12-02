"""Check bounded-batch implementation against the previous independent scoring path."""
import json
from pathlib import Path
import numpy as np
import pyarrow.parquet as pq
import joblib,torch
from torch import nn
from rdkit import Chem,DataStructs
from model_features import features,GENERATOR

BASE=Path(__file__).resolve().parent;OUT=BASE/'full_ro5_screen';PROD=BASE/'enhancement/production'
d=pq.read_table(OUT/'batches/part-000000.parquet').to_pandas()
assert len(d)==50000 and set(d.status)=={'ok'}
index=sorted(set(np.linspace(0,len(d)-1,19,dtype=int).tolist()+[int(d.jh2_mixed_classifier_score.argmax())]))
sample=d.iloc[index];x=features(sample.model_smiles);torch.set_num_threads(4);differences={}
for kind in ['mixed','wt']:
    name=f'jh2_{kind}_classifier';scaled=joblib.load(PROD/f'{name}_preprocessor.joblib').transform(x).astype(np.float32)
    c=torch.load(PROD/f'{name}_MLP.pt',map_location='cpu',weights_only=True)
    net=nn.Sequential(nn.Linear(2064,256),nn.ReLU(),nn.Dropout(.2),nn.Linear(256,64),nn.ReLU(),nn.Dropout(.2),nn.Linear(64,1))
    net.load_state_dict(c['state_dict']);net.eval()
    with torch.no_grad():pred=torch.sigmoid(net(torch.from_numpy(scaled)).squeeze(1)).numpy()
    diff=float(np.max(abs(pred-sample[name+'_score'].to_numpy())))
    assert diff<2e-6,(name,diff);differences[name]=diff
references=json.loads((OUT/'similarity_references.json').read_text(encoding='utf-8'))
fps=[GENERATOR.GetFingerprint(Chem.MolFromSmiles(r['model_smiles'])) for r in references]
for row in sample.itertuples():
    fp=GENERATOR.GetFingerprint(Chem.MolFromSmiles(row.model_smiles))
    # Independently use separate reference calls to verify the combined-pass implementation.
    primary=max(DataStructs.BulkTanimotoSimilarity(fp,fps[:447]))
    secondary=max(DataStructs.BulkTanimotoSimilarity(fp,fps))
    assert abs(row.max_tanimoto_jh2_447-primary)<1e-7
    assert abs(row.max_tanimoto_jh2_unknown_2053-secondary)<1e-7
assert (d.max_tanimoto_jh2_unknown_2053>=d.max_tanimoto_jh2_447).all()
batch=json.loads((OUT/'benchmark_50000.json').read_text())
assert batch['candidate_Morgan_generation_calls']==50000
result=dict(benchmark_rows=50000,errors=0,independent_sample_rows=len(sample),model_prediction_max_difference=differences,
       primary_and_secondary_similarity_independently_verified=True,combined_similarity_ge_primary_all_rows=True,
       single_candidate_Morgan_generation_verified=True,reference_counts=dict(JH2=447,unknown=1606,combined_unique=2053))
(OUT/'benchmark_verification.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(result,indent=2))
