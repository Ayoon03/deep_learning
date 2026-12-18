from __future__ import annotations
import json,hashlib,platform,importlib.metadata
from pathlib import Path
import pandas as pd
import torch,rdkit
ROOT=Path(__file__).resolve().parents[2]; OUT=Path(__file__).resolve().parent
PRED=OUT/'boltz2/output/boltz_results_inputs/predictions'

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
    rows=[]
    for label in ['A01','A07','A09','A10','B10']:
        folder=PRED/label
        cif=folder/f'{label}_model_0.cif'
        conf=folder/f'confidence_{label}_model_0.json'
        c=json.loads(conf.read_text(encoding='utf-8'))
        rows.append({'candidate_label':label,'status':'predicted','confidence_score':c['confidence_score'],
            'ptm':c['ptm'],'iptm':c['iptm'],'ligand_iptm':c['ligand_iptm'],
            'complex_plddt':c['complex_plddt'],'complex_iplddt':c['complex_iplddt'],
            'predicted_structure_path':cif.relative_to(OUT).as_posix(),'structure_bytes':cif.stat().st_size,
            'structure_sha256':sha(cif),'confidence_json_sha256':sha(conf)})
    df=pd.DataFrame(rows); df.to_csv(OUT/'boltz_predictions.csv',index=False)
    data={'model':'Boltz-2','package_version':importlib.metadata.version('boltz'),
      'inference':{'inputs':5,'predicted':5,'failed':0,'protein':'RCSB 8S9A entity 1, human TYK2 JH2, 295 aa',
        'msa':'empty (single-sequence mode; no MSA server)','template':'none','diffusion_samples':1,
        'sampling_steps':200,'recycling_steps':3,'seed':20261130,'seconds_structure_prediction':174,
        'output':'confidence-ranked CIF structure plus per-sample confidence JSON'},
      'hardware':{'GPU':torch.cuda.get_device_name(0) if torch.cuda.is_available() else None,
        'CUDA_available':torch.cuda.is_available(),'torch':torch.__version__,'torch_cuda':torch.version.cuda},
      'environment':{'Python':platform.python_version(),'RDKit':rdkit.__version__,
        'pytorch_lightning':importlib.metadata.version('pytorch-lightning'),
        'protobuf':importlib.metadata.version('protobuf')},
      'confidence_range':{'confidence_score_min':float(df.confidence_score.min()),'confidence_score_max':float(df.confidence_score.max()),
        'ligand_iptm_min':float(df.ligand_iptm.min()),'ligand_iptm_max':float(df.ligand_iptm.max())},
      'limitation':'Single-sequence mode was used because no MSA was supplied; Boltz documentation warns predictions may be suboptimal. Confidence metrics are model confidence, not evidence of experimental binding or affinity.'}
    (OUT/'boltz_metrics.json').write_text(json.dumps(data,indent=2,ensure_ascii=False),encoding='utf-8')
    print(json.dumps(data,indent=2,ensure_ascii=False))
if __name__=='__main__': main()
