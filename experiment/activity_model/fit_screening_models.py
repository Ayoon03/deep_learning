"""Deployment copies trained on all development rows, after fixed heldout evaluation."""
import json,subprocess
import numpy as np
import pandas as pd
import joblib
from sklearn.base import clone
from train_enhancement import preprocessing
from enhancement_common import BASE,OUT,GPU_PYTHON,write,sha

def main():
    dest=OUT/'production';dest.mkdir(exist_ok=True);jobs=[];manifest={}
    for name in ['jh2_mixed_classifier','jh2_wt_classifier']:
        d=pd.read_csv(OUT/f'{name}.csv');X=np.load(OUT/f'{name}_features.npy');y=d.label.to_numpy(dtype=np.float32)
        pre=preprocessing();pre.fit(X);xs=pre.transform(X).astype(np.float32)
        np.save(dest/f'{name}_scaled.npy',xs)
        np.savez(dest/f'{name}_training.npz',y=y,train_idx=np.arange(len(y)),validation_idx=np.array([],dtype=int))
        scaler=pre.named_transformers_['descriptors']
        write(dest/f'{name}_scaler.json',dict(mean=scaler.mean_.tolist(),scale=scaler.scale_.tolist(),
              raw_feature_order='2048 Morgan then 16 descriptors',transformed_order='16 standardized descriptors then 2048 Morgan'))
        joblib.dump(pre,dest/f'{name}_preprocessor.joblib')
        # The alternative boosting model is also deployable, with validation-selected hyperparameters.
        boost=clone(joblib.load(OUT/f'{name}_boosting.joblib'));boost.fit(X,y)
        joblib.dump(boost,dest/f'{name}_boosting.joblib')
        epochs=json.loads((OUT/f'{name}_GPU_audit.json').read_text())['best_epoch']
        jobs.append(dict(name=name,mode='refit',task='classification',epochs=epochs,
            features=str(dest/f'{name}_scaled.npy'),data=str(dest/f'{name}_training.npz'),
            checkpoint=str(dest/f'{name}_MLP.pt'),output=str(dest/f'{name}_fit_predictions.npy'),audit=str(dest/f'{name}_fit_audit.json')))
        manifest[name]=dict(n_positive=int(y.sum()),n_assumed_negative=int((y==0).sum()),MLP_epochs=epochs,
             primary_algorithm='MLP selected by validation AUC',checkpoint=f'{name}_MLP.pt',scaler=f'{name}_scaler.json',
             alternative_boosting=f'{name}_boosting.joblib',performance_reference='Heldout evaluation copies in parent directory; this refit has no independent heldout evaluation')
    write(dest/'GPU_jobs.json',jobs)
    subprocess.run([GPU_PYTHON,'-u',str(BASE/'enhancement_gpu.py'),str(dest/'GPU_jobs.json')],check=True)
    manifest['default_screening_model']='jh2_mixed_classifier_MLP'
    manifest['companion_model']='jh2_wt_classifier_MLP'
    manifest['decision']='Use mixed model as requested main model and retain WT score for sensitivity review; no statistically established WT improvement on small common test'
    manifest['score_interpretation']='Positive-vs-assumed-background ranking score; not calibrated probability of TYK2 activity'
    manifest['reference_actives_file']='../jh2_mixed_regression.csv'
    manifest['files_sha256']={p.name:sha(p) for p in dest.iterdir() if p.suffix in ['.pt','.joblib','.json'] and p.name!='model_manifest.json'}
    write(dest/'model_manifest.json',manifest)
    print('PRODUCTION_READY',manifest['default_screening_model'],flush=True)

if __name__=='__main__':main()
