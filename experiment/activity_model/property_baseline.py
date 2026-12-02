"""Descriptors-only control to expose random-library selection bias."""
import json
import numpy as np
import pandas as pd
import joblib
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from enhancement_common import OUT,write,classification_metrics

d=pd.read_csv(OUT/'jh2_mixed_classifier.csv');X=np.load(OUT/'jh2_mixed_classifier_features.npy')[:,2048:]
ix=d.split=='train'
model=make_pipeline(StandardScaler(),LogisticRegression(C=1.,class_weight='balanced',max_iter=2000,random_state=20261130))
model.fit(X[ix],d.label[ix]);p=model.predict_proba(X)[:,1]
result={'purpose':'Descriptor-only negative control; not selected or used as main model',
        'heldout_test':classification_metrics(d.label[d.split=='test'],p[d.split=='test'])}
scores=pd.read_csv(OUT/'screening_scores_all_cohorts.csv')
external=pd.read_csv(OUT/'strict_classifier_external_scores.csv')
allpred=model.predict_proba(np.load(OUT/'screening_evaluation_features.npy')[:,2048:])[:,1]
lookup=dict(zip(scores.record_key,allpred));external['descriptor_only_score']=external.record_key.map(lookup)
result['strict_external']=classification_metrics(external.label,external.descriptor_only_score)
write(OUT/'descriptor_only_baseline.json',result);joblib.dump(model,OUT/'descriptor_only_baseline.joblib')
print(json.dumps(result),flush=True)
