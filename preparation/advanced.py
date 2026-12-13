from pathlib import Path
import numpy as np,pandas as pd
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from sklearn.model_selection import GroupKFold,cross_val_predict
from sklearn.ensemble import ExtraTreesRegressor,ExtraTreesClassifier
from sklearn.metrics import mean_absolute_error,r2_score,accuracy_score,f1_score
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).parent;a=pd.read_csv(p/'family_cmc_predictions.csv');b=pd.read_csv(p/'family_phase_predictions.csv');cols=['MW','logP','TPSA','HBD','HBA','rotatable','carbon','charge','rings'];gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=128)
for d,task in [(a,'cmc'),(b,'phase')]:
 cache={s:gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(s)) for s in d.group.unique()};X=np.column_stack([d[cols+(['T'] if task=='cmc' else ['T','wt'])].values,np.stack(d.group.map(cache))]);model=ExtraTreesRegressor(n_estimators=35,min_samples_leaf=3,n_jobs=4,random_state=42) if task=='cmc' else ExtraTreesClassifier(n_estimators=35,min_samples_leaf=5,n_jobs=4,random_state=42);y=d.pCMC if task=='cmc' else d.phase;d['fingerprint']=cross_val_predict(model,X,y,groups=d.family,cv=GroupKFold(5));d.to_csv(p/f'advanced_{task}.csv',index=False)
# resample families of fixed out-of-fold predictions; conditional intervals only
rng=np.random.default_rng(42);rows=[]
for d,task,models in [(a,'cmc',['family_ridge','family_forest','fingerprint']),(b,'phase',['family_conditions','family_structure_conditions','fingerprint'])]:
 groups=list(d.groupby('family').indices.values()); y=d.pCMC.to_numpy() if task=='cmc' else d.phase.to_numpy();preds=[d[m].to_numpy() for m in models];metric=mean_absolute_error if task=='cmc' else accuracy_score;boot=[]
 for _ in range(300):
  ix=np.concatenate([groups[i] for i in rng.integers(len(groups),size=len(groups))]);boot.append([metric(y[ix],v[ix]) for v in preds])
 boot=np.array(boot)
 for j,m in enumerate(models):rows.append([task,m,metric(y,preds[j]),*np.quantile(boot[:,j],[.025,.975]),r2_score(y,preds[j]) if task=='cmc' else f1_score(y,preds[j],average='macro')])
 diff=boot[:,-1]-boot[:,1 if task=='cmc' else 0];print(task,'paired difference',np.quantile(diff,[.025,.5,.975]))
r=pd.DataFrame(rows,columns=['task','model','MAE_or_accuracy','lower','upper','R2_or_macroF1']);r.to_csv(p/'advanced_metrics.csv',index=False);print(r.to_string(index=False))
fig,ax=plt.subplots(figsize=(5,5));ax.scatter(a.pCMC,a.fingerprint,s=9,alpha=.35);lo=min(a.pCMC.min(),a.fingerprint.min());hi=max(a.pCMC.max(),a.fingerprint.max());ax.plot([lo,hi],[lo,hi],'k--');ax.set(xlabel='Observed pCMC',ylabel='Out-of-fold predicted pCMC',title='Family-held-out fingerprint model');fig.tight_layout();fig.savefig(p/'cmc_observed_predicted.png',dpi=300);plt.close(fig)
for task in ['cmc','phase']:
 q=r[r.task==task];v=q.MAE_or_accuracy.to_numpy();fig,ax=plt.subplots(figsize=(7,3.5));ax.errorbar(v,range(len(q)),xerr=[v-q.lower,q.upper-v],fmt='o',capsize=4);ax.set_yticks(range(len(q)),q.model);ax.set_xlabel('MAE (pCMC)' if task=='cmc' else 'Accuracy');ax.set_title('Family bootstrap: fixed out-of-fold predictions');fig.tight_layout();fig.savefig(p/f'{task}_uncertainty.png',dpi=300);plt.close(fig)
