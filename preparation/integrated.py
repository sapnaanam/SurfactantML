from pathlib import Path
import json,sys
import numpy as np,pandas as pd
from sklearn.model_selection import GroupKFold,cross_val_predict
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score,f1_score
p=Path(__file__).parent;j=pd.read_csv(p/'exact_identity_overlap.csv');b=pd.read_csv(p/'family_phase_predictions.csv');ph=json.load(open(sys.argv[1]));rows=[]
# restrict to measured CMC temperature, single phase labels, exclude ambiguous duplicate record-temperature CMCs
for (record,T),g in j.groupby(['record','CMC_T_C']):
 if g.CMC_M.nunique()!=1 or g.CMC_M.iloc[0]<=0:continue
 d=ph[str(record)]['Data'];t=np.array(json.loads(d['temperature_(degC)']));w=np.array(json.loads(d['composition_(wt%)']));labels=[k for k in d if k not in ['temperature_(degC)','composition_(wt%)']];mat=np.array([json.loads(d[k]) for k in labels]);valid=(mat==1).sum(axis=0)==1;meta=b[b.record==record]
 if meta.empty:continue
 m=meta.iloc[0];cmc=g.CMC_M.iloc[0]
 for i in np.flatnonzero(valid & np.isclose(t,T) & (w>0)):
  label=labels[np.argmax(mat[:,i])]
  if label not in ['L1','H1','La']:continue
  rows.append(dict(record=record,family=m.family,group=m.group,T=T,wt=w[i],phase=label,pCMC=-np.log10(cmc),**{k:m[k] for k in ['MW','logP','TPSA','HBD','HBA','rotatable','carbon','charge','rings']}))
a=pd.DataFrame(rows);print('sample',len(a),a.record.nunique(),a.group.nunique(),a.family.nunique(),a.phase.value_counts().to_dict());a['log_ratio_proxy']=np.log10(10*a.wt/a.MW)+a.pCMC
cols=['MW','logP','TPSA','HBD','HBA','rotatable','carbon','charge','rings'];res=[];rng=np.random.default_rng(42);groups=list(a.groupby('family').indices.values());boots=[np.concatenate([groups[i] for i in rng.integers(len(groups),size=len(groups))]) for _ in range(300)]
for name,features in [('conditions',['T','wt']),('cmc',['T','wt','pCMC']),('structure',['T','wt']+cols),('structure_cmc',['T','wt','pCMC']+cols),('ratio_proxy',['T','wt','pCMC','log_ratio_proxy']+cols)]:
 pred=cross_val_predict(RandomForestClassifier(n_estimators=100,min_samples_leaf=5,random_state=42,n_jobs=4),a[features],a.phase,groups=a.family,cv=GroupKFold(5));a[name]=pred;acc=accuracy_score(a.phase,pred);f=f1_score(a.phase,pred,average='macro');delta=np.array([np.mean(pred[ix]==a.phase.to_numpy()[ix])-np.mean(a.conditions.to_numpy()[ix]==a.phase.to_numpy()[ix]) for ix in boots]);res.append([name,acc,f,*np.quantile(delta,[.025,.975])]);print(res[-1])
a.to_csv(p/'integrated_predictions.csv',index=False);pd.DataFrame(res,columns=['model','accuracy','macro_F1','delta_accuracy_lower','delta_accuracy_upper']).to_csv(p/'integrated_metrics.csv',index=False)
