from pathlib import Path
import json,sys,collections
import numpy as np,pandas as pd
from rdkit import Chem,RDLogger
from rdkit.Chem import Descriptors,rdMolDescriptors
from sklearn.model_selection import GroupKFold
from sklearn.ensemble import RandomForestRegressor,RandomForestClassifier
from sklearn.metrics import accuracy_score,f1_score
RDLogger.DisableLog('rdApp.*');p=Path(__file__).parent; a=pd.read_csv(p/'family_cmc_predictions.csv');ph=json.load(open(sys.argv[1]));rng=np.random.default_rng(42);rows=[];cols=['MW','logP','TPSA','HBD','HBA','rotatable','carbon','charge','rings']
for id,v in ph.items():
 m=Chem.MolFromSmiles(v['SMILES']);
 if m is None:continue
 m=max(Chem.GetMolFrags(m,asMols=True),key=lambda x:x.GetNumHeavyAtoms());s=Chem.MolToSmiles(m);f=str(sorted(collections.Counter((x.GetSymbol(),x.GetFormalCharge(),x.GetIsAromatic(),tuple(sorted((n.GetSymbol(),str(m.GetBondBetweenAtoms(x.GetIdx(),n.GetIdx()).GetBondType())) for n in x.GetNeighbors()))) for x in m.GetAtoms() if x.GetAtomicNum()!=6).items()));ds=[Descriptors.MolWt(m),Descriptors.MolLogP(m),Descriptors.TPSA(m),rdMolDescriptors.CalcNumHBD(m),rdMolDescriptors.CalcNumHBA(m),rdMolDescriptors.CalcNumRotatableBonds(m),sum(x.GetAtomicNum()==6 for x in m.GetAtoms()),Chem.GetFormalCharge(m),rdMolDescriptors.CalcNumRings(m)];d=v['Data'];t=np.array(json.loads(d['temperature_(degC)']));w=np.array(json.loads(d['composition_(wt%)']));labels=[k for k in d if k not in ['temperature_(degC)','composition_(wt%)']];mat=np.array([json.loads(d[k]) for k in labels]);valid=(mat==1).sum(axis=0)==1
 for k,label in enumerate(labels):
  if label=='U':continue
  ix=np.flatnonzero(valid & (mat[k]==1));ix=rng.choice(ix,min(60,len(ix)),replace=False)
  for i in ix:rows.append([id,s,f,*ds,t[i],w[i],label])
b=pd.DataFrame(rows,columns=['record','group','family',*cols,'T','wt','phase']);print('coverage',len(b),b.record.nunique(),b.family.nunique(),b.phase.nunique(),flush=True);print(b.phase.value_counts().head(15),flush=True)
# retain labels represented in >=5 families; all others excluded explicitly
counts=b.groupby('phase').family.nunique();counts.to_csv(p/'full_phase_label_coverage.csv');b=b[b.phase.isin(counts[counts>=5].index)].reset_index(drop=True);print('eligible',len(b),b.record.nunique(),b.family.nunique(),b.phase.nunique(),flush=True)
models={'conditions':['T','wt'],'structure':['T','wt']+cols,'predicted_cmc':['T','wt']+cols+['pc'],'ratio':['T','wt']+cols+['pc','ratio']};y=b.phase.to_numpy();pred={k:np.empty(len(b),object) for k in models};pred['majority']=np.empty(len(b),object)
for tr,te in GroupKFold(5).split(b,groups=b.family):
 train=b.iloc[tr].copy();test=b.iloc[te].copy();# exclude ALL phase families from CMC training to avoid overlap with either partition; external auxiliary model
 aux=a[~a.family.isin(b.family.unique())];reg=RandomForestRegressor(n_estimators=60,min_samples_leaf=3,n_jobs=4,random_state=42).fit(aux[cols+['T']],aux.pCMC)
 for d in [train,test]:d['pc']=reg.predict(d[cols+['T']]);d['ratio']=np.log10(np.maximum(d.wt,1e-6)*10/d.MW)+d.pc
 pred['majority'][te]=train.phase.mode()[0]
 for k,features in models.items():pred[k][te]=RandomForestClassifier(n_estimators=60,min_samples_leaf=5,n_jobs=4,random_state=42).fit(train[features],train.phase).predict(test[features])
print('aux',len(aux),aux.family.nunique(),flush=True);r=[]
for k,v in pred.items():b[k]=v;r.append([k,accuracy_score(y,v),f1_score(y,v,average='macro')]);print(r[-1],flush=True)
b.to_csv(p/'full_phase_predictions.csv',index=False);pd.DataFrame(r,columns=['model','accuracy','macro_F1']).to_csv(p/'full_phase_metrics.csv',index=False)
