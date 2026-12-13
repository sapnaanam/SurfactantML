import json,zipfile,sys
from pathlib import Path
import numpy as np,pandas as pd
from rdkit import Chem,RDLogger
from rdkit.Chem import Descriptors,rdMolDescriptors
from sklearn.model_selection import GroupKFold,cross_val_predict
from sklearn.ensemble import RandomForestRegressor,RandomForestClassifier
from sklearn.dummy import DummyRegressor,DummyClassifier
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import mean_absolute_error,mean_squared_error,r2_score,accuracy_score,f1_score
RDLogger.DisableLog('rdApp.*')
out=Path(__file__).parent

def desc(s):
 m=Chem.MolFromSmiles(str(s))
 if m is None:return None
 # largest organic fragment, retain formal charge; group by canonical parent
 m=max(Chem.GetMolFrags(m,asMols=True),key=lambda x:x.GetNumHeavyAtoms())
 return Chem.MolToSmiles(m),[Descriptors.MolWt(m),Descriptors.MolLogP(m),Descriptors.TPSA(m),rdMolDescriptors.CalcNumHBD(m),rdMolDescriptors.CalcNumHBA(m),rdMolDescriptors.CalcNumRotatableBonds(m),sum(a.GetAtomicNum()==6 for a in m.GetAtoms()),Chem.GetFormalCharge(m),rdMolDescriptors.CalcNumRings(m)]
cols=['MW','logP','TPSA','HBD','HBA','rotatable','carbon','charge','rings']
z=zipfile.ZipFile(sys.argv[1]);d=pd.read_csv(z.open('SurfPro-main/data/surfpro_literature.csv')); rows=[]
for _,r in d.iterrows():
 q=desc(r.SMILES)
 if q and pd.notna(r.pCMC) and pd.notna(r.Temp_Celsius) and np.isfinite(r.pCMC) and r.Temp_Celsius>-273.15:rows.append([q[0],*q[1],r.Temp_Celsius,r.pCMC])
a=pd.DataFrame(rows,columns=['group',*cols,'T','pCMC']);X=a[cols+['T']];y=a.pCMC;g=a.group;cv=GroupKFold(5);metrics=[]
for name,model in [('mean',DummyRegressor()),('ridge',make_pipeline(StandardScaler(),Ridge(alpha=10))),('forest',RandomForestRegressor(n_estimators=100,min_samples_leaf=3,random_state=42,n_jobs=4))]:
 pred=cross_val_predict(model,X,y,groups=g,cv=cv);a[name]=pred;metrics.append([name,len(a),g.nunique(),mean_absolute_error(y,pred),mean_squared_error(y,pred)**.5,r2_score(y,pred)])
a.to_csv(out/'cmc_predictions.csv',index=False);pd.DataFrame(metrics,columns=['model','n','groups','MAE','RMSE','R2']).to_csv(out/'cmc_metrics.csv',index=False);print(metrics,flush=True)
p=json.load(open(sys.argv[2]));rows=[];counts={};rng=np.random.default_rng(42)
for id,v in p.items():
 q=desc(v['SMILES']);
 if not q:continue
 data=v['Data']; t=np.array(json.loads(data['temperature_(degC)'])); c=np.array(json.loads(data['composition_(wt%)'])); labels=[k for k in data if k not in ['temperature_(degC)','composition_(wt%)']];mat=np.array([json.loads(data[k]) for k in labels]); valid=(mat==1).sum(axis=0)==1
 for label in ['L1','H1','La']:
  if label not in labels:continue
  ix=np.flatnonzero(valid & (mat[labels.index(label)]==1));counts[label]=counts.get(label,0)+len(ix);ix=rng.choice(ix,min(len(ix),150),replace=False)
  for i in ix:rows.append([id,q[0],*q[1],t[i],c[i],label])
b=pd.DataFrame(rows,columns=['record','group',*cols,'T','wt','phase']);print('phase',len(b),b.group.nunique(),counts,b.phase.value_counts().to_dict(),flush=True);metrics=[]
for name,features,model in [('majority',['T','wt'],DummyClassifier(strategy='most_frequent')),('conditions',['T','wt'],RandomForestClassifier(n_estimators=80,min_samples_leaf=5,random_state=42,n_jobs=4)),('structure_conditions',cols+['T','wt'],RandomForestClassifier(n_estimators=80,min_samples_leaf=5,random_state=42,n_jobs=4))]:
 pred=cross_val_predict(model,b[features],b.phase,groups=b.group,cv=GroupKFold(5));b[name]=pred;metrics.append([name,accuracy_score(b.phase,pred),f1_score(b.phase,pred,average='macro')])
b.to_csv(out/'phase_predictions.csv',index=False);pd.DataFrame(metrics,columns=['model','accuracy','macro_F1']).to_csv(out/'phase_metrics.csv',index=False);print(metrics,flush=True)
