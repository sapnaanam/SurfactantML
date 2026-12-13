from pathlib import Path
import numpy as np,pandas as pd
from rdkit import Chem
from sklearn.model_selection import GroupKFold,cross_val_predict
from sklearn.ensemble import RandomForestRegressor,RandomForestClassifier
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import mean_absolute_error,r2_score,accuracy_score,f1_score
p=Path(__file__).parent;a=pd.read_csv(p/'cmc_predictions.csv');b=pd.read_csv(p/'phase_predictions.csv');cols=['MW','logP','TPSA','HBD','HBA','rotatable','carbon','charge','rings']
# approximate homolog grouping: replace non-ring aliphatic carbon chains by single carbon via generic carbon count independent headgroup signature
# use graph of heteroatoms and their directly bonded carbon environments; coarse grouping, not verified chemical families
from collections import Counter
def family(s):
 m=Chem.MolFromSmiles(s);return str(sorted(Counter((x.GetSymbol(),x.GetFormalCharge(),x.GetIsAromatic(),tuple(sorted((n.GetSymbol(),str(m.GetBondBetweenAtoms(x.GetIdx(),n.GetIdx()).GetBondType())) for n in x.GetNeighbors()))) for x in m.GetAtoms() if x.GetAtomicNum()!=6).items()))
for d in [a,b]:
 mp={s:family(s) for s in d.group.unique()};d['family']=d.group.map(mp)
print('family counts',a.family.nunique(),b.family.nunique(),flush=True)
rows=[]
for name,model in [('ridge',make_pipeline(StandardScaler(),Ridge(alpha=10))),('forest',RandomForestRegressor(n_estimators=100,min_samples_leaf=3,n_jobs=4,random_state=42))]:
 pred=cross_val_predict(model,a[cols+['T']],a.pCMC,groups=a.family,cv=GroupKFold(5));a['family_'+name]=pred;rows.append([name,mean_absolute_error(a.pCMC,pred),np.mean((a.pCMC-pred)**2)**.5,r2_score(a.pCMC,pred)])
print('family CMC',rows,flush=True);pd.DataFrame(rows,columns=['model','MAE','RMSE','R2']).to_csv(p/'family_cmc_metrics.csv',index=False)
# neutral parent subset, approximate dilute aqueous mole fraction and pseudophase free energy
n=a[a.charge==0].copy();n['G']=-8.314462618*(n.T if False else n['T']+273.15)*np.log(10)*(n.pCMC+np.log10(55.5))/1000
X=n[['carbon','TPSA','logP','T']];pred=cross_val_predict(make_pipeline(StandardScaler(),Ridge(alpha=10)),X,n.G,groups=n.family,cv=GroupKFold(5));n['G_pred']=pred;print('neutral G',len(n),n.family.nunique(),mean_absolute_error(n.G,pred),r2_score(n.G,pred),flush=True);n.to_csv(p/'neutral_free_energy.csv',index=False)
rows=[]
for name,features in [('conditions',['T','wt']),('structure_conditions',cols+['T','wt'])]:
 pred=cross_val_predict(RandomForestClassifier(n_estimators=80,min_samples_leaf=5,n_jobs=4,random_state=42),b[features],b.phase,groups=b.family,cv=GroupKFold(5));b['family_'+name]=pred;rows.append([name,accuracy_score(b.phase,pred),f1_score(b.phase,pred,average='macro')])
print('family phase',rows,flush=True);pd.DataFrame(rows,columns=['model','accuracy','macro_F1']).to_csv(p/'family_phase_metrics.csv',index=False)
# exact parent overlap, not temperature-matched
j=a.merge(b[['group','record']].drop_duplicates(),on='group');j.to_csv(p/'parent_overlap.csv',index=False);print('overlap',j.group.nunique(),len(j),flush=True)
a.to_csv(p/'family_cmc_predictions.csv',index=False);b.to_csv(p/'family_phase_predictions.csv',index=False)
